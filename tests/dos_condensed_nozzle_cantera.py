"""Compare a pure-condensed DOS nozzle against Cantera/VCS with NASA9 data.

Usage: py -3.12 tests/dos_condensed_nozzle_cantera.py <ethermo.exe>
Both implementations use the same NASA9 data; this is not physical validation.
"""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import cantera as ct
from scipy.optimize import brentq

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
import nasa_alkali_cantera as nasa

exe = Path(sys.argv[1]).resolve()


def near(actual, expected, tolerance=.002):
    assert math.isfinite(actual) and math.isfinite(expected)
    assert abs(actual-expected) <= tolerance*max(abs(expected), 1e-12), (actual, expected)


def run_case(ionized):
    gas_names = ['K', 'Na', 'K2', 'Na2', 'KNa']
    if ionized:
        gas_names += ['K+', 'Na+', 'K-', 'Na-', 'K2+', 'e-']
    solid_names = ['K(L)', 'Na(L)']
    names = gas_names + solid_names
    all_species, phases, _ = nasa.load_species(names)
    assert all(phases[n] == 'gas' for n in gas_names)
    assert all(phases[n] == 'condensed' for n in solid_names)
    p0, p1, t0, low, high = (1e6, 999000., 1300., 1298.9, 1300.1) if ionized else (1e5, 99000., 1010., 1008.9, 1010.1)
    source = f'<{"Ion" if ionized else "Noion"}>P={p0/1e6},T={t0},PA={p1/1e6},[K]=1,[Na]=1;'
    with tempfile.TemporaryDirectory() as td:
        path = Path(td)/'case.txt'
        path.write_text(source, encoding='utf-8')
        proc = subprocess.run([str(exe), '--dos-file', str(path), '--candidates', ','.join(names),
                               '--t-min', str(low), '--t-max', str(high)],
                              capture_output=True, encoding='utf-8')
    assert proc.returncode == 0, (source, proc.returncode, proc.stdout, proc.stderr)
    doc = json.loads(proc.stdout)
    assert doc['status'] == 'complete'
    atoms = doc['input']['element_moles']
    initial = {'K': atoms['K'], 'Na': atoms['Na']}

    def equilibrium(t, p):
        gas = ct.Solution(name='gas', thermo='ideal-gas', species=[all_species[n] for n in gas_names])
        gas.TPX = t, p, initial
        components = [(gas, sum(initial.values()))]
        for name in solid_names:
            data = dict(all_species[name].input_data)
            data['equation-of-state'] = {'model': 'constant-volume', 'molar-volume': '1e-20 m^3/kmol'}
            phase = ct.Solution(name=name, thermo='fixed-stoichiometry', species=[ct.Species.from_dict(data)])
            phase.TP = t, p
            components.append((phase, 0.))
        mix = ct.Mixture(components)
        mix.T, mix.P = t, p
        mix.equilibrate('TP', solver='vcs', rtol=1e-12, max_steps=50000)
        amounts = dict(zip(mix.species_names, map(float, mix.species_moles)))
        h = sum(amounts[n]*all_species[n].thermo.h(t)/1000 for n in names)
        s = sum(amounts[n]*all_species[n].thermo.s(t)/1000 for n in names)
        gas_moles = sum(amounts[n] for n in gas_names)
        s -= ct.gas_constant/1000*sum(amounts[n]*math.log(amounts[n]/gas_moles*p/1e5)
                                      for n in gas_names if amounts[n] > 0)
        return h, s, amounts, gas_moles*ct.gas_constant/1000*t/p

    h0, s0, _, _ = equilibrium(t0, p0)
    t1 = brentq(lambda t: equilibrium(t, p1)[1]-s0, low, high, xtol=1e-9)
    h1, _, amounts, volume = equilibrium(t1, p1)
    section = doc['points'][0]['nozzle']['sections'][0]
    state = section['exit_state']
    near(state['temperature_K'], t1, 1e-5)
    near(state['properties']['ideal_gas_volume_m3'], volume)
    near(section['velocity_m_s'], math.sqrt(2*(h0-h1)))
    actual = {entry['name']: entry['amount_mol'] for entry in state['species']}
    near(actual['Na(L)'], amounts['Na(L)'])
    assert actual['Na(L)'] > 0
    assert any('condensed volume' in w.lower() and 'velocity' in w.lower() for w in section['warnings'])
    if ionized:
        assert actual['K+'] > 0 and actual['e-'] > 0
        charge = sum(entry['amount_mol']*entry['charge'] for entry in state['species'])
        assert abs(charge) < 1e-8


run_case(False)
run_case(True)
print('Pure-condensed nozzle agrees with Cantera/VCS for neutral and ionized K/Na cases')
