"""Optional: py -3.12 tests/dos_pure_ps_cantera.py <ethermo.exe>.

Compares DOS P,S to independent Cantera TP equilibria using the same NASA9
data. This tests numerical agreement, not experimental model accuracy.
"""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import cantera as ct
import numpy as np

if len(sys.argv) != 2:
    raise SystemExit('Usage: py -3.12 tests/dos_pure_ps_cantera.py <ethermo.exe>')
import nasa_alkali_cantera as nasa

exe = Path(sys.argv[1]).resolve()
pressure = 100000.0
R = ct.gas_constant / 1000  # J/(mol K)


def reference(temperature, ion, mixed):
    gas_names = ['K', 'Na', 'K2', 'Na2', 'KNa'] if mixed else ['Na', 'Na2']
    if ion:
        gas_names += ['K+', 'Na+', 'K-', 'Na-', 'K2+', 'e-'] if mixed else ['Na+', 'Na-', 'e-']
    condensed = ['K(L)', 'Na(L)'] if mixed else ['Na(L)']
    names = gas_names + condensed
    species, phases, intervals = nasa.load_species(names)
    for name in names:
        assert any(lo <= temperature - .1 and hi >= temperature + .1 for lo, hi in intervals[name]), name
    gas = ct.Solution(name='gas', thermo='ideal-gas', species=[species[n] for n in gas_names])
    gas.TPX = temperature, pressure, {'K': .5, 'Na': .5} if mixed else {'Na': 1}
    phases_for_mix = [(gas, 2 if mixed else 1)]
    for name in condensed:
        phase = ct.Solution(name=name, thermo='fixed-stoichiometry', species=[species[name]])
        phase.TP = temperature, pressure
        phases_for_mix.append((phase, 0))
    mixture = ct.Mixture(phases_for_mix)
    mixture.T, mixture.P = temperature, pressure
    mixture.equilibrate('TP', solver='vcs', rtol=1e-12, max_steps=50000)
    amount = dict(zip(mixture.species_names, map(float, mixture.species_moles)))
    assert set(amount) == set(names)
    for elem in (('K', 'Na') if mixed else ('Na',)):
        assert abs(sum(amount[n]*species[n].composition.get(elem, 0) for n in names)-1) < 1e-8
    gas_total = sum(amount[n] for n in gas_names)
    assert (gas_total > 0) == mixed and amount['Na(L)'] > 0
    h = sum(amount[n] * species[n].thermo.h(temperature)/1000 for n in names)
    s = sum(amount[n] * species[n].thermo.s(temperature)/1000 for n in names)
    if gas_total:
        s -= R * sum(amount[n] * (np.log(amount[n]/gas_total) + np.log(pressure/100000))
                     for n in gas_names if amount[n] > 0)
    return names, species, phases, amount, h, s


def run(text, *args):
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp)/'input.txt'
        path.write_text(text, encoding='utf-8')
        return subprocess.run([str(exe), '--dos-file', str(path), *args], capture_output=True, encoding='utf-8')


for ion in (False, True):
    for mixed in (False, True):
        temperature = 1010. if mixed else 600.
        names, species, phases, expected, h, s = reference(temperature, ion, mixed)
        basis = 1/(.0390983+.02298977) if mixed else 1/.02298977
        elements = '[K]=1,[Na]=1' if mixed else '[Na]=1'
        source = f'<{"Ion" if ion else "Noion"}>P=.1,S={s*basis/1000:.17g},{elements};'
        args = ('--candidates', ','.join(names), '--t-min', str(temperature-.1), '--t-max', str(temperature+.1))
        proc = run(source, *args)
        assert proc.returncode == 0, (source, proc.returncode, proc.stdout, proc.stderr)
        document = json.loads(proc.stdout)
        assert document['status'] == 'complete' and document['points'][0]['status'] == 'ok'
        state = document['points'][0]['result']['tp_result']
        assert state.get('ionized', False) == ion and abs(state['temperature_K']-temperature) < 1e-3
        assert abs(state['pressure_Pa']-pressure) < 1e-8
        actual = {item['name']: item for item in state['species']}
        assert set(actual) == set(names)
        for name in names:
            assert actual[name]['phase'] == phases[name] and actual[name].get('charge', 0) == species[name].charge
            assert not actual[name].get('solution_group')
            assert abs(actual[name]['amount_mol']/basis-expected[name]) < 1e-6, (name, actual[name], expected[name])
        for elem in (('K', 'Na') if mixed else ('Na',)):
            total = sum(actual[n]['amount_mol']/basis * species[n].composition.get(elem, 0) for n in names)
            assert abs(total-1) < 1e-9
        positive = sum(actual[n]['amount_mol']*max(species[n].charge, 0) for n in names)
        negative = sum(actual[n]['amount_mol']*max(-species[n].charge, 0) for n in names)
        if ion and mixed:
            assert positive > 0 and negative > 0 and abs(positive-negative) < 1e-9*max(positive,negative)
            assert abs(state['charge_residual_mol']-(positive-negative)) < 1e-9*max(positive,negative)
        else:
            assert positive == negative == 0
        for key, value in (('enthalpy_J', h), ('entropy_J_per_K', s), ('gibbs_energy_J', h-temperature*s)):
            assert abs(state['properties'][key]/basis-value) < 1e-6*max(1, abs(value)), key
        if not mixed:
            assert state['properties']['ideal_gas_volume_m3'] == 0
            assert any('объём конденсата неизвестен' in w for w in document['warnings'])
        assert state['max_kkt_residual'] < 1e-8
        print(f'{"Ion" if ion else "Noion"} P,S {temperature:g} K: {"gas+condensate" if mixed else "condensate only"} agrees with Cantera')

# A bracket crossing the sodium melting range cannot be interpolated safely.
bad = run('<Noion>P=.1,S=1,[Na]=1;', '--candidates', 'Na,Na2,Na(L),Na(cr)', '--t-min', '350', '--t-max', '400')
assert bad.returncode != 0, (bad.stdout, bad.stderr)
print('Phase transition rejected')
