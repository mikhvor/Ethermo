"""Independent ionized DOS V,U with condensed phases; requires Cantera/SciPy.

Run: py -3.12 tests/dos_uv_condensed_cantera.py <ethermo.exe>
Both implementations use the same NASA9 data.  Condensed volume is ignored;
this comparison tests the approximation, not physical accuracy or ASTRA data.
"""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import cantera as ct

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
import nasa_alkali_cantera as nasa

exe = Path(sys.argv[1]).resolve()
gas_names = ['K', 'Na', 'K2', 'Na2', 'KNa', 'K+', 'Na+', 'K-', 'Na-', 'K2+', 'e-']
liquids = ['K(L)', 'Na(L)']
names = gas_names + liquids
species, phases, _ = nasa.load_species(names)
assert all(phases[n] == 'gas' for n in gas_names)
assert all(phases[n] == 'condensed' for n in liquids)
R = ct.gas_constant / 1000  # J / mol / K
T, P = 1300., 1e6
# One kilogram basis using the same atomic weights as Ethermo, not Cantera's
# slightly different default mass weights.
basis = 1 / (.0390983 + .02298977)
gas = ct.Solution(name='gas', thermo='ideal-gas', species=[species[n] for n in gas_names])
gas.TPX = T, P, {'K': 1, 'Na': 1}
components = [(gas, 2 * basis)]
for name in liquids:
    data = dict(species[name].input_data)
    data['equation-of-state'] = {'model': 'constant-volume', 'molar-volume': '1e-20 m^3/kmol'}
    phase = ct.Solution(name=name, thermo='fixed-stoichiometry', species=[ct.Species.from_dict(data)])
    phase.TP = T, P
    components.append((phase, 0.))
mix = ct.Mixture(components)
mix.T, mix.P = T, P
mix.equilibrate('TP', solver='vcs', rtol=1e-12, max_steps=50000)
expected = dict(zip(mix.species_names, map(float, mix.species_moles)))
assert sum(expected[n] for n in liquids) > 1e-6
assert sum(expected[n] * max(species[n].charge, 0) for n in gas_names) > 0
assert expected['e-'] > 0
h = sum(expected[n] * species[n].thermo.h(T) / 1000 for n in names)
volume = sum(expected[n] for n in gas_names) * R * T / P
energy = h - P * volume


def run(text, *args):
    with tempfile.TemporaryDirectory(prefix='ethermo-uv-condensed-') as td:
        path = Path(td) / 'job.txt'
        path.write_text(text, encoding='utf-8')
        return subprocess.run([str(exe), '--dos-file', str(path), *args],
                              capture_output=True, encoding='utf-8')


def near(actual, expected_value, tol=2e-5):
    assert math.isfinite(actual) and abs(actual - expected_value) <= tol * max(1, abs(expected_value)), (actual, expected_value)


source = f'<Ion>V={volume:.17g},U={energy/1000:.17g},[K]=1,[Na]=1;'
args = ('--candidates', ','.join(names), '--t-min', '1299.9', '--t-max', '1300.1')
proc = run(source, *args)
assert proc.returncode == 0, (proc.returncode, proc.stderr, proc.stdout)
doc = json.loads(proc.stdout)
assert doc['status'] == 'complete' and doc['points'][0]['status'] == 'ok'
result = doc['points'][0]['result']
state = result['tv_result']
assert state['ionized'] and state['volume_model'] == 'gas_only_condensed_volume_ignored'
assert any('condensed' in w.casefold() and 'volume' in w.casefold() for w in result['warnings'])
near(state['temperature_K'], T, 1e-6)
near(state['pressure_Pa'], P)
near(state['properties']['ideal_gas_volume_m3'], volume, 1e-8)
near(state['properties']['enthalpy_J'] - state['pressure_Pa'] * volume, energy)
assert abs(result['internal_energy_residual_J']) <= 1.01e-8 * result['energy_scale_J']
actual = {x['name']: x for x in state['species']}
assert set(actual) == set(names)
for name in names:
    near(actual[name]['amount_mol'], expected[name], 2e-4)
assert sum(actual[n]['amount_mol'] for n in liquids) > 1e-6
for element in ('K', 'Na'):
    near(sum(actual[n]['amount_mol'] * species[n].composition.get(element, 0) for n in names), basis, 1e-8)
charge = sum(actual[n]['amount_mol'] * species[n].charge for n in names)
assert abs(charge) < 1e-8 * max(1, basis)
near(sum(actual[n]['amount_mol'] for n in gas_names) * R * state['temperature_K'] / state['pressure_Pa'], volume, 1e-8)
text = run(source, *args, '--dos-output')
assert text.returncode == 0 and 'U (без объёма конденсатов)' in text.stdout
print('Ionized V,U and liquid phases agree with independent Cantera/VCS at fixed T,P')

# Original ASTRA EXAMPLE5 has a different thermochemical database. Check only
# conservation and the stated gas-volume approximation, not numerical equality.
example = run('<Ion>V=.0583,U=0,[Zr]=1,[O]=2;', '--t-min', '5500', '--t-max', '5999')
assert example.returncode == 0, (example.returncode, example.stderr, example.stdout)
doc = json.loads(example.stdout)
result = doc['points'][0]['result']
state = result['tv_result']
assert doc['status'] == 'complete' and state['volume_model'] == 'gas_only_condensed_volume_ignored'
assert any(x['phase'] == 'condensed' and x['amount_mol'] > 1e-6 for x in state['species'])
assert abs(result['internal_energy_residual_J']) <= 1.01e-8 * result['energy_scale_J']
near(state['properties']['ideal_gas_volume_m3'], .0583, 1e-8)
assert abs(sum(x.get('charge', 0) * x['amount_mol'] for x in state['species'])) < 1e-8
assert any('condensed' in w.casefold() and 'volume' in w.casefold() for w in result['warnings'])
print('EXAMPLE5-style ionized V,U returns gas-volume approximation with conservation')

# Finite volume requires a gas; a charged candidate set requires electrons.
for bad in (('--candidates', 'K(L),Na(L)'), ('--candidates', 'K,Na,K+')):
    rejected = run(source, *bad, '--t-min', '1299.9', '--t-max', '1300.1')
    assert rejected.returncode != 0, (bad, rejected.stdout, rejected.stderr)
    if rejected.stdout:
        assert json.loads(rejected.stdout)['status'] != 'complete'
print('Condensed-only and electron-free ion sets fail explicitly')
