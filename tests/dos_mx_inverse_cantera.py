"""Optional: py -3.12 tests/dos_mx_inverse_cantera.py <ethermo.exe>.

Independent Cantera/SciPy references use the same NASA9 input data. They
verify numerical consistency, not experimental accuracy or nonideal mixtures.
The volume-mode reference intentionally neglects condensed-phase volume.
"""
import json
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

import numpy as np
from scipy.optimize import root

if len(sys.argv) != 2:
    raise SystemExit('Usage: py -3.12 tests/dos_mx_inverse_cantera.py <ethermo.exe>')
exe = Path(sys.argv[1]).resolve()
test_dir = Path(__file__).resolve().parent
sys.path.insert(0, str(test_dir))

# These reference scripts also exercise the forward DOS modes, and return the
# independent equations and thermodynamic properties used below.
sys.argv = [str(test_dir / 'dos_mx_cantera.py'), str(exe)]
neutral = runpy.run_path(str(test_dir / 'dos_mx_cantera.py'))
sys.argv = [str(test_dir / 'dos_mx_ion_cantera.py'), str(exe)]
ion = runpy.run_path(str(test_dir / 'dos_mx_ion_cantera.py'))

T = 1300.0
basis = 1 / (.0390983 + .02298977)
bracket = ('--t-min', '1299.9', '--t-max', '1300.1')


def run_job(source, *args):
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp) / 'input.txt'
        path.write_text(source, encoding='utf-8')
        return subprocess.run([str(exe), '--dos-file', str(path), *args],
                              capture_output=True, encoding='utf-8')


def read_success(source, *args):
    proc = run_job(source, *args)
    assert proc.returncode == 0, (source, proc.returncode, proc.stdout, proc.stderr)
    document = json.loads(proc.stdout)
    assert document['status'] == 'complete' and document['points'][0]['status'] == 'ok', document
    return document, document['points'][0]['result']


def near(actual, expected, tolerance=1e-5):
    assert abs(actual - expected) < tolerance * max(1, abs(expected)), (actual, expected)


for pressure in (450000.0, 1000000.0):
    cantera = ion['reference'](T, pressure)
    if cantera['gas_mol']:
        expected, err = ion['refine'](cantera)
        assert err < 1e-11
    else:
        expected = np.array([cantera['amount_mol'][n] for n in ion['names']])
    props = ion['properties'](expected, T, pressure)
    for axis, key in (('I', 'H_J'), ('S', 'S_J_K')):
        target = props[key] * basis / 1000
        source = f'<Ion>P={pressure/1e6}, {axis}={target:.17g},[K]=1,[Na]=1,MX1=k*K,k*Na;'
        document, result = read_success(source, *bracket)
        state = result['tp_result']
        assert state['ionized'] and state['model'] == 'ideal-gas-ideal-solution'
        assert any('ion' in w.casefold() or 'ион' in w.casefold() for w in document['warnings'])
        near(state['temperature_K'], T, 1e-6)
        near(state['pressure_Pa'], pressure, 1e-10)
        by_name = {v['name']: v for v in state['species']}
        assert set(by_name) == set(ion['names'])
        values = np.array([by_name[n]['amount_mol'] / basis for n in ion['names']])
        assert np.all(np.isfinite(values)) and np.all(values >= 0)
        assert np.max(np.abs(values - expected)) < 1e-5
        for element in ('K', 'Na'):
            balance = sum(values[i] * ion['species'][n].composition.get(element, 0)
                          for i, n in enumerate(ion['names']))
            near(balance, 1, 1e-9)
        pos = sum(values[i] * max(ion['species'][n].charge, 0) for i, n in enumerate(ion['names']))
        neg = sum(values[i] * max(-ion['species'][n].charge, 0) for i, n in enumerate(ion['names']))
        if cantera['gas_mol']:
            assert pos > 0 and neg > 0 and abs(pos-neg) < 1e-8 * max(pos, neg)
            assert abs(state['charge_residual_mol']/basis - (pos-neg)) < 1e-8 * max(pos, neg)
        else:
            assert pos == neg == 0
            assert state['properties']['ideal_gas_volume_m3'] == 0
            assert any('объём конденсата неизвестен' in w for w in document['warnings'])
        for name in ion['liquid_names']:
            assert by_name[name]['solution_group'] == 'MX1'
        for name, reference_key in (('enthalpy_J', 'H_J'), ('entropy_J_per_K', 'S_J_K'), ('gibbs_energy_J', 'G_J')):
            near(state['properties'][name] / basis, props[reference_key])
        assert state['max_kkt_residual'] < 1e-8
        print(f'Ion MX P,{axis}: {pressure/1e6:g} MPa matches Cantera/SciPy')


pressure = 450000.0
seed = np.array([.713817765252, .555522620828, .027966895002, .056442324280,
                 .098912182563, .131336262182, .232680548050])
solution = root(lambda z: neutral['equations'](np.exp(z), pressure), np.log(seed), tol=1e-12)
expected = np.exp(solution.x)
assert np.max(np.abs(neutral['equations'](expected, pressure))) < 1e-12
props = neutral['properties'](expected, pressure)
volume = expected[:5].sum() * basis * neutral['R'] * T / pressure
energy = props['enthalpy_J'] * basis - pressure * volume
for axis, target in (('U', energy / 1000), ('S', props['entropy_J_per_K'] * basis / 1000)):
    source = f'<Noion>V={volume:.17g},{axis}={target:.17g},[K]=1,[Na]=1,MX1=k*K,k*Na;'
    document, result = read_success(source, *bracket)
    state = result['tv_result']
    assert state['volume_model'] == 'gas_only_condensed_volume_ignored'
    assert any('Объём конденсата не учитывается' in w for w in document['warnings'])
    near(state['temperature_K'], T, 1e-6)
    near(state['pressure_Pa'], pressure, 1e-5)
    near(state['properties']['ideal_gas_volume_m3'], volume, 1e-8)
    near(state['properties']['internal_energy_J'], energy)
    by_name = {v['name']: v for v in state['species']}
    assert set(by_name) == set(neutral['names'])
    values = np.array([by_name[n]['amount_mol']/basis for n in neutral['names']])
    assert np.max(np.abs(values - expected)) < 1e-5
    assert np.max(np.abs(neutral['atoms'] @ values - 1)) < 1e-9
    for name in ('K(L)', 'Na(L)'):
        assert by_name[name]['solution_group'] == 'MX1'
    for name, value in props.items():
        near(state['properties'][name] / basis, value)
    assert state['max_kkt_residual'] < 1e-8
    report = run_job(source, *bracket, '--dos-output')
    assert report.returncode == 0, (report.stdout, report.stderr)
    assert 'U (без объёма конденсатов)' in report.stdout
    print(f'Neutral MX V,{axis}: T, P, H/S/U and phases match independent root')

# The ionized reference fixes the volume through all gaseous species,
# including electrons. It is independent of Ethermo's pressure search.
ion_expected, err = ion['refine'](ion['reference'](T, pressure))
assert err < 1e-11
ion_props = ion['properties'](ion_expected, T, pressure)
ion_v = ion_expected[:len(ion['gas_names'])].sum() * basis * neutral['R'] * T / pressure
ion_u = ion_props['H_J'] * basis - pressure * ion_v
for axis, target in (('T', T), ('U', ion_u / 1000), ('S', ion_props['S_J_K'] * basis / 1000)):
    source = f'<Ion>V={ion_v:.17g},{axis}={target:.17g},[K]=1,[Na]=1,MX1=k*K,k*Na;'
    document, result = read_success(source, *bracket)
    state = result if axis == 'T' else result['tv_result']
    assert state['ionized'] and state['volume_model'] == 'gas_only_condensed_volume_ignored'
    near(state['temperature_K'], T, 1e-6)
    near(state['pressure_Pa'], pressure, 1e-6)
    near(state['properties']['ideal_gas_volume_m3'], ion_v, 1e-9)
    near(state['properties']['internal_energy_J'], ion_u)
    near(state['properties']['entropy_J_per_K'], ion_props['S_J_K'] * basis)
    by_name = {v['name']: v for v in state['species']}
    assert set(by_name) == set(ion['names'])
    values = np.array([by_name[n]['amount_mol'] / basis for n in ion['names']])
    assert np.max(np.abs(values/ion_expected - 1)) < 1e-5
    assert all(by_name[n]['solution_group'] == 'MX1' for n in ion['liquid_names'])
    charges = np.array([ion['species'][n].charge for n in ion['names']])
    positive = values @ np.maximum(charges, 0)
    assert positive > 0 and abs(values @ charges) < 1e-9 * positive
    print(f'Ion MX V,{axis} matches Cantera/SciPy')

# Inputs that remain unsupported must fail explicitly.
for source in (f'<Ion>V={volume:.17g},U={energy/1000:.17g},[K]=1,[Na]=1,FIX=-1*Na-.1,MX1=k*K,k*Na;',
               f'<Ion>V={volume:.17g},T=1300,[K]=1,[Na]=1,MX1=k*K(1$0$0$0),k*Na;'):
    failed = run_job(source, *bracket)
    assert failed.returncode != 0 and ('MX' in failed.stderr or 'MX' in failed.stdout), failed

boundary = run_job('<Ion>P=.45,S=1,[K]=1,[Na]=1,MX1=k*K,k*Na;', '--t-min', '300', '--t-max', '400')
assert boundary.returncode == 3
boundary_document = json.loads(boundary.stdout)
assert boundary_document['points'][0]['status'] == 'error'
assert any('boundar' in warning.lower() for warning in boundary_document['warnings'])
print('Unsupported anion FIX, nonideal ion solution and phase-boundary inputs fail explicitly')
