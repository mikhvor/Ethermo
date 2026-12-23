"""Independent NoSol sodium checks against Cantera with the same NASA9 data.

Usage: py -3.12 tests/dos_nosol_cantera.py <ethermo.exe>
The constant-Cp continuation is a model assumption, not validated ASTRA data.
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
original, _, ranges = nasa.load_species(['Na', 'Na2', 'Na(L)'])
liquid = original['Na(L)']
edge = ranges['Na(L)'][0][0]
assert edge > 320
R = ct.gas_constant / 1000  # J/(mol K)
cp_edge = liquid.thermo.cp(edge) / 1000
h_edge = liquid.thermo.h(edge) / 1000
s_edge = liquid.thermo.s(edge) / 1000
# NASA9 constant Cp/R, with integration constants chosen for H and S
# continuity. The source values and 1-bar standard state come from Cantera's
# independently parsed NASA record, not from Ethermo's extrapolated result.
a3 = cp_edge / R
coeff = [0., 0., a3, 0., 0., 0., 0.,
         h_edge / R - a3 * edge,
         s_edge / R - a3 * math.log(edge)]
base = list(map(float, liquid.thermo.coeffs))
assert base[0] == 1 and base[1] == edge
extended = ct.Nasa9PolyMultiTempRegion(300, base[2], liquid.thermo.reference_pressure,
                                      [2, 300, edge, *coeff, *base[1:]])
for fn in ('cp', 'h', 's'):
    actual = getattr(extended, fn)(math.nextafter(edge, 0.))
    expected = getattr(liquid.thermo, fn)(edge)
    assert abs(actual - expected) < 1e-10 * max(1, abs(expected)), (fn, actual, expected)


def run(text, *args):
    with tempfile.TemporaryDirectory(prefix='ethermo-nosol-') as td:
        path = Path(td) / 'job.txt'
        path.write_text(text, encoding='utf-8')
        return subprocess.run([str(exe), '--dos-file', str(path), *args],
                              capture_output=True, encoding='utf-8')


def success(text, *args):
    proc = run(text, *args)
    assert proc.returncode == 0, (proc.returncode, proc.stderr, proc.stdout)
    doc = json.loads(proc.stdout)
    assert doc['status'] == 'complete' and doc['points'][0]['status'] == 'ok'
    assert doc['thermodynamic_data']['kind'] == 'transformed_NASA9_pinned'
    assert doc['thermodynamic_data']['standard_pressure_Pa'] == liquid.thermo.reference_pressure
    assert any('experimental' in w.casefold() or 'эксперимент' in w.casefold() for w in doc['warnings'])
    assert any(x['solid'] == 'Na(cr)' and x['liquid'] == 'Na(L)' for x in doc['no_sol']['mappings'])
    assert any(x['liquid'] == 'Na(L)' and x['original_minimum_K'] == edge for x in doc['no_sol']['extrapolations'])
    return doc


def near(actual, expected, tolerance=1e-8):
    assert math.isfinite(actual) and abs(actual - expected) <= tolerance * max(1, abs(expected)), (actual, expected)


def check(state, temp, atoms):
    by_name = {s['name']: s for s in state['species']}
    assert by_name['Na(L)']['amount_mol'] > 0
    near(sum(s['amount_mol'] * (2 if s['name'] == 'Na2' else 1) for s in state['species']), atoms)
    # In gas/liquid equilibrium each gas chemical potential equals the
    # appropriate multiple of the liquid chemical potential. Their summed
    # saturation pressures are far below the imposed pressure, independently
    # confirming that this is a stable pure-liquid state in the ideal model.
    g_liquid = extended.h(temp) - temp * extended.s(temp)
    saturation = 0.
    for name, count in (('Na', 1), ('Na2', 2)):
        thermo = original[name].thermo
        g_gas = thermo.h(temp) - temp * thermo.s(temp)
        saturation += thermo.reference_pressure * math.exp((count * g_liquid - g_gas) / (ct.gas_constant * temp))
    assert saturation < 1e-8 * state['pressure_Pa'], saturation
    near(by_name['Na(L)']['amount_mol'], atoms)
    assert sum(s['amount_mol'] for s in state['species'] if s['phase'] == 'gas') < 1e-8
    props = state['properties']
    near(props['enthalpy_J'], atoms * extended.h(temp) / 1000)
    near(props['entropy_J_per_K'], atoms * extended.s(temp) / 1000)
    near(props['frozen_heat_capacity_J_per_K'], atoms * extended.cp(temp) / 1000)
    near(props['gibbs_energy_J'], atoms * (extended.h(temp) - temp * extended.s(temp)) / 1000)


before = subprocess.run([str(exe), '--catalog'], capture_output=True, check=True).stdout
tp = success('<Noion<NoSol>P=.1,T=300,(100%Na);')
atoms = tp['input']['element_moles']['Na']
check(tp['points'][0]['result'], 300, atoms)
target = atoms * extended.h(320) / 1000
hp = success(f'<Noion<NoSol>P=.1,I={target/1000:.17g},(100%Na);', '--t-min', '310', '--t-max', '330')
result = hp['points'][0]['result']
near(result['tp_result']['temperature_K'], 320, 1e-6)
near(result['enthalpy_residual_J'], 0, 1e-4)
check(result['tp_result'], 320, atoms)
# NoSol may synthesize carbon liquid within its documented interval.
carbon = run('<Noion<NoSol>P=.1,T=300,(100%C);')
assert carbon.returncode == 0, carbon.stderr
doc = json.loads(carbon.stdout)
assert doc['no_sol']['carbon_model']
assert {'solid': 'C(gr)', 'liquid': 'C(L)'} in doc['no_sol']['mappings']
species = {s['name']: s['amount_mol'] for s in doc['points'][0]['result']['species']}
assert 'C(gr)' not in species
near(species['C(L)'], doc['input']['element_moles']['C'])
outside = run('<Noion<NoSol>P=.1,T=6001,(100%C);')
assert outside.returncode != 0 and '6000' in outside.stderr
after = subprocess.run([str(exe), '--catalog'], capture_output=True, check=True).stdout
assert before == after, 'NoSol modified the original catalog'
print('NoSol Na continuity, TP, inverse HP and carbon model limits verified')
