"""Independent NoSol nozzle check using a deliberately clipped NASA catalog.

Usage: py -3.12 tests/nosol_nozzle_positive_cantera.py <test-helper.exe> <ethermo.exe>
Both implementations use the same NASA9 data; this is not physical validation.
"""
import json
import math
from pathlib import Path
import subprocess
import sys

import cantera as ct
from scipy.optimize import brentq
helper = Path(sys.argv[1]).resolve()
# The shared NASA parser reads --catalog from argv[1] on import.
sys.argv = [sys.argv[0], str(Path(sys.argv[2]).resolve())]
import nasa_alkali_cantera as nasa

run = subprocess.run([str(helper)], capture_output=True, encoding='utf-8', check=True)
doc = json.loads(run.stdout)
assert doc['status'] == 'complete'
assert {x['liquid'] for x in doc['no_sol']['extrapolations']} == {'K(L)', 'Na(L)'}
assert all(x['original_minimum_K'] == 1100 for x in doc['no_sol']['extrapolations'])

gas_names = ['K', 'Na', 'K2', 'Na2', 'KNa']
liquid_names = ['K(L)', 'Na(L)']
species, _, _ = nasa.load_species(gas_names + liquid_names)
R = ct.gas_constant / 1000
for name in liquid_names:
    original = species[name]
    edge = 1100.
    cp = original.thermo.cp(edge) / 1000
    h = original.thermo.h(edge) / 1000
    s = original.thermo.s(edge) / 1000
    c = [0., 0., cp/R, 0., 0., 0., 0., h/R-cp/R*edge, s/R-cp/R*math.log(edge)]
    base = list(map(float, original.thermo.coeffs))
    assert base[0] == 1 and base[1] < edge < base[2]
    extension = ct.Nasa9PolyMultiTempRegion(1008.9, base[2], original.thermo.reference_pressure,
                                           [2, 1008.9, edge, *c, edge, base[2], *base[3:]])
    modified = ct.Species.from_dict(dict(original.input_data))
    modified.thermo = extension
    species[name] = modified

initial = doc['input']['element_moles']

def equilibrium(t, p):
    gas = ct.Solution(name='gas', thermo='ideal-gas', species=[species[n] for n in gas_names])
    gas.TPX = t, p, {'K': initial['K'], 'Na': initial['Na']}
    components = [(gas, initial['K'] + initial['Na'])]
    for name in liquid_names:
        data = dict(species[name].input_data)
        data['equation-of-state'] = {'model': 'constant-volume', 'molar-volume': '1e-20 m^3/kmol'}
        phase = ct.Solution(name=name, thermo='fixed-stoichiometry', species=[ct.Species.from_dict(data)])
        phase.TP = t, p
        components.append((phase, 0.))
    mix = ct.Mixture(components)
    mix.T, mix.P = t, p
    mix.equilibrate('TP', solver='vcs', rtol=1e-12, max_steps=50000)
    amounts = dict(zip(mix.species_names, map(float, mix.species_moles)))
    h = sum(amounts[n] * species[n].thermo.h(t) / 1000 for n in gas_names + liquid_names)
    entropy = sum(amounts[n] * species[n].thermo.s(t) / 1000 for n in gas_names + liquid_names)
    ngas = sum(amounts[n] for n in gas_names)
    entropy -= R * sum(amounts[n] * math.log(amounts[n] / ngas * p / 1e5)
                       for n in gas_names if amounts[n] > 0)
    return h, entropy, amounts

def near(actual, expected, tolerance=.002):
    assert math.isfinite(actual) and math.isfinite(expected)
    assert abs(actual - expected) <= tolerance * max(abs(expected), 1e-12), (actual, expected)

h0, s0, chamber_amounts = equilibrium(1010., 1e5)
t1 = brentq(lambda t: equilibrium(t, 99000.)[1] - s0, 1008.9, 1010.1, xtol=1e-9)
h1, s1, exit_amounts = equilibrium(t1, 99000.)
assert t1 < 1100 and chamber_amounts['Na(L)'] > 0 and exit_amounts['Na(L)'] > 0
point = doc['points'][0]
assert any(a['name'] == 'Na(L)' and a['amount_mol'] > 0 for a in point['result']['species'])
section = point['nozzle']['sections'][0]
state = section['exit_state']
near(state['temperature_K'], t1, 1e-5)
near(point['result']['properties']['enthalpy_J'], h0)
near(point['result']['properties']['entropy_J_per_K'], s0)
near(state['properties']['enthalpy_J'], h1)
near(state['properties']['entropy_J_per_K'], s1)
near(section['velocity_m_s'], math.sqrt(2 * (h0 - h1)))
assert any(a['name'] == 'Na(L)' and a['amount_mol'] > 0 for a in state['species'])
assert any('condensed volume' in w.lower() for w in section['warnings'])
print('NoSol nozzle with active extrapolated liquid agrees with Cantera/VCS')
