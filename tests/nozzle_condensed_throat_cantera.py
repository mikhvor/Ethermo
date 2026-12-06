"""Independent two-phase throat check, sharing NASA9 data, not experimental validation.

Usage: py -3.12 tests/nozzle_condensed_throat_cantera.py <fixture.exe> <ethermo.exe>
"""
import json
import math
from pathlib import Path
import subprocess
import sys

import cantera as ct
from scipy.optimize import brentq, minimize_scalar

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
fixture = Path(sys.argv[1]).resolve()
sys.argv = [sys.argv[0], str(Path(sys.argv[2]).resolve())]
import nasa_alkali_cantera as nasa

doc = json.loads(subprocess.run([str(fixture)], capture_output=True, encoding='utf-8', check=True).stdout)
gas_names = ['Ar', 'Zr', 'O', 'O2', 'ZrO2']
liquid = 'ZrO2(L)'
species, phases, _ = nasa.load_species(gas_names + [liquid])
assert phases[liquid] == 'condensed' and all(phases[n] == 'gas' for n in gas_names)
R = ct.gas_constant / 1000
basis = doc['basis_kg']

def equilibrium(t, p):
    gas = ct.Solution(name='gas', thermo='ideal-gas', species=[species[n] for n in gas_names])
    gas.TPX = t, p, {'Ar': .1, 'ZrO2': 1.}
    data = dict(species[liquid].input_data)
    data['equation-of-state'] = {'model': 'constant-volume', 'molar-volume': '1e-20 m^3/kmol'}
    phase = ct.Solution(name='liquid', thermo='fixed-stoichiometry', species=[ct.Species.from_dict(data)])
    phase.TP = t, p
    mix = ct.Mixture([(gas, 1.1), (phase, 0.)])
    mix.T, mix.P = t, p
    mix.equilibrate('TP', solver='vcs', rtol=1e-12, max_steps=50000)
    amounts = dict(zip(mix.species_names, map(float, mix.species_moles)))
    ngas = sum(amounts[n] for n in gas_names)
    h = sum(amounts[n]*species[n].thermo.h(t)/1000 for n in amounts)
    s = sum(amounts[n]*species[n].thermo.s(t)/1000 for n in amounts)
    s -= R*sum(amounts[n]*math.log(amounts[n]/ngas*p/1e5) for n in gas_names if amounts[n]>0)
    return h, s, ngas*R*t/p, amounts

def near(actual, expected, rel=.003):
    assert math.isfinite(actual) and math.isfinite(expected)
    assert abs(actual-expected) <= rel*max(abs(expected), 1e-12), (actual, expected)

h0, s0, _, initial = equilibrium(3500., 1e5)
assert initial[liquid] > 0

def expansion(p):
    t = brentq(lambda value: equilibrium(value, p)[1]-s0, 3100., 3500., xtol=1e-8)
    h, s, volume, amounts = equilibrium(t,p)
    assert amounts[liquid] > 0 and h < h0
    w = math.sqrt(2*(h0-h)/basis)
    return t, h, s, volume/basis, amounts, w, w/(volume/basis)

opt = minimize_scalar(lambda p: -expansion(p)[6], bounds=(40000., 85000.),
                      method='bounded', options={'xatol': .1})
assert opt.success
p = opt.x
t, h, s, volume, amounts, w, flux = expansion(p)
assert 40000 < p < 85000
state = doc['throat']
near(state['temperature_K'],t,1e-4)
near(state['pressure_Pa'],p,1e-3)
near(doc['velocity_m_s'],w,2e-3)
near(doc['mass_flux_kg_m2_s'],flux,2e-3)
near(state['properties']['enthalpy_J'],h,1e-4)
near(state['properties']['entropy_J_per_K'],s,1e-5)
near(state['properties']['ideal_gas_volume_m3']/basis,volume,1e-4)
for step in (1e-3, 5e-4):
    va = expansion(p*(1-step))[3]
    vb = expansion(p*(1+step))[3]
    speed = math.sqrt(-volume**2 * (2*p*step)/(vb-va))
    near(doc['sound_speed_m_s'],speed,2e-3)
actual = {x['name']: x['amount_mol'] for x in state['species']}
assert actual[liquid] > 0 and doc['warning_two_phase']
assert state['volume_model']=='gas_only_condensed_volume_ignored'
for name in gas_names+[liquid]:
    if amounts[name] > 1e-9:
        near(actual[name],amounts[name],.003)
for element, total in [('Ar',.1),('Zr',1.),('O',2.)]:
    computed = sum(actual[n]*species[n].composition.get(element,0) for n in actual)
    near(computed,total,1e-8)
assert abs(sum(x.get('charge',0)*x['amount_mol'] for x in state['species'])) < 1e-12
print('Condensed throat: Cantera/VCS isentrope, flux maximum, sound derivative and balances passed')
