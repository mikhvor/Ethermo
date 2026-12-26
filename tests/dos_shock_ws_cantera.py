"""Independent DOS Shock/WS checks against Cantera/SciPy NASA9.

Usage: py -3.12 tests/dos_shock_ws_cantera.py <ethermo.exe>
Both implementations use the same NASA9 records; this is not experimental
validation. WS is interpreted as the material velocity jump, an inference
from several original ASTRA reports for one upstream composition.
"""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import cantera as ct
from scipy.optimize import brentq, root

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
import nasa_alkali_cantera as nasa

exe = Path(sys.argv[1]).resolve()
names = ['N2', 'N', 'O2', 'O', 'NO']
species, phases, _ = nasa.load_species(names)
assert all(phases[name] == 'gas' for name in names)
gas = ct.Solution(name='gas', thermo='ideal-gas', species=[species[name] for name in names])
# Normalize with Ethermo's NASA atomic masses; Cantera's default element
# weights differ slightly, so its mass-based properties are not the basis.
initial_moles = {'N2': .79/.0280134, 'O2': .21/.0319988}
nitrogen_atoms = 2*initial_moles['N2']
R = ct.gas_constant/1000


def reference(temperature, pressure):
    gas.TPX = temperature, pressure, initial_moles
    gas.equilibrate('TP', solver='gibbs', rtol=1e-12, max_steps=50000)
    n_total = nitrogen_atoms/sum(gas.X[i]*species[name].composition.get('N', 0)
                                 for i, name in enumerate(names))
    return {'h': gas.enthalpy_mole/1000*n_total, 's': gas.entropy_mole/1000*n_total,
            'v': n_total*R*temperature/pressure,
            'amount': {name: float(gas.X[i]*n_total)
                       for i, name in enumerate(names)}}


def run(text, *args):
    with tempfile.TemporaryDirectory() as td:
        path = Path(td)/'shock.txt'
        path.write_text(text, encoding='utf-8')
        return subprocess.run([str(exe), '--dos-file', str(path), *args],
                              capture_output=True, encoding='utf-8')


def success(source, *args):
    proc = run(source, *args)
    assert proc.returncode == 0, (source, proc.returncode, proc.stdout, proc.stderr)
    document = json.loads(proc.stdout)
    assert document['status'] == 'complete' and document['points'][0]['status'] == 'ok', document
    return document


def near(actual, expected, tolerance=2e-6):
    assert math.isfinite(actual) and abs(actual-expected) < tolerance*max(1, abs(expected)), (actual, expected)


# Choose a known downstream pressure, solve the energy Hugoniot independently,
# and use the independently obtained material velocity jump as the DOS WS input.
p1, p2, t1 = 100000., 300000., 1300.
upstream = reference(t1, p1)
u1 = upstream['h'] - p1*upstream['v']


def hugoniot(temperature):
    down = reference(temperature, p2)
    return down['h'] - p2*down['v'] - u1 - .5*(p1+p2)*(upstream['v']-down['v'])


t2 = brentq(hugoniot, t1, 2500., xtol=1e-9)
downstream = reference(t2, p2)
dv = upstream['v']-downstream['v']
assert dv > 0
jump = math.sqrt((p2-p1)*dv)
front = math.sqrt((p2-p1)/dv)*upstream['v']
source = (f'<Noion<Shock>P=.1,I={upstream["h"]/1000:.17g},V={upstream["v"]:.17g},'
          f'WS={jump:.17g},(79%N2),(21%O2);')
args = ('--candidates', ','.join(names), '--t-min', '1200', '--t-max', '2500')
doc = success(source, *args)
near(doc['input']['shock_velocity_m_s'], jump, 1e-12)
result = doc['points'][0]['result']
state = result['tp_result']
near(state['temperature_K'], t2)
near(state['pressure_Pa'], p2)
near(state['properties']['enthalpy_J'], downstream['h'])
near(state['properties']['entropy_J_per_K'], downstream['s'])
near(state['properties']['ideal_gas_volume_m3'], downstream['v'])
near(result['particle_velocity_jump_m_s'], jump)
near(result['shock_speed_relative_to_upstream_m_s'], front)
near(result['internal_energy_J_kg'], downstream['h']-p2*downstream['v'])
assert abs(result['hugoniot_residual_J_kg']) < 1e-6*max(1, abs(u1))
actual = {x['name']: x for x in state['species']}
assert set(actual) == set(names)
for name in names:
    assert actual[name]['phase'] == 'gas'
    near(actual[name]['amount_mol'], downstream['amount'][name], 2e-6)
for element, amount in doc['input']['element_moles'].items():
    if amount:
        total = sum(actual[n]['amount_mol']*species[n].composition.get(element, 0) for n in names)
        assert abs(total/amount-1) < 1e-9, (element, total, amount)
assert state['max_kkt_residual'] < 1e-8
assert any('ASTRA' in warning for warning in doc['warnings'])
report = run(source, *args, '--dos-output')
assert report.returncode == 0 and 'УДАРНАЯ ВОЛНА' in report.stdout
assert 'относительно исходного газа' in report.stdout
print('Shock WS: N/O equilibrium, conservation and distinct velocities match Cantera/SciPy')

# The same WS is m/s in technical units; pressures and I are converted.
tech = (f'<Noion<Shock<InTE>P={p1/98066.5:.17g},I={upstream["h"]/4184:.17g},'
        f'V={upstream["v"]:.17g},WS={jump:.17g},(79%N2),(21%O2);')
tech_doc = success(tech, *args)
near(tech_doc['input']['shock_velocity_m_s'], jump, 1e-12)
near(tech_doc['points'][0]['result']['tp_result']['pressure_Pa'], p2)
near(tech_doc['points'][0]['result']['particle_velocity_jump_m_s'], jump)
print('Shock WS technical units agree')

# An automatically selected N2/N set is not silently replaced by manual N2.
single = ct.Solution(name='nitrogen', thermo='ideal-gas', species=[species['N2']])
single.TPX = t1, p1, {'N2': 1}
n_single = 1/.0280134
h_single, v_single = single.enthalpy_mole/1000*n_single, n_single*R*t1/p1
u_single = h_single-p1*v_single
def single_hugoniot(t):
    single.TPX = t, p2, {'N2': 1}
    volume = n_single*R*t/p2
    return single.enthalpy_mole/1000*n_single-p2*volume-u_single-.5*(p1+p2)*(v_single-volume)
t_single = brentq(single_hugoniot, t1, 2500.)
single.TPX = t_single, p2, {'N2': 1}
single_jump = math.sqrt((p2-p1)*(v_single-n_single*R*t_single/p2))
auto_source = (f'<Noion<Shock>P=.1,I={h_single/1000:.17g},V={v_single:.17g},'
               f'WS={single_jump:.17g},(100%N2);')
auto = success(auto_source, '--t-min', '1200', '--t-max', '2500')
assert {'N2', 'N'} <= set(auto['points'][0]['candidates'])
assert auto['points'][0]['result']['tp_result']['max_kkt_residual'] < 1e-8
print('Shock WS automatic candidate selection passed')

# Exercise ionized automatic selection end-to-end. Here the PS result provides
# the target jump; this is a cross-check of the two modes, not an independent
# physical reference for ion chemistry.
ion_tp = success('<Ion>P=.1,T=3000,[N]=2;')['points'][0]['result']
ion_h = ion_tp['properties']['enthalpy_J']/1000
ion_v = ion_tp['properties']['ideal_gas_volume_m3']
ion_args = ('--t-min', '2500', '--t-max', '5000')
ion_prefix = f'<Ion<Shock>P=.1,I={ion_h:.17g},V={ion_v:.17g},'
ion_ps = success(ion_prefix+'PS=.3,[N]=2;', *ion_args)['points'][0]['result']
ion_jump = ion_ps['particle_velocity_jump_m_s']
ion_ws = success(ion_prefix+f'WS={ion_jump:.17g},[N]=2;', *ion_args)['points'][0]['result']
ion_state = ion_ws['tp_result']
assert ion_state['ionized']
near(ion_state['pressure_Pa'], 300000.)
positive = sum(x['amount_mol']*max(x['charge'], 0) for x in ion_state['species'])
negative = sum(x['amount_mol']*max(-x['charge'], 0) for x in ion_state['species'])
assert positive > 0 and negative > 0 and abs(positive-negative) < 1e-9*max(positive, negative)
near(ion_ws['particle_velocity_jump_m_s'], ion_jump)
print('Shock WS ionized automatic selection and relative charge balance passed')

for bad in ('<Noion>P=.1,T=1300,WS=100,(100%N2);',
            '<Noion<Shock>P=.1,I=1,V=.1,WS=0,(100%N2);',
            '<Noion<Shock>P=.1,I=1,V=.1,PS=.3,WS=100,(100%N2);'):
    invalid = run(bad, *args)
    assert invalid.returncode != 0 and not invalid.stdout, (bad, invalid.returncode, invalid.stdout, invalid.stderr)

# Near-zero transitions must be refused unless velocity is accurately resolved.
weak = run(auto_source.replace(f'WS={single_jump:.17g}', 'WS=1e-9'),
           '--candidates', 'N2', '--t-min', '1200', '--t-max', '2500')
assert weak.returncode != 0, (weak.returncode, weak.stdout, weak.stderr)
if weak.stdout:
    assert json.loads(weak.stdout)['status'] == 'failed'
print('Shock WS invalid and unresolved weak inputs fail explicitly')

# Original ASTRA EXAMPLE8 mixture at WS=1500 m/s, observed headlessly.
# This one-point comparison allows for different thermochemical databases;
# it is not evidence of full ASTRA equivalence or experimental accuracy.
astra = success('<Shock>P=.01,I=.1,V=.085,WS=1500,(80%N2),(20%O2);',
                '--t-min', '1200', '--t-max', '2500')['points'][0]['result']['tp_result']
assert abs(astra['pressure_Pa']/1e6-32.3048)<0.05
assert abs(astra['temperature_K']-1711.21)<5
print('Shock WS=1500: pressure and temperature agree with one original ASTRA run within stated tolerances')


def check_graphite_shock():
    # One kg with Ethermo's NASA atomic masses. Gas volume only in both jump laws.
    ar, carbon = .98/.039948, .02/.0120107
    p1, h1, v1, jump = 100000., 600000., 2.5, 500.
    gases = ['Ar', 'C', 'C2', 'C3', 'C4', 'C5']
    species, phases, _ = nasa.load_species(gases + ['C(gr)'])
    gas = ct.Solution(name='gas', thermo='ideal-gas', species=[species[n] for n in gases])
    # Cantera requires a positive molar volume. Use a negligible pressure
    # correction to the pinned graphite enthalpy instead of the default density.
    solid = ct.Species.from_dict({**species['C(gr)'].input_data, 'equation-of-state':
                                  {'model': 'constant-volume', 'molar-volume': 1e-20}})
    graphite = ct.Solution(name='graphite', thermo='fixed-stoichiometry', species=[solid])

    def equilibrium(t, p):
        gas.TPX = t, p, {'Ar': 1}
        graphite.TP = t, p
        mix = ct.Mixture([(gas, ar), (graphite, carbon)])
        mix.T, mix.P = t, p
        mix.equilibrate('TP', solver='vcs', rtol=1e-12, max_steps=10000)
        ng, ns = mix.phase_moles(0), mix.phase_moles(1)
        h = (ng*gas.enthalpy_mole + ns*graphite.enthalpy_mole)/1000
        s = (ng*gas.entropy_mole + ns*graphite.entropy_mole)/1000
        return h, s, ng*R*t/p, dict(zip(mix.species_names, mix.species_moles))

    def residual(x):
        t, p = x[0]*2200, x[1]*p1
        h, _, v, _ = equilibrium(t, p)
        return (h-h1-.5*(p-p1)*(v1+v))/h1, (p-p1)*(v1-v)/jump**2-1

    solution = root(residual, [1., 3.2], tol=1e-12)
    assert solution.success and max(map(abs, solution.fun)) < 1e-10, solution
    t, p = solution.x[0]*2200, solution.x[1]*p1
    h, s, v, amounts = equilibrium(t, p)
    assert 0 < v < v1 and p > p1 and amounts['C(gr)'] > 0

    proc = run('<Noion<Shock<PrFull>P=.1,I=600,V=2.5,WS=500,(98%Ar),(2%C);')
    assert proc.returncode == 3, (proc.returncode, proc.stderr, proc.stdout)
    doc = json.loads(proc.stdout)
    point = doc['points'][0]
    assert doc['status'] == 'partial' and point['status'] == 'partial' and 'error' not in point
    search = point['shock_segment_search']
    assert not search['complete'] and search['unchecked_boundaries_K']
    segment, = [seg for seg in search['segments'] if seg['status'] == 'found']
    assert segment['range_K'][0] < t < segment['range_K'][1]
    assert set(segment['candidates']) == set(species) and not segment['omitted_condensed']
    assert point['shock_velocity'] == segment['shock_velocity'] and point['result'] == segment['result']
    result = point['result']
    state = result['tp_result']
    near(state['temperature_K'], t)
    near(state['pressure_Pa'], p)
    near(state['properties']['ideal_gas_volume_m3'], v)
    near(state['properties']['enthalpy_J'], h)
    near(state['properties']['entropy_J_per_K'], s)
    near(result['internal_energy_J_kg'], h-p*v)
    near(result['particle_velocity_jump_m_s'], jump)
    near(result['shock_speed_relative_to_upstream_m_s'], v1*math.sqrt((p-p1)/(v1-v)))
    assert abs(result['hugoniot_residual_J_kg']) < 1e-8*result['energy_scale_J_kg']
    actual = {x['name']: x for x in state['species']}
    assert set(actual) == set(amounts) and len(actual) == len(state['species'])
    for name, value in amounts.items():
        assert actual[name]['phase'] == phases[name]
        assert value > 0 and abs(actual[name]['amount_mol']/value-1) < 1e-4, (name, value, actual[name])
    for element, target in (('Ar', ar), ('C', carbon)):
        total = sum(row['amount_mol']*species[n].composition.get(element, 0) for n, row in actual.items())
        near(total, target, 1e-9)
    print('Shock WS Ar/C: gas and graphite, balances and velocities match Cantera/SciPy')


check_graphite_shock()
