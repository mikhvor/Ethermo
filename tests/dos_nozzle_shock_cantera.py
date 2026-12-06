"""Independent ideal-gas DOS PA and Shock/PS checks using Cantera/SciPy.

Usage: py -3.12 tests/dos_nozzle_shock_cantera.py <ethermo.exe>
Same NASA9 records; this is neither experimental validation nor proof of ASTRA equivalence.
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
species, phases, _ = nasa.load_species(['N2'])
assert phases['N2'] == 'gas'
gas = ct.Solution(name='N2', thermo='ideal-gas', species=[species['N2']])
n_mol = 1 / .0280134
R = ct.gas_constant / 1000


def state(t, p):
    gas.TPX = t, p, {'N2': 1}
    return {'h': gas.enthalpy_mole/1000*n_mol,
            's': gas.entropy_mole/1000*n_mol,
            'v': n_mol*R*t/p}


def run(text, *args):
    with tempfile.TemporaryDirectory() as td:
        f = Path(td)/'job.txt'
        f.write_text(text, encoding='utf-8')
        return subprocess.run([str(exe), '--dos-file', str(f), *args],
                              capture_output=True, encoding='utf-8')


def success(text, *args):
    proc = run(text, *args)
    assert proc.returncode == 0, (text, proc.returncode, proc.stdout, proc.stderr)
    doc = json.loads(proc.stdout)
    assert doc['status'] == 'complete' and doc['points'][0]['status'] == 'ok', doc
    return doc


def near(actual, expected, rel=2e-6):
    assert math.isfinite(actual) and abs(actual-expected) < rel*max(1, abs(expected)), (actual, expected)


# Isentropic ideal-gas expansion; Cantera solves S,P independently.
p0, pa, t0 = 200000., 100000., 2000.
initial = state(t0, p0)
s_mass = gas.entropy_mass
gas.SP = s_mass, pa
te = gas.T
end = state(te, pa)
w = math.sqrt(2*(initial['h']-end['h']))
area = end['v']/w
vacuum = w+pa*area
source = '<Noion>P=.2,T=2000,PA=.1,(100%N2);'
args = ('--candidates', 'N2', '--t-min', '1000', '--t-max', '2200')
doc = success(source, *args)
point = doc['points'][0]
chamber = point['result']
section = point['nozzle']['sections'][0]
exit_state = section['exit_state']
for got, want in ((chamber['temperature_K'],t0),(chamber['pressure_Pa'],p0),
                  (chamber['properties']['enthalpy_J'],initial['h']),
                  (chamber['properties']['entropy_J_per_K'],initial['s']),
                  (exit_state['temperature_K'],te),(exit_state['pressure_Pa'],pa),
                  (exit_state['properties']['enthalpy_J'],end['h']),
                  (exit_state['properties']['entropy_J_per_K'],initial['s']),
                  (section['velocity_m_s'],w),(section['specific_area_m2_s_kg'],area),
                  (section['mass_flux_kg_m2_s'],1/area),
                  (section['vacuum_velocity_m_s'],vacuum),(section['vacuum_isp_s'],vacuum/9.80665)):
    near(got,want)
assert abs(section['entropy_residual_J_per_K']) < 1e-5*max(1,abs(initial['s']))
assert all(x['phase']=='gas' for x in exit_state['species'])
assert any('горло' in x for x in doc['warnings'])
report = run(source, *args, '--dos-output')
assert report.returncode == 0 and 'СОПЛО' in report.stdout and 'СОСТАВ ВЫХОДА' in report.stdout
print('Nozzle PA: Cantera S/P, H, entropy, EOS, velocity and vacuum impulse agree')

# EOS-consistent upstream N2, then Hugoniot energy root at chosen PS.
p1, p2, t1 = 100000., 300000., 800.
up = state(t1,p1)
u1 = up['h']-p1*up['v']
def hugoniot(t):
    down = state(t,p2)
    return down['h']-p2*down['v']-u1-.5*(p1+p2)*(up['v']-down['v'])
t2 = brentq(hugoniot,800,2000,xtol=1e-10)
down = state(t2,p2)
dv = up['v']-down['v']
flux = math.sqrt((p2-p1)/dv)
source = f'<Noion<Shock>P=.1,I={up["h"]/1000:.17g},V={up["v"]:.17g},PS=.3,(100%N2);'
args = ('--candidates','N2','--t-min','800','--t-max','2000')
doc = success(source, *args)
result = doc['points'][0]['result']
end_state = result['tp_result']
for got,want in ((end_state['temperature_K'],t2),(end_state['pressure_Pa'],p2),
                 (end_state['properties']['enthalpy_J'],down['h']),
                 (end_state['properties']['entropy_J_per_K'],down['s']),
                 (end_state['properties']['ideal_gas_volume_m3'],down['v']),
                 (result['internal_energy_J_kg'],down['h']-p2*down['v']),
                 (result['particle_velocity_jump_m_s'],flux*dv),
                 (result['shock_speed_relative_to_upstream_m_s'],flux*up['v'])):
    near(got,want)
assert abs(result['hugoniot_residual_J_kg']) < 1e-6*max(1,abs(u1))
assert all(x['phase']=='gas' for x in end_state['species'])
assert any('ASTRA' in w for w in doc['warnings'])
report = run(source, *args, '--dos-output')
assert report.returncode == 0 and 'УДАРНАЯ ВОЛНА' in report.stdout and 'относительно исходного газа' in report.stdout
print('Shock PS: Cantera/SciPy Hugoniot, H/S, compression and both velocities agree')

# Technical pressure and enthalpy inputs represent the same shock.
tech = f'<Noion<Shock<InTE>P={p1/98066.5:.17g},I={up["h"]/4184:.17g},V={up["v"]:.17g},PS={p2/98066.5:.17g},(100%N2);'
tech_doc = success(tech,*args)
near(tech_doc['points'][0]['result']['tp_result']['temperature_K'],t2)

# Automatic gas selection is not silently replaced by the one-species list.
auto = success('<Noion>P=.2,T=2000,PA=.1,(100%N2);','--t-min','1000','--t-max','2200')
assert 'N2' in auto['points'][0]['candidates'] and 'N' in auto['points'][0]['candidates']
assert len(auto['points'][0]['nozzle']['sections']) == 1
assert auto['points'][0]['nozzle']['sections'][0]['exit_state']['max_kkt_residual'] < 1e-8
tech_nozzle = f'<Noion<InTE>P={p0/98066.5:.17g},T=2000,PA={pa/98066.5:.17g},(100%N2);'
tech_nozzle_doc = success(tech_nozzle,'--candidates','N2','--t-min','1000','--t-max','2200')
near(tech_nozzle_doc['points'][0]['nozzle']['sections'][0]['velocity_m_s'],w)
print('Technical input and automatic species selection passed')

for bad in ('<Noion<Shock>P=.1,I=1,V=.1,PS=.2,WS=8000,(100%N2);',
            '<Noion>P=.2,T=2000,PA=KP,.1,FOTH=2,(100%N2);',
            '<Noion<NoSol>P=.2,T=2000,PA=.1,(100%N2);'):
    proc=run(bad,*args)
    assert proc.returncode != 0 and not proc.stdout, (bad,proc.returncode,proc.stdout,proc.stderr)

# A nonzero weak transition may be refused if not resolved; never report
# a materially inaccurate velocity as a successful state.
weak_pa=p0*(1-1e-10)
weak=run(f'<Noion>P=.2,T=2000,PA={weak_pa/1e6:.17g},(100%N2);','--candidates','N2','--t-min','1000','--t-max','2200')
if weak.returncode == 0:
    weak_result=json.loads(weak.stdout)['points'][0]['nozzle']['sections'][0]
    gas.TPX=t0,p0,{'N2':1}; entropy=gas.entropy_mass; gas.SP=entropy,weak_pa
    weak_ref=state(gas.T,weak_pa)
    velocity=math.sqrt(max(0.,2*(initial['h']-weak_ref['h'])))
    assert velocity>0 and abs(weak_result['velocity_m_s']/velocity-1)<1e-3
else:
    assert weak.returncode in (2,3)
print('Unsupported directives and weak expansion handled without false success')

weak_p2=p1*(1+1e-10)
weak_shock=run(f'<Noion<Shock>P=.1,I={up["h"]/1000:.17g},V={up["v"]:.17g},PS={weak_p2/1e6:.17g},(100%N2);',
               '--candidates','N2','--t-min','800','--t-max','2000')
if weak_shock.returncode == 0:
    weak_result=json.loads(weak_shock.stdout)['points'][0]['result']
    weak_t=brentq(lambda t: state(t,weak_p2)['h']-weak_p2*state(t,weak_p2)['v']-u1-.5*(p1+weak_p2)*(up['v']-state(t,weak_p2)['v']),800,801,xtol=1e-12)
    weak_v=state(weak_t,weak_p2)['v']
    ref_jump=math.sqrt((weak_p2-p1)*(up['v']-weak_v))
    assert ref_jump>0 and abs(weak_result['particle_velocity_jump_m_s']/ref_jump-1)<1e-3
else:
    assert weak_shock.returncode in (2,3)
print('Weak shock handled without false success')
