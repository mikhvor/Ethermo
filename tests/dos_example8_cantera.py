"""Independent local EXAMPLE8 check against Cantera/VCS and SciPy.

Usage: py -3.12 tests/dos_example8_cantera.py <ethermo.exe>
Shared NASA9 data and the 14 specified gases are not experimental validation,
proof of global completeness, or proof of equivalence to DOS ASTRA.
"""
import json, math, subprocess, sys, tempfile
from pathlib import Path
import cantera as ct
import numpy as np
from scipy.optimize import least_squares

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
exe = Path(sys.argv[1]).resolve()
import nasa_alkali_cantera as nasa

source = '<Shock>P=.01,I=.1,V=.085,WS=8000,(80%N2),(20%O2);'
with tempfile.TemporaryDirectory() as td:
    path = Path(td)/'example8.txt'
    path.write_text(source, encoding='utf-8')
    proc = subprocess.run([str(exe), '--dos-file', str(path)], capture_output=True,
                          encoding='utf-8', timeout=60)
assert proc.returncode == 3, (proc.returncode, proc.stderr, proc.stdout)
doc = json.loads(proc.stdout)
assert doc['status'] == 'partial' and doc['points'][0]['status'] == 'partial' and 'error' not in doc['points'][0]
search = doc['points'][0]['shock_segment_search']
assert not search['complete'] and search['interrupted']
# The intermediate pressure scans now finish. The pinned electron
# first becomes available at 298.15 K, so the last (coldest) scan fails.
assert search['stop_reason'] == 'Ionized model requires candidate e-'
failed = [s for s in search['segments'] if s['status'] == 'failed']
assert len(failed) == 1 and failed[0]['range_K'] == [200,298.15]
assert failed[0]['error'] == search['stop_reason'] and 'e-' not in failed[0]['candidates']
assert [s['range_K'] for s in search['segments'] if s['status'] == 'sampled_unbracketed'] == [
    [298.15,300], [300,1000], [1000,6000]]
assert len(search['segments']) == 5
segments = [s for s in search['segments'] if s.get('result')]
assert len(segments) == 1, segments
segment = segments[0]
assert doc['points'][0]['result'] == segment['result']
assert doc['points'][0]['shock_velocity'] == segment['shock_velocity']
names = ['N','N+','N-','N2','N2+','N2-','NO','NO+','O','O+','O-','O2','O2+','e-']
unavailable = {'N2O','N2O+','N2O3','N2O4','N2O5','NO2','NO2-','NO3','NO3-','O2-','O3'}
assert set(segment['candidates']) == set(names) and len(segment['candidates']) == len(names)
assert set(segment['unavailable']) == unavailable and not segment['omitted_condensed']
assert segment['range_K'] == [6000,20000]
species, phases, _ = nasa.load_species(names)
assert all(phases[n] == 'gas' for n in names)
gas = ct.Solution(name='gas',thermo='ideal-gas',species=[species[n] for n in names])
# Original percentages and pinned atomic weights; independently normalize 1 kg.
atoms = {'N':2*.8/.0280134, 'O':2*.2/.0319988}
for element,value in atoms.items():
    assert abs(doc['input']['element_moles'][element]/value-1) < 1e-12
p1,h1,v1,jump = 10000.,100.,.085,8000.
R=ct.gas_constant/1000

def equilibrium(t,p):
    gas.TPX=t,p,{'N2':atoms['N']/2,'O2':atoms['O']/2}
    gas.equilibrate('TP',solver='vcs',rtol=1e-12,max_steps=100000)
    n_total=atoms['N']/sum(gas.X[i]*species[name].composition.get('N',0) for i,name in enumerate(names))
    amount={name:float(gas.X[i]*n_total) for i,name in enumerate(names)}
    h=float(gas.enthalpy_mole/1000*n_total)
    s=float(gas.entropy_mole/1000*n_total)
    v=float(n_total*R*t/p)
    return h,s,v,amount

def conservation(z):
    t,p=z[0]*10000,z[1]*1e9
    h,s,v,amount=equilibrium(t,p)
    u=h-p*v; u1=h1-p1*v1
    return [(u-u1-.5*(p1+p)*(v1-v))/1e7,((p-p1)*(v1-v)-jump**2)/1e8]

# Fixed wide bounds and starting point, independent of Ethermo output.
root=least_squares(conservation,[1.2,1.0],bounds=([.7,.2],[1.9,2.0]),
                   xtol=1e-12,ftol=1e-12,gtol=1e-12,max_nfev=200)
assert root.success and max(abs(x) for x in conservation(root.x)) < 1e-9, root.message
t,p=root.x[0]*10000,root.x[1]*1e9
h,s,v,reference=equilibrium(t,p)
state=segment['result']['tp_result']; result=segment['result']

def near(actual,expected,rtol=3e-6,atol=1e-8):
    assert math.isfinite(actual) and abs(actual-expected)<=atol+rtol*max(abs(actual),abs(expected)), (actual,expected)
near(state['temperature_K'],t);near(state['pressure_Pa'],p)
near(state['properties']['enthalpy_J'],h);near(state['properties']['entropy_J_per_K'],s)
near(state['properties']['ideal_gas_volume_m3'],v)
near(result['internal_energy_J_kg'],h-p*v)
near(result['particle_velocity_jump_m_s'],jump)
near(result['shock_speed_relative_to_upstream_m_s'],math.sqrt((p-p1)/(v1-v))*v1)
actual={item['name']:item['amount_mol'] for item in state['species']}
assert set(actual)==set(names)
for name in names:near(actual[name],reference[name],rtol=4e-5,atol=1e-8)
for amount in (actual,reference):
    for element,target in atoms.items():
        near(sum(amount[n]*species[n].composition.get(element,0) for n in names),target,1e-9)
    charge=sum(amount[n]*species[n].charge for n in names)
    assert abs(charge)<1e-9
assert state['max_kkt_residual']<1e-8
assert abs((state['pressure_Pa']-p1)*(v1-state['properties']['ideal_gas_volume_m3'])-jump**2)<1e-6*jump**2
assert abs(result['internal_energy_J_kg']-(h1-p1*v1)-.5*(p1+state['pressure_Pa'])*(v1-state['properties']['ideal_gas_volume_m3']))<1e-6*abs(result['internal_energy_J_kg'])
print('EXAMPLE8 partial local state agrees with independent Cantera/VCS + SciPy')
