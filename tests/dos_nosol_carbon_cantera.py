"""Independent SGTE 21He constant-Cp C(L) check via Cantera/VCS.

Usage: py -3.12 tests/dos_nosol_carbon_cantera.py <ethermo.exe>
This validates the stated approximation with shared NASA gas data; it does not
establish physical accuracy, reproduce CALPHAD away from 5000 K, or validate ASTRA.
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
R = ct.gas_constant / 1000  # J/(mol K)
# SGTE 21He Al-C TDB at 1 bar; NIST two-state equation, reproduced
# independently via numerical derivatives rather than Ethermo's analytical ones.
def source_g(t):
    rs = 8.31451
    gd = 59147.0 - 49.61*t + 2.9806*t*math.log(t)
    gein = 1.5*rs*1400 + 3*rs*t*math.log(-math.expm1(-1400/t))
    return gein + 63887 - 8.2*t - .0004185*t*t - rs*t*math.log1p(math.exp(-gd/(rs*t)))

anchor, step = 5000., .5
g0 = source_g(anchor)
g1 = (source_g(anchor-2*step)-8*source_g(anchor-step)+8*source_g(anchor+step)-source_g(anchor+2*step))/(12*step)
g2 = (-source_g(anchor-2*step)+16*source_g(anchor-step)-30*g0+16*source_g(anchor+step)-source_g(anchor+2*step))/(12*step*step)
h0, s0, cp = g0-anchor*g1, -g1, -anchor*g2
assert abs(g0+216345.145819)<.01 and abs(h0-235991.975314)<.05
assert abs(s0-90.467424)<1e-4 and abs(cp-27.946395)<.01
coef = [0., 0., cp/R, 0., 0., 0., 0., h0/R-cp/R*anchor, s0/R-cp/R*math.log(anchor)]
liquid = ct.Species('C(L)', {'C':1})
liquid.thermo = ct.Nasa9PolyMultiTempRegion(200., 6000., 1e5, [1, 200., 6000., *coef])
for t in (200., 2000., 5000., 6000.):
    assert abs(liquid.thermo.cp(t)/1000-cp)<1e-8
    assert abs(liquid.thermo.h(t)/1000-(h0+cp*(t-anchor)))<1e-5
    assert abs(liquid.thermo.s(t)/1000-(s0+cp*math.log(t/anchor)))<1e-8


def run(text, *args):
    with tempfile.TemporaryDirectory(prefix='ethermo-carbon-') as td:
        path = Path(td)/'case.txt'
        path.write_text(text, encoding='utf-8')
        return subprocess.run([str(exe), '--dos-file', str(path), *args], capture_output=True, encoding='utf-8')


def near(actual, expected, tolerance=5e-5, floor=1.):
    assert math.isfinite(actual) and math.isfinite(expected)
    assert abs(actual-expected) <= tolerance*max(abs(expected), floor), (actual, expected)


def check_provenance(doc):
    model = doc['no_sol']['carbon_model']
    assert model['source_sha256'] == 'd59c8ca38ae9ee7e75726152d92e71935fc0c5d6aad8a1f4600a2374b490ae0e'
    assert model['license'] == 'CC BY 4.0'
    assert model['anchor_K'] == 5000 and model['minimum_K'] == 200 and model['maximum_K'] == 6000
    assert 'CALPHAD' in model['method'] and 'ASTRA' in model['method']
    near(model['anchor_h_J_mol'], h0, 1e-6)
    near(model['anchor_s_J_mol_K'], s0, 1e-6)
    near(model['anchor_cp_J_mol_K'], cp, 5e-4)
    assert any('C(L)' in w and 'CALPHAD' in w for w in doc['warnings'])


def equilibrium(doc, state):
    point = doc['points'][0]
    names = point['candidates']
    gases = [n for n in names if n != 'C(L)']
    assert 'C(L)' in names and 'C(gr)' not in names
    species, phases, _ = nasa.load_species(gases)
    assert all(phases[n] == 'gas' for n in gases)
    species['C(L)'] = liquid
    atoms = doc['input']['element_moles']
    t, p = state['temperature_K'], state['pressure_Pa']
    gas = ct.Solution(name='gas', thermo='ideal-gas', species=[species[n] for n in gases])
    gas.TPX = t, p, {'C':atoms['C'], 'O':atoms['O']}
    data = dict(liquid.input_data)
    data['equation-of-state'] = {'model':'constant-volume', 'molar-volume':'1e-20 m^3/kmol'}
    phase = ct.Solution(name='carbon_liquid', thermo='fixed-stoichiometry', species=[ct.Species.from_dict(data)])
    phase.TP = t,p
    mix = ct.Mixture([(gas, sum(atoms.values())), (phase, 0.)])
    mix.T, mix.P = t,p
    mix.equilibrate('TP', solver='vcs', rtol=1e-12, max_steps=50000)
    expected = dict(zip(mix.species_names, map(float,mix.species_moles)))
    actual = {item['name']: item['amount_mol'] for item in state['species']}
    assert set(actual) == set(names)
    for element in ('C','O'):
        near(sum(actual[n]*species[n].composition.get(element,0) for n in names),atoms[element],1e-8)
    for name in names:
        near(actual[name],expected[name],3e-4,floor=1e-6)
    h = sum(expected[n]*species[n].thermo.h(t)/1000 for n in names)
    s = sum(expected[n]*species[n].thermo.s(t)/1000 for n in names)
    cp_mix = sum(expected[n]*species[n].thermo.cp(t)/1000 for n in names)
    ngas = sum(expected[n] for n in gases)
    s -= R*sum(expected[n]*math.log(expected[n]/ngas*p/1e5) for n in gases if expected[n]>0)
    props = state['properties']
    near(props['enthalpy_J'],h)
    near(props['entropy_J_per_K'],s)
    near(props['frozen_heat_capacity_J_per_K'],cp_mix)
    near(props['gibbs_energy_J'],h-t*s)
    if expected['C(L)'] > 1e-6:
        # Independent equality of chemical potentials for active liquid and C gas.
        mu_liquid = (liquid.thermo.h(t)-t*liquid.thermo.s(t))/1000
        mu_c = (species['C'].thermo.h(t)-t*species['C'].thermo.s(t))/1000 + R*t*math.log(expected['C']/ngas*p/1e5)
        near(mu_c,mu_liquid,1e-6)
    return expected

before = subprocess.run([str(exe),'--catalog'],capture_output=True,check=True).stdout
assert b'C(L)' not in before
active = None
for temp in (2000.,3000.):
    proc=run(f'<Noion<NoSol>P=.1,T={temp:.17g},(20%O2),(80%C);')
    assert proc.returncode==0,(proc.returncode,proc.stdout,proc.stderr)
    doc=json.loads(proc.stdout)
    assert doc['status']=='complete'
    check_provenance(doc)
    state=doc['points'][0]['result']
    expected=equilibrium(doc,state)
    if expected['C(L)']>1e-6:
        active=(temp,state['properties']['enthalpy_J'])
assert active is not None, 'selected inputs do not exercise an active liquid'
temp, enthalpy=active
hp=run(f'<Noion<NoSol>P=.1,I={enthalpy/1000:.17g},(20%O2),(80%C);', '--t-min',str(temp-1), '--t-max',str(temp+1))
assert hp.returncode==0,(hp.returncode,hp.stdout,hp.stderr)
doc=json.loads(hp.stdout)
assert doc['status']=='complete'
check_provenance(doc)
state=doc['points'][0]['result']['tp_result']
near(state['temperature_K'],temp,1e-6)
assert equilibrium(doc,state)['C(L)']>1e-6
for temperature in (199,6001):
    invalid=run(f'<Noion<NoSol>P=.1,T={temperature},(20%O2),(80%C);')
    assert invalid.returncode != 0 and '200' in (invalid.stdout+invalid.stderr) and '6000' in (invalid.stdout+invalid.stderr)
after=subprocess.run([str(exe),'--catalog'],capture_output=True,check=True).stdout
assert before==after, 'NoSol modified the original catalog'
print('NoSol C(L): SGTE anchor, NASA9 continuation, TP/HP and Cantera/VCS equilibrium verified')
