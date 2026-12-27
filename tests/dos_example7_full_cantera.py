"""Independent EXAMPLE7 check with Cantera/VCS and SciPy.

Usage: py -3.12 tests/dos_example7_full_cantera.py <ethermo.exe> [--noion]
For reference development only: --reference-fixture <existing JSON>.
Same NASA/SGTE data are used; this does not validate nature or DOS ASTRA.
The product candidate list is taken from Ethermo, so its completeness is not tested.
NoSol extrapolation metadata is also taken from Ethermo: it does not establish
that the program selected every applicable continuation or phase.
"""
import json, math, re, subprocess, sys, tempfile
from pathlib import Path
import cantera as ct
from scipy.optimize import brentq, minimize_scalar

root = Path(__file__).resolve().parents[1]
source = '<NoSol>P=4.5,I=-798.27,PA=KP,.03,(100%H23.874N14.925O24.48Cl1.277Al7.412C10.821);'
neutral = len(sys.argv) == 3 and sys.argv[2] == '--noion'
if neutral:
    source = source.replace('<NoSol>', '<NoSol<Noion>')
fixture_mode = len(sys.argv) == 3 and sys.argv[1] == '--reference-fixture'
if fixture_mode:
    doc = json.loads(Path(sys.argv[2]).read_text(encoding='utf-8'))
elif len(sys.argv) == 2 or neutral:
    exe = Path(sys.argv[1]).resolve()
    with tempfile.TemporaryDirectory() as td:
        path = Path(td)/'case.txt'
        path.write_text(source, encoding='utf-8')
        process = subprocess.run([str(exe), '--dos-file', str(path)], capture_output=True,
                                 encoding='utf-8', timeout=200)
    assert process.returncode == (3 if neutral else 0), (process.returncode, process.stderr, process.stdout[:512])
    doc = json.loads(process.stdout)
    assert doc['status'] == ('partial' if neutral else 'complete'), doc['status']
    assert doc['input']['ionized'] != neutral
else:
    raise SystemExit(__doc__)
point=doc['points'][0]
# Independently derive the elemental basis from the literal input formula and
# NASA atomic masses (g/mol), rather than trusting the program's DOS parser.
formula={'C':10.821,'H':23.874,'O':24.48,'N':14.925,'Al':7.412,'Cl':1.277}
atomic_mass={'C':12.0107,'H':1.00794,'O':15.9994,'N':14.0067,'Al':26.981538,'Cl':35.453}
formula_mass=sum(formula[e]*atomic_mass[e] for e in formula)
atoms={element:1000*value/formula_mass for element,value in formula.items()}
reported_atoms=doc['input']['element_moles']
assert set(reported_atoms)==set(atoms), (reported_atoms,atoms)
for element,expected in atoms.items():
    actual=reported_atoms[element]
    assert math.isfinite(actual) and abs(actual-expected)<=5e-13*expected, (element,actual,expected)
names=point['candidates']
assert doc['no_sol']['carbon_model']['source_sha256']=='d59c8ca38ae9ee7e75726152d92e71935fc0c5d6aad8a1f4600a2374b490ae0e'
# NASA source aliases used by this input; the records themselves remain intact.
alias={'AL(OH)2':'AlO2H2','AL(OH)3':'AlO3H3','AL(OH)2CL':'AlO2H2Cl'}
lines=(root/'data/thermo-subset.inp').read_text(encoding='utf-8').splitlines()
lookup={n.upper():n for n in names if n!='C(L)'}; species={}; phases={}; i=0
while i<len(lines):
    raw=lines[i][:18].strip(); metadata=lines[i+1]; count=int(metadata[:2]); normalized=alias.get(raw,raw)
    # NASA uses both CO (carbon monoxide) and Co (cobalt). Keep
    # cobalt out of this carbon/oxygen reference calculation.
    name=None if raw in ("Co","Co+","Co-") else lookup.get(normalized.upper())
    if name:
        assert name not in species, (name,raw)
        comp={}
        for offset in range(10,50,8):
            symbol=metadata[offset:offset+2].strip(); val=float(metadata[offset+2:offset+8])
            if symbol and val: comp[symbol.capitalize()]=val
        coeff=[count]
        for k in range(count):
            row=lines[i+2+3*k]; vals=re.findall(r'[+-]?\d\.\d+D[+-]\d+',lines[i+3+3*k]+lines[i+4+3*k])
            coeff.extend([float(row[:11]),float(row[11:22])]+[float(v.replace('D','E')) for v in vals[:7]+vals[-2:]])
        sp=ct.Species(name,comp,charge=-comp.get('E',0)); sp.thermo=ct.Nasa9PolyMultiTempRegion(coeff[1],coeff[-10],1e5,coeff)
        species[name]=sp; phases[name]='gas' if metadata[51:52]=='0' else 'condensed'
    i+=2+3*count
assert set(species)==set(names)-{'C(L)'}, set(names)-set(species)-{'C(L)'}
# Source SGTE two-state G, numerical derivatives independent of application.
def sgte(t):
    r=8.31451; gd=59147-49.61*t+2.9806*t*math.log(t)
    return 1.5*r*1400+3*r*t*math.log(-math.expm1(-1400/t))+63887-8.2*t-.0004185*t*t-r*t*math.log1p(math.exp(-gd/(r*t)))
t0=5000.; step=.5; g=sgte(t0); gp=(sgte(t0-2*step)-8*sgte(t0-step)+8*sgte(t0+step)-sgte(t0+2*step))/(12*step); gpp=(-sgte(t0-2*step)+16*sgte(t0-step)-30*g+16*sgte(t0+step)-sgte(t0+2*step))/(12*step**2)
h=g-t0*gp; s=-gp; cp=-t0*gpp; R=ct.gas_constant/1000
coef=[0,0,cp/R,0,0,0,0,h/R-cp/R*t0,s/R-cp/R*math.log(t0)]
c=ct.Species('C(L)',{'C':1}); c.thermo=ct.Nasa9PolyMultiTempRegion(200,6000,1e5,[1,200,6000,*coef]); species['C(L)']=c; phases['C(L)']='condensed'
# Independently continue source liquids with Cp fixed at their source edge.
# C(L) was already constructed from the separately documented SGTE anchor.
for extension in doc['no_sol']['extrapolations']:
    name=extension['liquid']
    if name=='C(L)' or name not in species:
        continue
    original=species[name]
    edge=extension['original_minimum_K']; low=extension['extrapolated_minimum_K']
    cp0=original.thermo.cp(edge)/1000; h0=original.thermo.h(edge)/1000; s0=original.thermo.s(edge)/1000
    cext=[0,0,cp0/R,0,0,0,0,h0/R-cp0/R*edge,s0/R-cp0/R*math.log(edge)]
    base=list(map(float,original.thermo.coeffs)); count=int(base[0])
    assert base[1]==edge and len(base)==1+11*count and low<edge
    data=dict(original.input_data)
    modified=ct.Species.from_dict(data)
    modified.thermo=ct.Nasa9PolyMultiTempRegion(low,base[-10],original.thermo.reference_pressure,
        [count+1,low,edge,*cext,*base[1:]])
    species[name]=modified

gases=[n for n in names if phases[n]=='gas']; liquids=[n for n in names if phases[n]=='condensed']

def equilibrium(t,p):
    gas=ct.Solution(name='gas',thermo='ideal-gas',species=[species[n] for n in gases]); gas.TPX=t,p,{n:atoms[n] for n in atoms}
    components=[(gas,sum(atoms.values()))]
    for name in liquids:
        data=dict(species[name].input_data); data['equation-of-state']={'model':'constant-volume','molar-volume':'1e-20 m^3/kmol'}
        phase=ct.Solution(name=name,thermo='fixed-stoichiometry',species=[ct.Species.from_dict(data)]); phase.TP=t,p; components.append((phase,0))
    mix=ct.Mixture(components); mix.T=t; mix.P=p; mix.equilibrate('TP',solver='vcs',rtol=1e-11,max_steps=100000)
    a=dict(zip(mix.species_names,map(float,mix.species_moles))); ng=sum(a[n] for n in gases)
    H=sum(a[n]*species[n].thermo.h(t)/1000 for n in names); S=sum(a[n]*species[n].thermo.s(t)/1000 for n in names)-R*sum(a[n]*math.log(a[n]/ng*p/1e5) for n in gases if a[n]>0)
    return H,S,a,ng*R*t/p

def near(actual, expected, rtol=2e-5, atol=1e-8):
    assert math.isfinite(actual) and math.isfinite(expected)
    assert abs(actual-expected) <= atol+rtol*max(abs(actual),abs(expected)), (actual, expected)

# Fixed brackets are selected independently of the program's returned states.
# No Ethermo-computed temperature or pressure seeds any root or optimization.
p0=4.5e6
target_h=-798270.0
chamber_t=brentq(lambda t:equilibrium(t,p0)[0]-target_h,3650,3850,xtol=1e-7)
h0,s0,a0,v0=equilibrium(chamber_t,p0)
near(h0,target_h,1e-8)
print('Independent chamber:',chamber_t,h0,s0,flush=True)

def state_at(p, bounds=(3200,3750)):
    t=brentq(lambda temp:equilibrium(temp,p)[1]-s0,*bounds,xtol=1e-7)
    h,s,amounts,v=equilibrium(t,p)
    delta=h0-h
    assert delta>0 and v>0
    velocity=math.sqrt(2*delta) # basis: one kilogram
    return t,h,s,amounts,v,velocity,velocity/v

# Independent log-pressure search with endpoints bracketing the observed local
# maximum. No claim is made about unsampled pressures or other possible maxima.
low_p,high_p=2.0e6,3.3e6
optimal=minimize_scalar(lambda x:-state_at(math.exp(x))[6],
                        bounds=(math.log(low_p),math.log(high_p)),method='bounded',
                        options={'xatol':2e-7,'maxiter':40})
assert optimal.success, optimal
kp=math.exp(optimal.x)
throat=state_at(kp)
assert low_p < kp < high_p
assert throat[6]>state_at(low_p)[6] and throat[6]>state_at(high_p)[6]
dp=kp*1e-4
vminus=state_at(kp-dp)[4]; vplus=state_at(kp+dp)[4]
assert vminus>vplus
sound=math.sqrt(-throat[4]**2*(2*dp)/(vplus-vminus))
near(sound,throat[5],rtol=3e-4)
exit_p=30000.0
outlet=state_at(exit_p,(2000,2400))
print('Independent throat:',kp,throat[0],throat[6],sound,flush=True)
print('Independent outlet:',exit_p,outlet[0],outlet[6],flush=True)

if fixture_mode:
    print('Reference-only mode: no comparison to a program result')
    raise SystemExit(0)

assert doc['input']['nozzle_conditions']==['KP',.03]
sections=point['nozzle']['sections']
assert len(sections)==2 and sections[0]['critical'] and not sections[1].get('critical',False)
chamber=point['result']['tp_result']
def check_state(actual, expected_t, p, reference, pressure_rtol=1e-12):
    h,s,amounts,volume=reference
    near(actual['temperature_K'],expected_t,2e-5)
    near(actual['pressure_Pa'],p,pressure_rtol)
    near(actual['properties']['enthalpy_J'],h,3e-5)
    near(actual['properties']['entropy_J_per_K'],s,3e-5)
    near(actual['properties']['ideal_gas_volume_m3'],volume,3e-5)
    actual_amounts={a['name']:a['amount_mol'] for a in actual['species']}
    assert set(actual_amounts)==set(names)
    for element,initial in atoms.items():
        near(sum(actual_amounts[n]*species[n].composition.get(element,0) for n in names),initial,2e-8)
        near(sum(amounts[n]*species[n].composition.get(element,0) for n in names),initial,2e-8)
    for actual_or_reference in (actual_amounts,amounts):
        near(sum(actual_or_reference[n]*species[n].charge for n in names),0,atol=1e-8)
        assert actual_or_reference['Al2O3(L)']>0
        if neutral:
            assert 'e-' not in actual_or_reference
        else:
            assert actual_or_reference['e-']>0
    assert actual['max_kkt_residual']<=1e-8
    for name in names:
        near(actual_amounts[name],amounts[name],5e-4,2e-7)

check_state(chamber,chamber_t,p0,(h0,s0,a0,v0))
for section,p,reference,pressure_rtol in ((sections[0],kp,throat,2e-3),(sections[1],exit_p,outlet,1e-12)):
    t,h,s,amounts,volume,velocity,flux=reference
    check_state(section['exit_state'],t,p,(h,s,amounts,volume),pressure_rtol)
    near(section['velocity_m_s'],velocity,2e-3)
    near(section['mass_flux_kg_m2_s'],flux,2e-3)
near(sections[0]['sound_speed_m_s'],sound,2e-3)
print('Full EXAMPLE7 agrees with independent Cantera/VCS + SciPy states and local throat')
