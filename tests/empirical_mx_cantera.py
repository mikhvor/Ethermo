"""Independent SciPy/Cantera check of empirical V,T and P,T equations.

Usage: py -3.12 tests/empirical_mx_cantera.py <empirical-test.exe> <ethermo.exe>
Both implementations share NASA9 data. This does not establish ASTRA's rule,
thermodynamic properties, stability, or completeness of the sampled roots.
"""
import json, math, subprocess, sys
from pathlib import Path
import cantera as ct
import numpy as np
from scipy.optimize import root

if len(sys.argv)!=3:
    raise SystemExit(__doc__)
fixture=Path(sys.argv[1]).resolve(); app=Path(sys.argv[2]).resolve()
sys.argv=[str(Path(__file__).parent/'nasa_alkali_cantera.py'),str(app)]
import nasa_alkali_cantera as nasa
names=['K','Na','K2','Na2','KNa','K(L)','Na(L)']
species,_,_=nasa.load_species(names)
R=ct.gas_constant/1000; T=1300.
molar_mass=68.1*.0390983+31.9*.02298977
totals=np.array([68.1/molar_mass,31.9/molar_mass])
coeff=((.262,.000878,0,0),(1.414,.001125,0,0))
g=np.array([(species[n].thermo.h(T)-T*species[n].thermo.s(T))/(ct.gas_constant*T) for n in names])
def activity(c,x):
    a,b,c1,d=c
    return 1000*(a+b*T+c1*x+d*x*T)*(1-x)**2/(R*T)
def check_hs(doc):
    actual=doc['amounts']; p=doc['pressure_Pa']; gas_names=[n for n in actual if n not in ('K(L)','Na(L)')]
    if 'Ar' in gas_names and 'Ar' not in species:
        extra,_,_=nasa.load_species(['Ar']); species.update(extra)
    gas=sum(actual[n] for n in gas_names); liquid=actual['K(L)']+actual['Na(L)']
    x=actual['K(L)']/liquid
    h=sum(actual[n]*species[n].thermo.h(T)/1000 for n in actual)
    h+=R*T*(actual['K(L)']*activity(coeff[0],x)+actual['Na(L)']*activity(coeff[1],1-x))
    s=sum(actual[n]*species[n].thermo.s(T)/1000 for n in actual)
    s-=R*sum(actual[n]*math.log(actual[n]/gas*p/100000) for n in gas_names if actual[n]>0)
    s-=R*sum(actual[n]*math.log(actual[n]/liquid) for n in ('K(L)','Na(L)') if actual[n]>0)
    assert abs(doc['estimated_hs']['enthalpy_J']-h)<1e-8*max(1,abs(h))
    assert abs(doc['estimated_hs']['entropy_J_per_K']-s)<1e-8*max(1,abs(s))
def equations(z,tv,sign=1.):
    n=np.exp(z[:7]);p=math.exp(z[7]) if tv else fixed_pressure;gas=n[:5].sum();liquid=n[5:].sum();x=n[5]/liquid
    gm=g[:5]+np.log(n[:5]/gas*p/100000.)
    lm=g[5:]+np.log(n[5:]/liquid)+sign*np.array([activity(coeff[0],x),activity(coeff[1],1-x)])
    atoms=np.array([n[0]+2*n[2]+n[4]+n[5],n[1]+2*n[3]+n[4]+n[6]])/totals-1
    result=np.r_[atoms,gm[2]-2*gm[0],gm[3]-2*gm[1],gm[4]-gm[0]-gm[1],gm[0]-lm[0],gm[1]-lm[1]]
    return np.r_[result,math.log(gas*R*T/(p*.01))] if tv else result
for mode in ('tv','tp','tv_cd','tp_cd','hard','tv_negative'):
    coeff=((.2,.002,.2,.0002),(.1,.001,.1,.0001)) if mode in ('tv_cd','hard') else ((.262,.000878,.01,.00001),(1.414,.001125,.01,.00001)) if mode=='tp_cd' else ((.262,.000878,0,0),(1.414,.001125,0,0))
    if mode=='tv_negative':
        coeff=((-50.,0,0,0),(-50.,0,0,0))
    totals=np.array([68.1/molar_mass,31.9/molar_mass])
    doc=json.loads(subprocess.run([str(fixture),mode],capture_output=True,encoding='utf-8',check=True).stdout)
    actual=np.array([doc['amounts'][n] for n in names]); pressure=doc['pressure_Pa'];tv=mode.startswith('tv')
    fixed_pressure=pressure
    if mode=='tp': assert abs(pressure/589716.4484468034-1)<1e-12
    guess=np.r_[actual,pressure] if tv else actual
    start=[.2,.01,.01,.0001,.001,20.,9.,3e5] if mode=='tv_negative' else guess
    independent=root(lambda z:equations(z,tv),np.log(start),tol=1e-11)
    assert max(abs(equations(independent.x,tv)))<2e-8,independent.message
    assert max(abs(np.exp(independent.x)/guess-1))<2e-7
    assert max(abs(equations(np.log(guess),tv)))<2e-8
    assert max(abs(equations(np.log(guess),tv,-1.)))>1e-3  # rejects reversed activity correction
    assert abs(doc['fixed_point'])<1e-9
    check_hs(doc)
    print(mode, 'agrees with independent SciPy/Cantera root')
coeff=((1.,0,0,0),(0,0,0,0));totals=np.array([1.,1.])/(.0390983+.02298977)
doc=json.loads(subprocess.run([str(fixture),'k1'],capture_output=True,encoding='utf-8',check=True).stdout)
assert not doc['gas_only'] and abs(doc['pressure_Pa']/450000.-1)<1e-12
actual=np.array([doc['amounts'][n] for n in names]);fixed_pressure=450000.
independent=root(lambda z:equations(z,False),np.log(actual),tol=1e-11)
assert max(abs(equations(independent.x,False)))<2e-8
assert max(abs(np.exp(independent.x)/actual-1))<2e-7
assert abs(actual[5]/(actual[5]+actual[6])-.33290531594)<1e-6
check_hs(doc)
print('P,T K1 regression agrees with independent SciPy/Cantera root')
for mode in ('tv_1100','tv_ar'):
    T=1100. if mode=='tv_1100' else 1300.
    coeff=((.2,.002,.2,.0002),(.1,.001,.1,.0001)) if mode=='tv_1100' else ((.262,.000878,0,0),(1.414,.001125,0,0))
    doc=json.loads(subprocess.run([str(fixture),mode],capture_output=True,encoding='utf-8',check=True).stdout)
    check_hs(doc)
    print(mode, 'empirical H/S agrees with independent NASA/Cantera reconstruction')

T=1300.
doc=json.loads(subprocess.run([str(fixture),'gas'],capture_output=True,encoding='utf-8',check=True).stdout)
assert doc['gas_only'] and doc['fixed_point'] is None
assert doc['amounts']['K(L)']==0 and doc['amounts']['Na(L)']==0
gas=ct.Solution(thermo='ideal-gas',species=[species[n] for n in names[:5]])
gas.TPX=T,450000,{'K':1,'Na':1};gas.equilibrate('TP',solver='vcs',rtol=1e-12,max_steps=10000)
x=gas.X; basis=1/(.0390983+.02298977)
gas_moles=basis/(x[0]+2*x[2]+x[4]);ref=x*gas_moles
assert abs(ref[1]+2*ref[3]+ref[4]-basis)<1e-8
for i,n in enumerate(names[:5]):assert abs(doc['amounts'][n]-ref[i])<1e-7*max(1.,ref[i])
assert abs(doc['volume_m3']-gas_moles*R*T/450000)<1e-10
print('gas-only .45 MPa agrees with independent Cantera ideal gas')

# Local roots with disconnected sampled composition branches. Shared NASA data;
# successful local roots do not establish completeness or phase stability.
for mode, guess in (("phase1201",[2.,.4,.1,.02,.1,18.,9.]),("phase1210",[12.,3.,.6,.2,.9,6.,4.5])):
    T=float(mode[5:]); coeff=((.262,.000878,0,0),(1.414,.001125,0,0))
    totals=np.array([68.1/molar_mass,31.9/molar_mass]); fixed_pressure=311055.80235381279
    g=np.array([(species[n].thermo.h(T)-T*species[n].thermo.s(T))/(ct.gas_constant*T) for n in names])
    independent=root(lambda z:equations(z,False),np.log(guess),tol=1e-11)
    assert max(abs(equations(independent.x,False)))<2e-8,independent.message
    doc=json.loads(subprocess.run([str(fixture),mode],capture_output=True,encoding="utf-8",check=True).stdout)
    actual=np.array([doc["amounts"][n] for n in names]);ref=np.exp(independent.x)
    assert max(abs(actual/ref-1))<2e-7
    check_hs(doc)
    print(mode, "local root agrees with independent SciPy/Cantera")
