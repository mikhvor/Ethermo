"""Independent inverse U check with SciPy/NASA9; shared data, not ASTRA validation."""
import json, math, subprocess, sys
from pathlib import Path
import cantera as ct
import numpy as np
from scipy.optimize import root

if len(sys.argv)!=3: raise SystemExit('usage: script <inverse-test.exe> <ethermo.exe>')
fixture=Path(sys.argv[1]).resolve(); exe=Path(sys.argv[2]).resolve()
sys.path.insert(0,str(Path(__file__).parent));sys.argv=['nasa_alkali_cantera.py',str(exe)]
import nasa_alkali_cantera as nasa
names=['K','Na','K2','Na2','KNa','K(L)','Na(L)'];sp,_,_=nasa.load_species(names)
R=ct.gas_constant/1000; total_mass=68.1*.0390983+31.9*.02298977
totals=np.array([68.1/total_mass,31.9/total_mass]);target=914461.906345
def equations(z):
    n=np.exp(z[:7]);p=math.exp(z[7]);t=math.exp(z[8]);gas=n[:5].sum();liquid=n[5:].sum();x=n[5]/liquid
    g=np.array([(sp[k].thermo.h(t)-t*sp[k].thermo.s(t))/(ct.gas_constant*t) for k in names])
    delta=np.array([1000*(.262+.000878*t)*(1-x)**2,1000*(1.414+.001125*t)*x*x])
    gm=g[:5]+np.log(n[:5]/gas*p/100000);lm=g[5:]+np.log(n[5:]/liquid)+delta/(R*t)
    h=sum(n[i]*sp[k].thermo.h(t)/1000 for i,k in enumerate(names))+n[5]*delta[0]+n[6]*delta[1]
    return np.r_[(n[0]+2*n[2]+n[4]+n[5])/totals[0]-1,(n[1]+2*n[3]+n[4]+n[6])/totals[1]-1,
        gm[2]-2*gm[0],gm[3]-2*gm[1],gm[4]-gm[0]-gm[1],gm[0]-lm[0],gm[1]-lm[1],
        math.log(gas*R*t/(p*.01)),(h-p*.01-target)/1e6]
guess=np.array([.25,.06,.02,.004,.02,20.,9.,311000.,1200.])
answer=root(equations,np.log(guess),tol=1e-10)
assert np.max(np.abs(equations(answer.x)))<1e-8,answer.message
reference=np.exp(answer.x)
doc=json.loads(subprocess.run([str(fixture),'fixture'],capture_output=True,encoding='utf-8',check=True,timeout=120).stdout)
assert abs(doc['temperature_K']/reference[8]-1)<2e-6
assert abs(doc['pressure_Pa']/reference[7]-1)<2e-6
assert max(abs(doc['amounts'][name]/reference[i]-1) for i,name in enumerate(names))<2e-5
assert abs(doc['enthalpy_J']-doc['pressure_Pa']*.01-target)<.1
print('Empirical MX inverse U agrees with independent SciPy/NASA9 root')
