import json,sys,runpy,subprocess,tempfile
from pathlib import Path
import numpy as np
from scipy.optimize import root
if len(sys.argv)!=2:
 raise SystemExit('Usage: py -3.12 tests/dos_mx_ps_cantera.py <ethermo.exe>')
exe=Path(sys.argv[1]).resolve()
test_dir=Path(__file__).resolve().parent
sys.path.insert(0,str(test_dir))
sys.argv=[str(test_dir/'dos_mx_cantera.py'),str(exe)]
m=runpy.run_path(str(test_dir/'dos_mx_cantera.py'))
names=m['names'];basis=1/(.0390983+.02298977)
for p in (450000.,1000000.):
 if p==450000:
  seed=np.array([.713817765252,.555522620828,.027966895002,.056442324280,.098912182563,.131336262182,.232680548050])
  sol=root(lambda z:m['equations'](np.exp(z),p),np.log(seed),tol=1e-12);ref=np.exp(sol.x)
  assert np.max(np.abs(m['equations'](ref,p)))<1e-12
 else:ref=np.array([0.,0.,0.,0.,0.,1.,1.])
 expected=m['properties'](ref,p);target=expected['entropy_J_per_K']*basis/1000
 with tempfile.TemporaryDirectory() as d:
  f=Path(d)/'mx.txt';f.write_text(f'<Noion>P={p/1e6},S={target:.17g},[K]=1,[Na]=1,MX1=k*K,k*Na;',encoding='utf-8')
  run=subprocess.run([str(exe),'--dos-file',str(f),'--t-min','1299.9','--t-max','1300.1'],capture_output=True,encoding='utf-8',check=True)
 j=json.loads(run.stdout);r=j['points'][0]['result']['tp_result'];actual={x['name']:x['amount_mol']/basis for x in r['species']}
 assert abs(r['temperature_K']-1300)<1e-3
 assert max(abs(actual[name]-n) for name,n in zip(names,ref))<1e-6
 for k,v in expected.items():assert abs(r['properties'][k]/basis-v)<1e-5*max(1,abs(v)),(k,r['properties'][k]/basis,v)
 print(f'DOS MX P,S {p/1e6:g} MPa: T, amounts, H/S/G/Cp match independent reference')
