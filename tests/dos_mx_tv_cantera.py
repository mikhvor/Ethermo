"""Optional: py -3.12 tests/dos_mx_tv_cantera.py <ethermo.exe>.

Checks actual DOS V,T against an independent NASA9/chemical-potential root.
Condensed volume is deliberately excluded. This does not validate the data
experimentally or imply support for nonideal ASTRA solutions.
"""
import json
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

import numpy as np
from scipy.optimize import root

if len(sys.argv)!=2:
    raise SystemExit('Usage: py -3.12 tests/dos_mx_tv_cantera.py <ethermo.exe>')
exe=Path(sys.argv[1]).resolve()
test_dir=Path(__file__).resolve().parent
sys.path.insert(0,str(test_dir))
sys.argv=[str(test_dir/'dos_mx_cantera.py'),str(exe)]
m=runpy.run_path(str(test_dir/'dos_mx_cantera.py'))
names=m['names']; pressure=450000.; temperature=1300.
basis=1/(.0390983+.02298977)
seed=np.array([.713817765252,.555522620828,.027966895002,.056442324280,.098912182563,.131336262182,.232680548050])
solution=root(lambda z:m['equations'](np.exp(z),pressure),np.log(seed),tol=1e-12)
reference=np.exp(solution.x)
assert np.max(np.abs(m['equations'](reference,pressure)))<1e-12
expected=m['properties'](reference,pressure)
volume=reference[:5].sum()*basis*m['R']*temperature/pressure

with tempfile.TemporaryDirectory() as temporary:
    path=Path(temporary)/'mx.txt'
    path.write_text(f'<Noion>V={volume:.17g},T={temperature:g},[K]=1,[Na]=1,MX1=k*K,k*Na;',encoding='utf-8')
    proc=subprocess.run([str(exe),'--dos-file',str(path)],capture_output=True,encoding='utf-8',check=True)
document=json.loads(proc.stdout)
assert document['status']=='complete' and document['points'][0]['status']=='ok'
result=document['points'][0]['result']
assert result['model']=='ideal-gas-ideal-solution'
assert result['volume_model']=='gas_only_condensed_volume_ignored'
assert any('Объём конденсата не учитывается' in w for w in document['warnings'])
assert abs(result['temperature_K']-temperature)<1e-10
assert abs(result['pressure_Pa']/pressure-1)<1e-7
assert abs(result['properties']['ideal_gas_volume_m3']/volume-1)<1e-9
assert abs(document['input']['volume_m3_kg']/volume-1)<1e-12
actual_by_name={entry['name']:entry for entry in result['species']}
assert set(actual_by_name)==set(names)
amount=np.array([actual_by_name[name]['amount_mol']/basis for name in names])
assert np.all(np.isfinite(amount)) and np.all(amount>=0)
assert max(abs(amount-reference))<1e-7
assert max(abs(m['atoms']@amount-1))<1e-9
assert max(abs(m['equations'](amount,result['pressure_Pa'])))<1e-8
for name in ('K(L)','Na(L)'):
    assert actual_by_name[name]['solution_group']=='MX1'
for key,value in expected.items():
    assert abs(result['properties'][key]/basis-value)<1e-7*max(1,abs(value)),key
assert result['max_kkt_residual']<1e-8
internal=result['properties']['enthalpy_J']-result['pressure_Pa']*volume
assert abs(result['properties']['internal_energy_J']-internal)<1e-10*max(1,abs(internal))
reference_u=expected['enthalpy_J']*basis-pressure*volume
assert abs(internal-reference_u)<1e-7*max(1,abs(reference_u))
print('DOS MX V,T: P, amounts, H/S/G/Cp, gas volume and balance match independent root')
