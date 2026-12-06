"""Optional: py -3.12 tests/dos_fuel_cantera.py <ethermo.exe>; requires Cantera 3.2."""
import json,cantera as ct,re,pathlib,subprocess,sys,tempfile
with tempfile.TemporaryDirectory() as d:
 f=pathlib.Path(d)/'input.txt'
 f.write_text('<Ion>OX=(N53.91 O14.48 Ar0.32[.25]),FUEL=(C3.06 H8.05[-2318.8]),ALPHA=1.2,1.0,0.8,P=4,I=0;',encoding='utf-8')
 output=subprocess.run([str(pathlib.Path(sys.argv[1]).resolve()),'--dos-file',str(f),'--t-min','1800','--t-max','2600'],capture_output=True,encoding='utf-8',check=True)
 j=json.loads(output.stdout)
lines=pathlib.Path('data/thermo-subset.inp').read_text(encoding='utf8').splitlines()
for p in j['points']:
 names=p['candidates']; r=p['result']['tp_result']; T=r['temperature_K']; atoms=p['element_moles'];gases=[];phases=[];i=0
 while i<len(lines):
  name=lines[i][:18].strip();m=lines[i+1];n=int(m[:2]);a={};co=[n]
  for k in range(10,50,8):
   el=m[k:k+2].strip();v=float(m[k+2:k+8]);
   if el and v:a[el.capitalize()]=v
  for k in range(n):
   row=lines[i+2+k*3]; nums=re.findall(r'[+-]?\d\.\d+D[+-]\d+',lines[i+3+k*3]+lines[i+4+k*3]);co.extend([float(row[:11]),float(row[11:22])]+[float(v.replace('D','E')) for v in nums[:7]+nums[-2:]])
  if name in names:
   sp=ct.Species(name,a,charge=-a.get('E',0));sp.thermo=ct.Nasa9PolyMultiTempRegion(co[1],co[-10],1e5,co)
   if m[51]=='0': gases.append(sp)
   else:phases.append(sp)
  i+=2+3*n
 gas=ct.Solution(name='gas',thermo='ideal-gas',species=gases);q={'C':atoms['C']/2,'H2':atoms['H']/2,'O2':atoms['O']/2,'N2':atoms['N']/2,'Ar':atoms['Ar']};gas.TPX=T,4e6,q;ps=[(gas,sum(q.values()))]
 for sp in phases:
  d=dict(sp.input_data);d['equation-of-state']={'model':'constant-volume','molar-volume':'1e-20 m^3/kmol'};phase=ct.Solution(name=sp.name,thermo='fixed-stoichiometry',species=[ct.Species.from_dict(d)]);phase.TP=T,4e6;ps.append((phase,atoms['C']/2 if sp.name=='C(gr)' else 0))
 mix=ct.Mixture(ps);mix.T=T;mix.P=4e6
 try:
  mix.equilibrate('TP',solver='vcs',max_steps=10000,rtol=1e-10)
  expected={mix.species_name(i):mix.species_moles[i] for i in range(mix.n_species)};actual={v['name']:v['amount_mol'] for v in r['species']};delta=max(abs(x-actual.get(k,0)) for k,x in expected.items());h=sum(mix.phase_moles(i)*phase.enthalpy_mole for i,(phase,_) in enumerate(ps))/1000
  charge=mix.element_moles(mix.element_index('E')); error=h-p['result']['target_enthalpy_J']; balances={el:mix.element_moles(mix.element_index(el))-atoms[el] for el in ('C','H','N','O','Ar')}
  if delta>1e-6 or abs(error)>1 or abs(charge)>1e-8 or max(map(abs,balances.values()))>1e-8: raise AssertionError((delta,error,charge,balances))
  print('alpha',p['value'],'T',T,'delta mol',delta,'H error J',error,'E',charge)
 except Exception as e: raise RuntimeError(f"Cantera verification failed for alpha={p['value']}") from e
