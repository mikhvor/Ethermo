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

# Independent constant-volume calculation. Set the mass scale with
# Ethermo's elemental masses before converting to Cantera's kg basis.
import nasa_alkali_cantera as nasa

names = ['H2', 'O2', 'H2O', 'H', 'O', 'OH', 'O3', 'H2O2', 'HO2']
species, phases, _ = nasa.load_species(names)
assert all(phases[name] == 'gas' for name in names)
gas = ct.Solution(thermo='ideal-gas', species=[species[name] for name in names])
with tempfile.TemporaryDirectory() as folder:
    source = pathlib.Path(folder)/'alpha.inp'
    source.write_text('<Noion>V=1,2,U=0,-4000,FUEL=(H2[-1000]),OX=(O2[-4000]),ALPHA=.5,1,2;', encoding='ascii')
    command = [str(nasa.exe), '--dos-file', str(source), '--t-min', '1000', '--t-max', '4000']
    document = json.loads(subprocess.run(command, capture_output=True, check=True, timeout=60).stdout)

assert len(document['points']) == 6
for index, point in enumerate(document['points']):
    alpha, volume = (.5, 1, 2)[index // 2], (1, 2)[index % 2]
    assert point['parameters'] == {'ALPHA':alpha, 'V':volume}
    assert set(point['candidates']) == set(names)
    hydrogen = 1/(.00201588 + alpha*.5*.0319988)
    oxygen = alpha*.5*hydrogen
    energy = -1e6*hydrogen*.00201588 - 4e6*oxygen*.0319988
    # A fully reacted starting composition places the negative energy
    # target in range before the independent equilibrium iteration.
    water = min(hydrogen, 2*oxygen)
    amounts = {'H2O':water, 'H2':hydrogen-water, 'O2':oxygen-.5*water}
    gas.TPX = 3000, 1e6, amounts
    mass = gas.mean_molecular_weight*sum(amounts.values())/1000
    gas.UV = energy/mass, volume/mass
    gas.equilibrate('UV', rtol=1e-11, max_steps=10000)
    state = point['result']['tv_result']
    assert abs(gas.T-state['temperature_K']) < .001
    assert abs(gas.P/state['pressure_Pa']-1) < 1e-6
    assert abs(energy - point['fuel_internal_energy_kJ_kg']*1000) < 1e-6
    assert abs(gas.int_energy_mass*mass-energy) < .1
    actual = {s['name']:s['amount_mol'] for s in state['species']}
    moles = gas.X*mass*1000/gas.mean_molecular_weight
    assert set(actual) == set(names)
    assert max(abs(actual[name]-n) for name,n in zip(names,moles)) < 1e-5
print('FUEL/OX UV: all six ALPHA and volume combinations agree with Cantera')
