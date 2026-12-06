"""Compare EXAMPLE7 inlet composition at TP with Cantera, not nozzle mode.
Usage: py -3.12 tests/dos_example7_tp_cantera.py <path-to-ethermo.exe>
Cantera and Ethermo use the same NASA9 records; this is not experimental validation.
Condensed Cantera phases use nearly zero volume to match Ethermo's approximation.
"""
import ast, json, pathlib, re, subprocess, sys, tempfile
import cantera as ct
root=pathlib.Path(__file__).resolve().parents[1]
if len(sys.argv)!=2: raise SystemExit(__doc__)
exe=pathlib.Path(sys.argv[1]).resolve()
rows=(root/'data/thermo-subset.inp').read_text(encoding='utf-8').splitlines()
mp={}
for node in ast.parse((root/'data/extract_nasa.py').read_text(encoding='utf-8')).body:
 if isinstance(node,ast.Assign) and len(node.targets)==1 and isinstance(node.targets[0],ast.Name) and node.targets[0].id in ('aliases','example7_extra','example4_gases','ion_aliases'):
  mp.update(ast.literal_eval(node.value))
mp.update({'MgCL2(cr)':'MgCl2(cr)','MgCL2(L)':'MgCl2(L)'})
lookup={};i=0
while i<len(rows):
 orig=rows[i][:18].strip();m=rows[i+1];count=int(m[:2]);name=mp.get(orig,orig);atoms={}
 for off in range(10,50,8):
  x=m[off:off+2].strip();n=float(m[off+2:off+8])
  if x and n:atoms[x.capitalize()]=n
 coefficients=[count]
 for k in range(count):
  row=rows[i+2+k*3]; nums=re.findall(r'[+-]?\d\.\d+D[+-]\d+',rows[i+3+k*3]+rows[i+4+k*3])
  coefficients.extend([float(row[:11]),float(row[11:22])]+[float(v.replace('D','E')) for v in nums[:7]+nums[-2:]])
 sp=ct.Species(name,atoms,charge=-atoms.get('E',0))
 sp.thermo=ct.Nasa9PolyMultiTempRegion(coefficients[1],coefficients[-10],100000,coefficients)
 lookup[name]=(sp,m[51:52]=='0');i+=2+3*count
with tempfile.TemporaryDirectory() as d:
 p=pathlib.Path(d)/'input.txt'
 for ion in ('Noion','Ion'):
  for temp in (3000,3782.56,4500):
   p.write_text(f'<{ion}>P=4.5,T={temp},[H]=23.874,[N]=14.925,[O]=24.48,[Cl]=1.277,[Al]=7.412,[C]=10.821;',encoding='utf-8')
   doc=json.loads(subprocess.run([str(exe),'--dos-file',str(p)],capture_output=True,encoding='utf-8',check=True).stdout)
   result=doc['points'][0]['result'];actual={a['name']:a['amount_mol'] for a in result['species']}; candidates=doc['points'][0]['candidates'];atoms=doc['input']['element_moles']
   assert set(actual)==set(candidates) and result['max_kkt_residual']<1e-8
   g=[name for name in candidates if lookup[name][1]];c=[name for name in candidates if not lookup[name][1]]
   gas=ct.Solution(name='gas',thermo='ideal-gas',species=[lookup[n][0] for n in g])
   gas.TPX=temp,4500000,{n:atoms[n] for n in ('H','N','O','Cl','Al','C')}; phases=[(gas,sum(atoms.values()))]
   for name in c:
    sp=lookup[name][0];record=dict(sp.input_data)
    record['equation-of-state']={'model':'constant-volume','molar-density':'1.0e9 kmol/m^3'}
    sp=ct.Species.from_dict(record);pure=ct.Solution(name=name,thermo='ideal-condensed',species=[sp])
    pure.TPX=temp,4500000,{name:1};phases.append((pure,0))
   mix=ct.Mixture(phases);mix.T=temp;mix.P=4500000
   mix.equilibrate('TP',solver='vcs',rtol=1e-12,max_steps=50000)
   ref=dict(zip(mix.species_names,map(float,mix.species_moles)));scale=max(atoms.values())
   err=max(abs(actual[n]-ref[n]) for n in actual)/scale
   residual=max(abs(sum(actual[n]*lookup[n][0].composition.get(e,0) for n in actual)-atoms[e])/atoms[e] for e in ('H','N','O','Cl','Al','C'))
   pos=sum(actual[n]*max(lookup[n][0].charge,0) for n in actual);neg=sum(actual[n]*max(-lookup[n][0].charge,0) for n in actual)
   charge=abs(pos-neg)/max(pos,neg) if pos else 0
   assert err<1e-8 and residual<1e-9 and charge<1e-9,(ion,temp,err,residual,charge)
   print(ion,temp,'species',len(actual),'maxdiff/scale',err,'balance',residual,'charge rel',charge)
