"""Compare embedded NASA9 Al species with Cantera and the pinned NASA source.

Usage: py -3.12 tests/nasa_alcl_cantera.py <ethermo.exe> <pinned-thermo.inp>
"""
import hashlib,json,re,subprocess,sys
from pathlib import Path
import cantera as ct
if len(sys.argv)!=3: raise SystemExit(__doc__)
exe=str(Path(sys.argv[1]).resolve()); raw=Path(sys.argv[2]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=="fa7746572952d74e249e818a82a35c113829742fb421a308e167185528884363"
lines=raw.decode().splitlines()
mapping={"AL2":"Al2","ALH":"AlH","ALH2":"AlH2","ALH3":"AlH3","HALO":"HAlO","HALO2":"HAlO2","AL(OH)2":"AlO2H2","AL(OH)3":"AlO3H3","ALOCL":"AlOCl","ALOCL2":"AlOCl2","ALHCL":"AlHCl","ALH2CL":"AlH2Cl","ALHCL2":"AlHCl2","ALOHCL":"AlOHCl","AL(OH)2CL":"AlO2H2Cl","ALOHCL2":"AlOHCl2","ALN":"AlN","ALC":"AlC"}
for original,name in mapping.items():
 hits=[i for i,line in enumerate(lines) if line[:18].strip()==original];assert len(hits)==1
 i=hits[0];meta=lines[i+1];count=int(meta[:2]);assert count==2 and meta[51:52]=="0"
 atoms={}
 for off in range(10,50,8):
  symbol=meta[off:off+2].strip();val=float(meta[off+2:off+8])
  if symbol and val:atoms[symbol.capitalize()]=val
 coeff=[count]
 for k in range(count):
  row=lines[i+2+k*3]; nums=re.findall(r"[+-]?\d\.\d+D[+-]\d+",lines[i+3+k*3]+lines[i+4+k*3]);coeff.extend([float(row[:11]),float(row[11:22])]+[float(v.replace("D","E")) for v in nums[:7]+nums[-2:]])
 sp=ct.Species(name,atoms);sp.thermo=ct.Nasa9PolyMultiTempRegion(coeff[1],coeff[-10],100000,coeff)
 for t in (300.,1500.,5000.):
  proc=subprocess.run([exe,"--temperature",str(t),"--pressure-pa","100000","--species",name+"=1","--candidates",name],capture_output=True,encoding="utf-8")
  assert proc.returncode==0,(name,t,proc.stdout,proc.stderr)
  state=json.loads(proc.stdout); props=state["properties"]; ref={"enthalpy_J":sp.thermo.h(t)/1000,"entropy_J_per_K":sp.thermo.s(t)/1000,"frozen_heat_capacity_J_per_K":sp.thermo.cp(t)/1000}
  for key,want in ref.items():assert abs(props[key]-want)<1e-8*max(1,abs(want)),(name,t,key,props[key],want)
  assert abs(state["properties"]["ideal_gas_volume_m3"]-ct.gas_constant/1000*t/100000)<1e-9
print("PASS: 18 distinct NASA species, 54 H/S/Cp/EOS points vs Cantera and pinned source")
