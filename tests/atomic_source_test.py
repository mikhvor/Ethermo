"""Offline consistency of the pinned NASA atomic-mass records and C++ table."""
import hashlib
import math
import re
from pathlib import Path
root=Path(__file__).resolve().parent.parent
raw=(root/'data/atomic-mass-subset.inp').read_bytes().replace(b'\r\n',b'\n')
assert hashlib.sha256(raw).hexdigest()=='d7dbc996a489fbfdc06b1b8666f819eaf35eac62241de2eba46654a751729408', 'NASA atomic subset bytes differ from pinned extraction'
lines=raw.decode('utf-8').splitlines()
assert len(lines)==106
records={}
for i in range(0,len(lines),2):
    name=lines[i][:18].strip(); metadata=lines[i+1]
    atoms=[(metadata[o:o+2].strip(),float(metadata[o+2:o+8])) for o in range(10,50,8)]
    atoms=[p for p in atoms if p[0] or p[1]]
    assert metadata[51]=='0' and atoms==[(name.upper(),1.0)], name
    mass=float(metadata[52:65]); assert math.isfinite(mass) and mass>0
    assert name.upper() not in records, name
    records[name.upper()]=mass
source=(root/'src/atomic_masses.inc').read_text(encoding='utf-8')
entries=re.findall(r'\{"([A-Z][a-z]?)", ([0-9.]+)\}',source)
assert len(entries)==len(records)==53
assert len({s.upper() for s,_ in entries})==53
for symbol,value in entries:
    assert records[symbol.upper()]==float(value), symbol
print('53 atomic masses match pinned NASA subset')
