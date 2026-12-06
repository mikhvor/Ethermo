"""Independent exact Fraction reference for finite binary64 inputs.
No external libraries. Does not emulate the bounded C++ superaccumulator.
"""
from fractions import Fraction as Q
import math

def det(b,a,v):
 return sum(b[i]*(a[(i+1)%3]*v[(i+2)%3]-a[(i+2)%3]*v[(i+1)%3]) for i in range(3))

def classify(P,N):
 if not P or not N:return 'FAIL'
 S=P+N;D=abs(P-N);x=Q.from_float(1e-8/2)
 if D>=S*x:return 'FAIL'
 if 3*D<=S*(3*x-x*x*x):return 'PASS'
 return 'INDETERMINATE'

def verify(inventory,gases):
 if not 0<len(gases)<=128:return 'INDETERMINATE'
 if any(not math.isfinite(x) or x<0 for x in inventory):return 'INDETERMINATE'
 b=tuple(map(Q.from_float,inventory)); gs=[]
 for amount,atoms in gases:
  if not math.isfinite(amount) or amount<float.fromhex('0x1.0000000000000p-1022'):return 'INDETERMINATE'
  if any(not math.isfinite(v) or v<0 for v in atoms):return 'INDETERMINATE'
  gs.append((Q.from_float(amount),tuple(map(Q.from_float,atoms))))
 statuses=[]
 for _,a in gs:
  terms=[amount*det(b,a,v) for amount,v in gs]
  if not any(terms):continue
  P=sum(v for v in terms if v>0);N=-sum(v for v in terms if v<0)
  statuses.append(classify(P,N))
  if statuses[-1]=='FAIL':return 'FAIL'
 return 'PASS' if statuses and all(x=='PASS' for x in statuses) else 'INDETERMINATE'
from pathlib import Path
from itertools import permutations
import subprocess,sys,random
Fraction=Q

ROOT=Path(__file__).resolve().parent
EXE=Path(sys.argv[1]).resolve()

def check(b,gs,label):
 src=f'{len(gs)} '+' '.join(map(repr,b))+'\n'+''.join(repr(n)+' '+' '.join(map(repr,a))+'\n' for n,a in gs)
 p=subprocess.run([str(EXE), "--oracle"],input=src,text=True,capture_output=True,check=True)
 got=p.stdout.split()[0];expected=verify(b,gs)
 if got!=expected:raise AssertionError((label,expected,got,p.stderr))
 print('PASS',label,got)

b=(2.00004,2.0,1.00002)
gs=[(1.,(2.,0.,1.)),(1.,(0.,2.,0.)),(1e-5,(0.,0.,2.)),(2e-5,(2.,0.,0.))]
check(b,gs,'synthetic-baseline')
for perm in permutations(range(3)):
 check(tuple(b[j] for j in perm),[(n,tuple(a[j] for j in perm)) for n,a in gs],f'element-{perm}')
for i in range(len(gs)):
 order=gs[i:]+gs[:i];check(b,order,f'species-rotation-{i}')
bad=gs[:];bad[2]=(gs[2][0]*1.00001,gs[2][1]);check(b,bad,'trace-mutant')
check((1.,1.,1.),[(1.,(2.,0.,1.)),(1.,(0.,0.,2.))],'one-sided')
check((2.,0.,1.),[(1.,(2.,0.,1.))],'proportional-rank')
check(b,[(0.,gs[0][1])]+gs[1:],'zero-amount')
check(b,[(float.fromhex('0x0.0000000000001p-1022'),gs[0][1])]+gs[1:],'subnormal-amount')
check(b,gs*32,'128-gases')
check(b,gs*32+[gs[0]],'129-gases')
mx=float.fromhex('0x1.fffffffffffffp+1023'); tiny=float.fromhex('0x1.0000000000000p-1022')
check((mx,mx,mx),[(tiny,(1.,0.,0.)),(tiny,(0.,1.,0.)),(tiny,(0.,0.,1.))],'max-inventory-min-normal')
check((1.,1.,1.),[(mx,(1.,0.,0.)),(mx,(0.,1.,0.)),(mx,(0.,0.,1.))],'max-amounts')
check((1.,1.,1.),[(1.,(mx,0.,0.)),(1.,(0.,mx,0.)),(1.,(0.,0.,mx))],'max-atoms')
rng=random.Random(82571)
for i in range(40):
 values=[math.ldexp(1.+rng.random(),rng.randint(-1000,1000)) for _ in range(9)]
 sample=[(values[j],tuple(values[3+3*j:6+3*j])) for j in range(2)]
 check((1.,1.,1.),sample,f'random-extreme-{i}')

x=Fraction.from_float(1e-8/2)
for name,r in [('below',x-x**3/2),('within',x-x**3/12),('upper',x),('above',2*x)]:
 assert classify(1+r,1-r)=={'below':'PASS','within':'INDETERMINATE','upper':'FAIL','above':'FAIL'}[name]
 print('PASS Fraction-boundary',name)

# These are saved binary64 snapshots; no NASA data or local build files are read.
import json
for fixture in json.loads((ROOT / 'fixtures' / 'exact_trace_balance_n3.json').read_text()):
 check(tuple(fixture['inventory']), fixture['gases'], f"N3-{fixture['temperature']}")

# Full species permutations and exactly balanced random binary mixtures.
for i, perm in enumerate(permutations(gs)):
 check(b, list(perm), f'all-species-{i}')
rng = random.Random(91021)
for case in range(10):
 g = [(0.5,(1.,0.,0.)),(0.25,(0.,1.,0.)),(0.125,(0.,0.,1.))]
 for _ in range(5):
  a=tuple(float(rng.randint(0,4)) for _ in range(3))
  g.append((2.**(-rng.randint(2,9)),a if any(a) else (1.,1.,1.)))
 inventory=tuple(float(sum(Q.from_float(n)*Q.from_float(a[k]) for n,a in g)) for k in range(3))
 assert verify(inventory,g)=='PASS'
 for repeat in range(4):
  rng.shuffle(g)
  check(inventory,g,f'balanced-{case}-{repeat}')
