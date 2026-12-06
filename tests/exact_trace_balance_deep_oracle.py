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


from pathlib import Path
from fractions import Fraction as F
from itertools import permutations
import sys
import subprocess,math,random
exe=Path(sys.argv[1]).resolve()
def invoke(b,gs):
 src=f'{len(gs)} '+' '.join(map(repr,b))+'\n'+''.join(repr(n)+' '+' '.join(map(repr,a))+'\n' for n,a in gs)
 p=subprocess.run([str(exe)],input=src,text=True,capture_output=True,check=True);return p.stdout.splitlines()
def check(b,gs,label):
 lines=invoke(b,gs);b=tuple(map(F.from_float,b));aa=[tuple(map(F.from_float,a)) for _,a in gs];nn=[F.from_float(n) for n,_ in gs];ds={};anchors={}
 for line in lines:
  x=line.split()
  if x[0]=='D':ds[int(x[1]),int(x[2])]=F(int(x[4],16)*int(x[3]),1<<3222)
  if x[0]=='A':anchors[int(x[1])]=(F(int(x[2],16),1<<4296),F(int(x[3],16),1<<4296),x[4])
 assert len(ds)==len(gs)**2 and len(anchors)==len(gs),(label,lines[-1:])
 for j,a in enumerate(aa):
  vals=[det(b,a,v) for v in aa]
  for i,d in enumerate(vals):assert d==ds[j,i],(label,'det',j,i)
  terms=[d*n for d,n in zip(vals,nn)];P=sum(x for x in terms if x>0);N=-sum(x for x in terms if x<0)
  expected='RANK_ZERO' if not any(vals) else classify(P,N)
  assert (P,N,expected)==anchors[j],(label,'anchor',j,expected,anchors[j][2])
 print('PASS',label,'gases',len(gs),'anchor-statuses',','.join(v[2] for v in anchors.values()))
 return [v[2] for v in anchors.values()]

def parts(x):
 out=[]
 while x:
  f=float(x)
  if F.from_float(f)>x:f=math.nextafter(f,0.)
  assert f>0
  out.append(f);x-=F.from_float(f)
 return out

def boundary(r):
 p,n=parts(1+r),parts(1-r)
 return [(1.,(1.,0.,0.))]+[(v,(0.,1.,0.)) for v in p]+[(v,(0.,0.,1.)) for v in n]
x=F.from_float(1e-8/2)
for name,r,expected in [('pass',x-x**3/2,'PASS'),('indeterminate',x-x**3/12,'INDETERMINATE'),('fail',x,'FAIL')]:
 g=boundary(r);statuses=check((1.,1.,1.),g,'boundary-'+name);assert statuses[0]==expected
 rng=random.Random(44)
 for i in range(5):
  other=g[:];rng.shuffle(other);check((1.,1.,1.),other,f'boundary-{name}-shuffle-{i}')
g=[(1.,(2.,0.,1.)),(1.,(0.,2.,0.)),(1e-5,(0.,0.,2.)),(2e-5,(2.,0.,0.))];b=(2.00004,2.,1.00002)
for i,p in enumerate(permutations(g)):check(b,list(p),f'all-species-{i}')
for i,p in enumerate(permutations(range(3))):check(tuple(b[j] for j in p),[(n,tuple(a[j] for j in p)) for n,a in g],f'all-elements-{i}')
rng=random.Random(91021)
for case in range(10):
 g=[(0.5,(1.,0.,0.)),(0.25,(0.,1.,0.)),(0.125,(0.,0.,1.))]
 for _ in range(5):
  atoms=tuple(float(rng.randint(0,4)) for _ in range(3))
  if not any(atoms):atoms=(1.,1.,1.)
  g.append((2.**(-rng.randint(2,9)),atoms))
 b=tuple(float(sum(F.from_float(n)*F.from_float(a[k]) for n,a in g)) for k in range(3))
 assert all(v=='PASS' for v in check(b,g,f'balanced-varied-{case}'))
 for repeat in range(3):
  rng.shuffle(g);assert all(v=='PASS' for v in check(b,g,f'balanced-varied-{case}-shuffle-{repeat}'))
