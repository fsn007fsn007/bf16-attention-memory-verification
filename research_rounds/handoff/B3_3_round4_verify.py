import math,json,itertools,random
from pathlib import Path
from fractions import Fraction as Q
import mpmath as mp
mp.mp.dps=100; mp.iv.dps=80; iv=mp.iv
HERE=Path(__file__).resolve().parent
F=65279; A=8*math.comb(128,3); K=65; C=64737
# all exact integer units of 2^-133
P=[j for j in range(128)]+[(128+f)<<(p+126) for p in range(-126,128) for f in range(128)]
U=1<<253; M=255*U
assert len(P)==32640 and P[-1]==M
assert sum(191*U<=x<=255*U for x in P)==K
assert 2*sum(0<x<=60*U for x in P)+1==C
assert Q(3*191-2*255-60)-Q(255,128)>1
# Exact extremal dot products on 3 target support positions. Each sign-adjusted coefficient belongs
# to own matching hot, opposite hot, or cold interval. For distinct addresses at least one nonmatch.
# Test all 3^3 types and perturbed query positions, including endpoints.
checks=0
for types in itertools.product(range(3),repeat=3):
 if types==(0,0,0):continue
 endpoints=[[(191,255),(-255,-191),(-60,60)][t] for t in types]
 for pos in [-1,0,1,2]:
  weights=[Q(1)+Q(i==pos,128) for i in range(3)]
  for vv in itertools.product(*endpoints):
   assert sum(w*(191-x) for w,x in zip(weights,vv))>1
   checks+=1

def fact(n):
 if n==0:return iv.mpf(0),iv.mpf(0)
 x=iv.mpf(n); v=(x+iv.mpf('0.5'))*iv.log(x)-x+iv.log(2*iv.pi)/2
 return v+1/(12*x+1),v+1/(12*x)
def bounds(N,T):
 a,b=fact(N); c,d=fact(T); e,f=fact(N-T)
 v=iv.mpf(T)*(3*iv.log(K)+125*iv.log(C)+127*iv.log(F)+iv.log(F-2))
 lo=(a-d-f+v)/iv.log(2); hi=(b-c-e+v)/iv.log(2)
 l=mp.mpf(lo.a._mpi_[0]); h=mp.mpf(hi.b._mpi_[1]); assert mp.ceil(l)==mp.ceil(h)
 return dict(T=T,bits=int(mp.ceil(l)),percent=float(100*mp.ceil(l)/(4096*T)),log_lower=mp.nstr(l,50),log_upper=mp.nstr(h,50))
rows=[bounds(A,T) for T in (2**17,2**19,2**20)]
# Check score separation and ability to distinguish every differing coordinate on random sparse-address keys.
r=random.Random(20261209)
def make(s,sign):
 out=[P[r.randrange((C+1)//2)]*r.choice([-1,1]) for _ in range(128)]
 for i,sgn in zip(s,sign):out[i]=sgn*r.randrange(191,256)*U
 return out
# score numerators with query units delta; qdot is in units delta^2
D=1<<133
n=0
for _ in range(2000):
 s=sorted(r.sample(range(128),3));sgn=[r.choice([-1,1]) for _ in s]
 x=make(s,sgn); y=make(s,sgn)
 def base(z):return sum(z[i]*g*D for i,g in zip(s,sgn))
 a,b=base(x),base(y)
 if a==b and x!=y:
  j=next(i for i in range(128) if x[i]!=y[i])
  u=sgn[s.index(j)]*(D//128) if j in s else 1
  assert a+u*x[j]!=b+u*y[j]
 s2=sorted(r.sample(range(128),3));sgn2=[r.choice([-1,1]) for _ in s2]; z=make(s2,sgn2)
 if (s,sgn)!=(s2,sgn2):
  assert base(x)-base(z)>U*D
  for i,g in zip(s,sgn): assert base(x)-base(z)+g*(D//128)*(x[i]-z[i])>U*D
  for i in [i for i in range(128) if i not in s][:2]:assert base(x)-base(z)+x[i]-z[i]>U*D-D//16
 n+=1
out={'addresses':A,'hot_levels':K,'cold_levels':C,'endpoint_tests':checks,'random_exact_integer_trials':n,'rows':rows}
print(json.dumps(out,indent=2));(HERE/'B3_3_round4_results.json').write_text(json.dumps(out,indent=2))
