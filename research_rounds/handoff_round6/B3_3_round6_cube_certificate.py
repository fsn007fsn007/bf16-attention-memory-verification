"""Directed-interval evaluation of feasible BF16 queries for all ten pattern orbits."""
import json, math
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
P=Path(__file__).resolve().parent
mp.mp.dps=100;mp.iv.dps=80;iv=mp.iv
D=json.loads((P/'B3_3_round6_results.json').read_text())

def fi(x):
    f=F(x);return iv.mpf(f.numerator)/f.denominator

def rho(x):
    e=iv.exp(2*fi(x)/iv.sqrt(128));return (e-1)/(e+1)

def lo(x):return mp.mpf(x.a._mpi_[0])
def hi(x):return mp.mpf(x.b._mpi_[1])
def lower_abs(x):return max(mp.mpf(0),lo(x),-hi(x))

def calc(g,query,r):
    a,b,l,h,k=query;k=int(k);n=r-2
    assert F(a)**2+F(b)**2+(n-k)*F(l)**2+k*F(h)**2<=256*r
    # check exact numerical BF16 representation via <=8 significant bits
    for x in (a,b,l,h):
        z=F(x);v=z.numerator
        if v:assert (v//(v&-v)).bit_length()<=8 and -133<=-(z.denominator.bit_length()-1)+(v&-v).bit_length()-1<=127
    A,B=rho(a),rho(b);p,q=(1+A)/2,(1+B)/2
    W1=[[p,1-p],[1-p,p]];W2=[[q,1-q],[1-q,q]];J=[1,-1,-1,1];rest=rho(l)**(n-k)*rho(h)**k
    vals=[rest*sum(W1[i>>1][j>>1]*W2[i&1][j&1]*J[j]*g[j] for j in range(4)) for i in range(4)]
    return max(lower_abs(v) for v in vals)
rows=[]
for d in D['third']:
 r=d['r'];bounds=[calc(p['pattern'],p['query'],r) for p in d['patterns']];b=min(bounds)
 rows.append({'r':r,'certified_lower_floor_1e8':str(mp.floor(b*10**8)/10**8),'per_pattern_lower': [mp.nstr(x,40) for x in bounds]})
(P/'B3_3_round6_cube_certificate.json').write_text(json.dumps(rows,indent=2));print(rows)
# Certify the third-threshold minimizing orbit: g=(1,1,1,0).
# Continuous upper bound via unit boxes. Each face entry is bilinear in rho1,rho2,
# so its absolute maximum on a box is at a corner. Remaining coordinates are bounded
# by equal continuous magnitudes using concavity of log tanh and Cauchy-Schwarz.
for row,d in zip(rows,D['third']):
 r=d['r'];B=256*r;M=math.isqrt(B)+1
 rr=[rho(i) for i in range(M+1)];V={}
 for i in range(M+1):
  for j in range(M+1):
   a,b=rr[i],rr[j];p,q=(1+a)/2,(1+b)/2;z=a*b
   vals=[z-p*q,z+p*(1-q),z+(1-p)*q,z-(1-p)*(1-q)]
   V[i,j]=max(max(abs(lo(x)),abs(hi(x))) for x in vals)
 cache={};upper=mp.mpf(0)
 for i in range(M):
  for j in range(M):
   R=B-i*i-j*j
   if R<0:continue
   if R not in cache:
    e=iv.exp(2*iv.sqrt(iv.mpf(R)/((r-2)*128)));cache[R]=hi(((e-1)/(e+1))**(r-2))
   m=max(V[i,j],V[i+1,j],V[i,j+1],V[i+1,j+1])
   upper=max(upper,hi(iv.mpf(m)*iv.mpf(cache[R])))
 target=[i for i,p in enumerate(d['patterns']) if p['pattern']==[-1,-1,-1,0]][0]
 other=min(calc(p['pattern'],p['query'],r) for i,p in enumerate(d['patterns']) if i!=target)
 assert upper<other
 row['three_ones_certified_continuous_upper_1e6']=str(mp.ceil(upper*10**6)/10**6)
 row['other_orbit_certified_lower_1e6']=str(mp.floor(other*10**6)/10**6)
 row['minimizing_orbit_proven']='three equal nonzero entries and one zero'
(P/'B3_3_round6_cube_certificate.json').write_text(json.dumps(rows,indent=2));print([{k:v for k,v in row.items() if k!='per_pattern_lower'} for row in rows])
