import math,json,bisect,time
from fractions import Fraction as Q
from collections import defaultdict
import numpy as np
from R6_D_geometry import groups_exact,POS,U,F,A,T,n,coldpoly
from R6_C_refined import certify
from pathlib import Path
P=Path(__file__).parent
base=json.loads((P/'R6_D_budget_results.json').read_text()); mix=json.loads((P/'R6_E_exact_mass.json').read_text())[-1]
budgets={(z,s):l for z,s,l in json.loads((P/'R6_D_budget_map.json').read_text())}
STEP=128; SCALE=2**32; SIZE=4*65280//STEP+10
K4=int(mix['K']); hist4=defaultdict(int)
for v,m in mix['hist']:hist4[(v+STEP-1)//STEP]+=int(m)
cur=0; cdf=[]
for i in range(SIZE):
 cur+=hist4[i]; cdf.append((cur*SCALE+K4-1)//K4)
assert cur==K4
cdf=np.array(cdf,dtype=np.int64); first=int(np.searchsorted(cdf,1))
start=time.time(); hist,groups=groups_exact(79360,4,256,True,0,budgets); K3=sum(hist.values()); assert K3==int(base['K']); print('groups',len(groups),'time',time.time()-start,flush=True)
h=defaultdict(lambda: [defaultdict(int) for _ in range(4)])
for z,s,cap,a,b,hw,H,C,W,ci,wi in groups:
 mass=coldpoly(C,W,125,budgets[(z,s)])
 hh=h[z]; hh[0][0]+=H*mass; hh[3][(s+z+STEP-1)//STEP]+=H*mass
 for r,vals in [(1,np.r_[a,b,np.full(len(a),z)]),(2,np.r_[np.full(len(a),s),a+z,b+z])]:
  idx=(vals+STEP-1)//STEP; ww=np.tile(hw,3)
  for i in np.unique(idx):hh[r][int(i)]+=int(ww[idx==i].sum())*mass
print('aggregated',len(h),'time',time.time()-start,flush=True)
def conv(a,b):
 width=((sum(a)*sum(b)).bit_length()+8)//8
 aa=int.from_bytes(b''.join(int(v).to_bytes(width,'little') for v in a),'little'); bb=int.from_bytes(b''.join(int(v).to_bytes(width,'little') for v in b),'little')
 raw=(aa*bb).to_bytes(width*(len(a)+len(b)-1),'little')
 return [int.from_bytes(raw[i:i+width],'little') for i in range(0,len(raw),width)]
num=0; count=0
for z,hs in h.items():
 ci=bisect.bisect_left(POS,z*U); den=1+2*ci
 v=[0]*((z+STEP-1)//STEP+1); v[0]=1+ci
 for m in POS[:ci]:v[(m+STEP*U-1)//(STEP*U)]+=1
 assert sum(v)==den
 powers=[[1]]
 for d in range(1,5):powers.append(conv(powers[-1],v))
 for r in range(4):
  for l in range(4-r):
   d=4-r-l
   mult=math.comb(3-r,l)*math.comb(125,d)*2**d
   p=powers[d]; pd=den**d
   for i,mass in hs[r].items():
    assert i+len(p)<=len(cdf)
    jj=max(0,first-i)
    if jj>=len(p):continue
    ev=sum(int(cdf[i+j])*p[j] for j in range(jj,len(p)) if p[j]); num+=mass*mult*((ev+pd-1)//pd)
 count+=1
 if count%100==0:print('z',count,'time',time.time()-start,flush=True)
A4=16*math.comb(128,4); p=Q(num,K3*SCALE*A4)
N3=int(base['N']); N4=int(mix['N']); N=N3+N4; q=Q(N3,N)
a3=Q(base['a_upper']); a4=Q(mix['ah_rational'])+Q(T,N4)
a=q*q*a3+(1-q)**2*a4+2*q*(1-q)*T*p
cross=((a-Q(T,N))*A/T-1)/2
print('p',float(p),'a',float(a),flush=True)
res=certify(N,cross.denominator,cross.numerator,1)
res.update(p43_upper=str(p),p43_approx=float(p),a_mixed=str(a),step=STEP,method='Harris dominance by iid nonhot below z, positive-part signed scores, exact mass and integer CDF')
(P/'R7_mixed_cert_results.json').write_text(json.dumps(res,indent=2)); print({k:v for k,v in res.items() if k not in ('p43_upper','a_mixed')},flush=True)
