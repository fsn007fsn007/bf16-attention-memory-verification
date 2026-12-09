#!/usr/bin/env python3
"""Optimize warm budget per geometry using floating point only to choose the family.
Final certificate re-enumerates the chosen family using integer arithmetic.
"""
import numpy as np, math, json, time
from collections import Counter
from fractions import Fraction as Q
from R6_D_geometry import groups_exact,count_conflict,POS,U,F,A,T,n,certify,coldpoly
S=79360; step=64; L0=4; Lmax=10; m=256
hist,groups=groups_exact(S,L0,m,True,0); K0=sum(hist.values()); B=math.ceil(3*65280/step)+5
warm=np.array([(v+step*U-1)//(step*U) for v in POS],dtype=np.int64)
wa=np.array([(255*v+256*step*U-1)//(256*step*U) for v in POS],dtype=np.int64)

def geom(g):
 z,s,cap,a,b,hw,H,C,W,ci,wi=g
 idx=(256*(s+z)-a+256*step-1)//(256*step); off=int(idx.min()); th=np.bincount(idx-off,weights=hw/H)
 out=[]
 if W:
  wi0=warm[ci:wi]; start=int(wi0[0]); w=2*np.bincount(wi0-start)/W; wr=np.array([1.])
  for r in (1,2,3):
   wr=np.convolve(wr,w)
   if r==1:
    q=wa[ci:wi]; base=int(q[0]); ww=2*np.bincount(q-base)/W; shift=0
    hot=np.r_[np.full(len(a),s,dtype=np.int64),a+z,b+z]; weights=np.tile(hw/H,3)
   elif r==2:
    base=r*start; ww=wr; shift=cap//(256*step); hot=np.r_[a,b,np.full(len(a),z,dtype=np.int64)];weights=np.tile(hw/H,3)
   else:
    base=r*start; ww=wr; shift=cap//(256*step);hot=np.array([0]);weights=np.array([1.])
   idx=(hot+step-1)//step+base-shift; off2=int(idx.min()); hh=np.bincount(idx-off2,weights=weights);out.append((off2,np.convolve(hh,ww)))
 return (off,th),out

def options(g):
 z,s,cap,a,b,hw,H,C,W,ci,wi=g
 base=float(Q(H*C**n,K0)); terms=np.array([math.comb(n,l)*(W/C)**l for l in range(Lmax+1)])
 mass=base*np.cumsum(terms); coeff=np.zeros((Lmax+1,3))
 for r in (1,2,3):
  coeff[r:,r-1]=base*np.cumsum([math.comb(l,r)*terms[l] for l in range(r,Lmax+1)])
 return mass,coeff

print('building geometries',len(groups),flush=True); start=time.monotonic()
data=[]
for g in groups:data.append((geom(g),options(g)))
print('built',time.monotonic()-start,flush=True)
def distributions(budget):
 th=np.zeros(B); ch=np.zeros(B)
 for ((t,cs),(mass,coef)),L in zip(data,budget):
  i,v=t; th[i:i+len(v)]+=mass[L]*v
  for r,(i,v) in enumerate(cs):ch[i:i+len(v)]+=coef[L,r]*v
 return th,ch

def measure(th,ch):
 k=th.sum(); cross=np.dot(np.cumsum(th),ch)/k**2; a=T/A*(1+2*cross)
 d=(1+(1-a)*math.log1p(-a)/a)/math.log(2) if a<1 else math.inf
 return -math.log2(k)+d,k,cross,a
budget=np.full(len(groups),L0,dtype=int); th,ch=distributions(budget); best=measure(th,ch);print('base',best,flush=True)
for iteration in range(5):
 loss,k,cross,a=measure(th,ch); deriv=(-math.log1p(-a)-a)/(a*a*math.log(2)); lam=2*T/A*deriv
 incoming=np.cumsum(ch[::-1])[::-1]/k; outgoing=np.cumsum(th)/k
 proposed=[]
 for (t,cs),(mass,coef) in data:
  i,v=t; inc=np.dot(v,incoming[i:i+len(v)])
  out=np.array([np.dot(v,outgoing[i:i+len(v)]) for i,v in cs]); cost=coef[:,:len(out)]@out
  score=mass*(1/math.log(2)+2*lam*cross-lam*inc)-lam*cost
  proposed.append(int(np.argmax(score)))
 proposed=np.array(proposed); candidates=[proposed,np.clip(proposed,budget-1,budget+1),np.clip(proposed,budget-2,budget+2)]
 improved=False
 for cand in candidates:
  t1,c1=distributions(cand); trial=measure(t1,c1);print('iteration',iteration,trial,dict(Counter(cand)),flush=True)
  if trial[0]<best[0]-1e-9: best=trial;budget=cand;th=t1;ch=c1;improved=True
 if not improved:break
mapping={(g[0],g[1]):int(v) for g,v in zip(groups,budget)}
with open('R6_D_budget_map.json','w') as f:json.dump([[z,s,l] for (z,s),l in mapping.items()],f,separators=(',',':'))
print('certifying',best,flush=True)
hist,groups=groups_exact(S,L0,m,True,0,mapping); K=sum(hist.values());N=math.comb(128,3)*K
K,num,scale=count_conflict(hist,groups,step,L0,True,mapping); res=certify(N,K,num,scale)
res.update(threshold=S,margin=m,step=step,budget_histogram=dict(Counter(map(int,budget))),N=str(N),K=str(K),conflict_numerator=str(num),conflict_scale=scale)
with open('R6_D_budget_results.json','w') as f:json.dump(res,f,indent=2)
print({k:v for k,v in res.items() if k not in ('N','K','conflict_numerator')},flush=True)
