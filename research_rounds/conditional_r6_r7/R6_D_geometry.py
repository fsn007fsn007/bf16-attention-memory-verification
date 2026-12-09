#!/usr/bin/env python3
"""Exact BF16 key cardinality, conservative grid only for conflict scores.
Conditional certificate; requires numpy and R6_C_refined.py.
"""
import argparse,bisect,json,math,time
from collections import defaultdict
from fractions import Fraction as Q
import numpy as np
from R6_C_refined import certify,F,A,T,n,coldpoly
U=1<<245
POS=[]
for code in range(1,32640):
 e,m=divmod(code,128); POS.append((128+m)<<(e-1) if e else m)
assert len(POS)*2+1==F and POS[-1]==65280*U
HOT=np.array([v//U for v in POS if v>=256*U],dtype=np.int64)
assert all(v%U==0 for v in POS if v>=256*U)

def groups_exact(S,L,m,adaptive=False,trim=0,budgets=None):
 hist=defaultdict(int); groups=[]
 for z0 in HOT:
  z=int(z0)
  if z<=m:continue
  vals=HOT[HOT>=z]; i,j=np.triu_indices(len(vals)); a,b=vals[j],vals[i]; s=a+b
  sel=((256*(s+z)-a>=256*(S-m+1)) if adaptive else (s>=S-z))&(s<=S-m-1); a,b,s=a[sel],b[sel],s[sel]
  if not len(s):continue
  order=np.argsort(s); a,b,s=a[order],b[order],s[order]; split=np.r_[0,np.flatnonzero(np.diff(s))+1,len(s)]
  for lo,hi in zip(split[:-1],split[1:]):
   ss=int(s[lo]); cap=S-m-ss; assert 1<=cap<z
   aa,bb=a[lo:hi].copy(),b[lo:hi].copy(); hw=8*np.where(aa==z,1,np.where((aa==bb)|(bb==z),3,6)); H=int(hw.sum())
   ci=bisect.bisect_right(POS,cap*U); wi=max(ci,bisect.bisect_left(POS,(z-trim)*U)); C=1+2*ci; W=2*(wi-ci); assert W>=0
   ell=L if budgets is None else budgets[(z,ss)]; hist[ss+z]+=H*coldpoly(C,W,n,ell); groups.append((z,ss,cap,aa,bb,hw,H,C,W,ci,wi))
 return hist,groups

def count_conflict(hist,groups,step,L,tight=False,budgets=None):
 K=sum(hist.values()); scale=2**24; fq=[]; cur=0; keys=sorted(hist); it=0
 # Exact target sum; competitor score bounded above by upward rounding.
 for idx in range(math.ceil(3*65280/step)+5):
  while it<len(keys) and keys[it]<=idx*step+255:cur+=hist[keys[it]];it+=1
  fq.append((cur*scale+K-1)//K)
 assert cur==K
 if tight:
  # Exact target minimum over base query and its three inward neighbors:
  # b=(s+z)-a/256. Hot values are exact integers, so 256*b is integral.
  bh=defaultdict(int)
  for z,s,cap,a,b,hw,H,C,W,ci,wi in groups:
   ell=L if budgets is None else budgets[(z,s)]; mass=coldpoly(C,W,n,ell); idx=(256*(s+z)-a+256*step-1)//(256*step)
   for j in np.unique(idx):bh[int(j)]+=int(hw[idx==j].sum())*mass
  assert sum(bh.values())==K
  fq=[];cur=0
  for j in range(math.ceil(3*65280/step)+5):
   cur+=bh[j];fq.append((cur*scale+K-1)//K)
  assert cur==K
 fq=np.asarray(fq,dtype=np.int64); warm_idx=np.array([(v+step*U-1)//(step*U) for v in POS],dtype=np.int64); num=0
 warm_atten=np.array([(255*v+256*step*U-1)//(256*step*U) for v in POS],dtype=np.int64)
 for z,s,cap,a,b,hw,H,C,W,ci,wi in groups:
  ell=L if budgets is None else budgets[(z,s)]
  if not W:continue
  widx=warm_idx[ci:wi]; start=int(widx[0]); w=2*np.bincount(widx-start); assert int(w.sum())==W
  wr=np.array([1],dtype=np.int64)
  for r in range(1,min(ell,3)+1):
   assert 3*W**r*scale<2**63
   wr=np.convolve(wr,w)
   hot=np.r_[np.full(len(a),s,dtype=np.int64),a+z,b+z] if r==1 else np.r_[a,b,np.full(len(a),z,dtype=np.int64)] if r==2 else np.array([0],dtype=np.int64)
   if r==1:
    wa=warm_atten[ci:wi]; base=int(wa[0]); weights=2*np.bincount(wa-base); shift=0
   else:
    base=r*start; weights=wr; shift=cap//(256*step)
   idx=(hot+step-1)//step+base-shift; low,high=int(idx.min()),int(idx.max()); assert high+len(weights)<=len(fq)
   lookup=np.correlate(fq[low:high+len(weights)],weights,mode='valid')[idx-low]
   if r<=2:
    assert 48*3*len(a)*W**r*scale<2**63
    hc=int(np.dot(hw,lookup.reshape(3,-1).sum(axis=0)))
   else:hc=H*int(lookup[0])
   assert hc>=0
   num+=hc*math.comb(n,r)*coldpoly(C,W,n-r,ell-r)
 return K,num,scale

def run(S,steps,L,m,out,tight=True,adaptive=False,trim=0):
 t0=time.monotonic(); hist,groups=groups_exact(S,L,m,adaptive,trim); K=sum(hist.values()); N=math.comb(128,3)*K
 print('EXACT MASS',len(groups),float(Q(N,F**128)),'seconds',time.monotonic()-t0,flush=True); results=[]
 for step in steps:
  t1=time.monotonic(); K,num,scale=count_conflict(hist,groups,step,L,tight); res=certify(N,K,num,scale) if Q(T,A)*(1+2*Q(num,K*scale))+Q(T,N)<Q(9999999999,10000000000) else {"bits":None,"cross_approx":float(Q(num,K*scale)),"F_approx":float(Q(N,F**128))}
  res.update(threshold=S,margin=m,warm=L,score_step=step,tight_target=tight,adaptive=adaptive,trim=trim,groups=len(groups),N=str(N),K=str(K),conflict_numerator=str(num),conflict_scale=scale,seconds=round(time.monotonic()-t1,3));results.append(res)
  with open(out,'w') as f:json.dump(results,f,indent=2)
  print({k:v for k,v in res.items() if k not in ('N','K','conflict_numerator')},flush=True)
 return results
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--steps',nargs='+',type=int,default=[64]);p.add_argument('--threshold',type=int,default=80896);p.add_argument('--margin',type=int,default=256);p.add_argument('--warm',type=int,default=3);p.add_argument('--adaptive',action='store_true');p.add_argument('--trim',type=int,default=0);p.add_argument('--out',required=True);a=p.parse_args();run(a.threshold,a.steps,a.warm,a.margin,a.out,True,a.adaptive,a.trim)
