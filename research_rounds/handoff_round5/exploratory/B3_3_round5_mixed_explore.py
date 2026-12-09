import numpy as np,math
rng=np.random.default_rng(20261209); N=600000
P=np.array([(128+f)*2**(p-119) for p in range(119,128) for f in range(128)],dtype=np.int32)
# sample upper 9 positive magnitude bands; count includes both signs. smaller values approximated by zero, only evaluate c0>=512 and cap>=128.
counts=rng.binomial(128,2*len(P)/65279,N); maxn=int(counts.max()); a=np.zeros((N,maxn),dtype=np.int32)
for i in range(maxn):
 ii=np.flatnonzero(counts>i); a[ii,i]=rng.choice(P,size=len(ii))
a=np.sort(a,axis=1)[:,::-1].copy(); cs=np.cumsum(a,axis=1,dtype=np.int32)
step=128; maxL=262144; nL=maxL//step+2; best=None
for c in list(range(512,8193,256))+list(range(8704,24577,1024)):
 h=(a>c).sum(axis=1); ix=np.flatnonzero((h>=2)&(h<=8)&(h<maxn)); hh=h[ix]; total=cs[ix,hh-1]-hh*c; slack=np.minimum(a[ix,hh-1]-c,c-np.maximum(a[ix,hh],128))-256
 lo=np.maximum(0,(total-slack+step-1)//step); hi=np.minimum(nL-2,total//step); good=(lo<=hi)&(lo<nL-1)&(hi>=0)
 hh=hh[good]; lo=lo[good]; hi=hi[good]; H=[]
 for k in range(2,9):
  mask=hh==k; H.append(np.cumsum(np.bincount(lo[mask],minlength=nL)-np.bincount(hi[mask]+1,minlength=nL)) / N)
 H=np.array(H)
 # approximate optimal mixture occupancy via choosing rows with weights; solve for z in sum A*z*k/(1+z*k)=T, k=P_h/A_h (normalized). Per-row relative log family vs F^(128T)/T!
 A=np.array([2**k*math.comb(128,k) for k in range(2,9)],float)[:,None]; T=2**20
 # optimize approx log e_T weights relative to F^128 via saddlepoint
 weight=H/A; z=np.full((1,nL),float(T)/np.maximum(H.sum(axis=0),1e-100));
 for _ in range(25):
  f=z*weight; occ=f/(1+f); val=(A*occ).sum(axis=0,keepdims=True); deriv=(A*occ/(1+f)).sum(axis=0,keepdims=True); z*=np.exp(np.clip((T-val)/np.maximum(deriv,1e-100),-5,5))
 f=z*weight; obj=(A*np.log1p(f)).sum(axis=0)/T-np.log(z[0])+math.lgamma(T+1)/T
 obj[H.sum(axis=0)<.0001]=-1000
 k=int(np.argmax(obj)); item=(float(obj[k]/math.log(2)),c,k*step,H[:,k].tolist())
 if best is None or item[0]>best[0]:best=item;print('best',best,flush=True)
print('final',best)
