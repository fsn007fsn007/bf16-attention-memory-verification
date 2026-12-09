import numpy as np,math
P=np.array([(128+f)*2**(p-119) for p in range(119,128) for f in range(128)],dtype=np.int64)
M=int(P[-1]); F=65279; A=3*8*math.comb(128,3); T=2**20
X,Y=np.meshgrid(P,P,indexing='ij'); mask=X>=Y; X=X[mask]; Y=Y[mask]; xy=X+Y; Yidx=np.searchsorted(P,Y); eq=X==Y;base=31487
logs=125*np.log2(2*(base+np.arange(len(P)+1))+1)
addr=(math.lgamma(A+1)-math.lgamma(T+1)-math.lgamma(A-T+1))/math.log(2)/T
best=(-1,None)
# integer q weights in units 1/128; use exact BF16 weights [1/4,4]; largest downward step <=ceil(maxweight/128) units, margin conservative
for typ,w in [(t,w) for t in ['weak','strong'] for w in [32,48,64,80,96,112,120,124,126,127] ]:
 # strong means weight 128,128? use (128,w,w) with singled x and weak pair; weak means (128,128,w)
 a,b,c=(128,128,w) if typ=='weak' else (128,w,w)
 # margin scaled units: q down by 1/256 -> 0.5 scaled, M/2=32640, +128; use 32768.
 m=32768
 def ev(S):
  v0=S-a*X-b*Y
  cap=(v0-m)//c
  lo=np.searchsorted(P,(v0+c-1)//c,side='left')
  if typ=='weak': maxz=(S-m-a*X-c*Y)//b
  else: maxz=(S-m-a*Y-b*X)//c
  hi=np.minimum(Yidx,np.searchsorted(P,maxz,side='right')-1)
  nz=hi-lo+1
  valid=(cap>=128)&(nz>0)
  if not valid.any():return -1e10
  nv=nz[valid]; eqv=eq[valid];
  if typ=='weak': mult=np.where(eqv,nv,2*nv)
  else: mult=2*nv-(hi[valid]==Yidx[valid])
  rank=np.searchsorted(P,cap[valid],side='right'); v=np.log2(mult)+logs[rank]; vm=v.max();return vm+math.log2(np.exp2(v-vm).sum())+addr
 loc=(-1,None)
 for S0 in range(30000,150001,4000):
  v=ev(S0*128)
  if v>loc[0]:loc=(v,S0)
 for S0 in range(max(1000,loc[1]-4000),loc[1]+4001,256):
  v=ev(S0*128)
  if v>loc[0]:loc=(v,S0)
 print(typ,w,loc,flush=True)
 if loc[0]>best[0]:best=(loc[0],typ,w,loc[1]);print('BEST',best,flush=True)
print('FINAL',best)
