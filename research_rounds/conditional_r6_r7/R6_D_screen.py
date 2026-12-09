import numpy as np, math, itertools
rng=np.random.default_rng(60206); N=600000; samples=[]
for _ in range(N//20000):
 c=rng.integers(0,65279,(20000,128),dtype=np.int32); c=np.where(c<=32639,c,c-32639); e,m=c//128,c%128
 v=np.ldexp((128+m).astype(np.float64),e-246); v[e==0]=0
 top=np.partition(v,-16,axis=1)[:,-16:];samples.append(np.sort(top,axis=1)[:,::-1])
x=np.concatenate(samples); T=2**20
rows=[]
for h in (3,4,5,6):
 A=2**h*math.comb(128,h); a0=T/A
 s=x[:,:h].sum(1); prev=s-x[:,h-1]; b=s-x[:,0]/256
 for S in range(55000,145001,4000):
  cap=S-256-prev; ok=(cap>=1)&(b>=S-255)
  for L in (0,1,2,3,4,6,8):
   ok2=ok&(x[:,h+L]<=cap); f=ok2.mean()
   if f<.025:continue
   y=x[ok2,:h+L]; cap2=cap[ok2]; bs=np.sort(b[ok2]); co=0
   for ids in itertools.combinations(range(h+L),h):
    if ids==tuple(range(h)):continue
    # All selected coordinates must be active. Exact sign/address symmetries.
    active=y[:,ids[-1]]>cap2
    if not active.any():continue
    q=y[active][:,ids]; score=q.sum(1)-q.min(1)/256
    co+=np.searchsorted(bs,score,side='right').sum()/len(bs)**2
   a=a0*(1+2*co)
   if a>=1:continue
   dl=(1+(1-a)*math.log1p(-a)/a)/math.log(2)
   rows.append((-math.log2(f)+dl,h,L,S,f,co,a))
for r in sorted(rows)[:25]: print(r)
for h in (3,4,5,6):
 r=[v for v in rows if v[1]==h];print('BEST',h,min(r) if r else None)
