import numpy as np, math, itertools, json
from pathlib import Path
rng=np.random.default_rng(60209); NS=400000; M=14; T=2**20; B=79360-256
xs=[]
for i in range(0,NS,10000):
 c=rng.integers(0,65279,(min(10000,NS-i),128),dtype=np.int32); c=np.where(c<=32639,c,c-32639); e,m=c//128,c%128
 v=np.ldexp((128+m).astype(np.float64),e-246); v[e==0]=np.ldexp(m[e==0].astype(float),-245)
 xs.append(np.sort(np.partition(v,-M,axis=1)[:,-M:],axis=1)[:,::-1])
x=np.concatenate(xs); del xs
mp={(z,s):l for z,s,l in json.loads(Path(__file__).with_name('R6_D_budget_map.json').read_text())}
cap=B-x[:,:2].sum(1); b3=x[:,:3].sum(1)-x[:,0]/256
sel=(cap>=1)&(x[:,2]>256)&(x[:,2]>x[:,3])&(b3>=B+1)
idx=np.flatnonzero(sel); budget=np.array([mp.get((int(x[i,2]),int(x[i,:2].sum())), -1) for i in idx]); assert (budget>=0).all()
idx=idx[x[idx,3+budget]<=cap[idx]]; y3=x[idx]; f3=len(idx)/NS
print('base sample',len(idx),f3,flush=True)
# Given top p magnitudes, enumerate all subsets of matched signed top-p
# coordinates. Bound remaining contributions by (p+1)th magnitude.
# This is a conservative score envelope on an EMPIRICAL distribution only.
step=64; size=math.ceil(5*65280/step)+5
def chist(y,h,p=12):
 A=2**h*math.comb(128,h); floor=y[:,p]; out=np.zeros(size)
 for r in range(h+1):
  n=sum(math.comb(p-r,l)*math.comb(128-p,h-r-l)*2**(h-r-l) for l in range(min(p-r,h-r)+1))
  if not n:continue
  c=np.zeros(size,dtype=np.int64)
  for ids in itertools.combinations(range(p),r):
   a=y[:,ids].sum(1)+(h-r)*floor if r<h else y[:,ids].sum(1)-y[:,ids[-1]]/256
   bins=np.ceil((a+1)/step).astype(int); c+=np.bincount(bins,minlength=size)
  out+=c*(n/A/len(y))
 assert abs(out.sum()-1)<1e-9
 return out
def target(b):
 bins=np.ceil(b/step).astype(int); return np.cumsum(np.bincount(bins,minlength=size))/len(b)
def dl(a):return (1+(1-a)*math.log1p(-a)/a)/math.log(2) if 0<a<1 else (0 if a==0 else math.inf)
base=json.loads(Path(__file__).with_name('R6_D_budget_results.json').read_text()); f3exact=base['F_approx']; a3=base['a_approx'];
H={h:chist(y3,h) for h in (4,5)}
print('cross hist ready',flush=True)
rows=[]; tested=0
for h in (4,5):
 prev=x[:,:h-1].sum(1); total=prev+x[:,h-1]; b=total-x[:,0]/256
 for s in range(79360,145001,4096):
  cap=s-256-prev
  eligible=(x[:,:3].sum(1)<B)&(cap>=1)&(x[:,h-1]>x[:,h])&(b>=s-255)
  for L in (0,1,2,3,4,6):
   keep=eligible&(x[:,h+L]<=cap); nn=keep.sum(); f=nn/NS
   if nn<80:continue
   yy=x[keep]; bb=target(b[keep]); p43=float(bb@H[h]);
   warm=(yy[:,h:] > cap[keep,None]).sum(1); Ah=2**h*math.comb(128,h)
   ah=T/Ah*(1+2*np.mean([math.comb(h+int(l),h)-1 for l in warm]))
   for w3 in (0.25,0.5,0.75,1):
    for wh in (.125,.25,.5,1):
     tested+=1; N3=f3exact*w3; Nh=f*wh; F=N3+Nh; q=N3/F
     a=q*q*a3+(1-q)**2*ah+2*q*(1-q)*T*p43
     loss=-math.log2(F)+dl(a)
     if math.isfinite(loss):rows.append(dict(loss=loss,h=h,S=s,L=L,f=f,nn=int(nn),p43=p43,ah=ah,w3=w3,wh=wh,a=a))
rows.sort(key=lambda r:r['loss']); base_loss=-math.log2(f3exact)+dl(a3)
print('base loss',base_loss,'tested',tested,'finite',len(rows),flush=True)
for r in rows[:8]:print(r,flush=True)
for h in (4,5):print('best h',h,next((r for r in rows if r['h']==h),None),flush=True)
Path(__file__).with_name('R6_E_mixed_results.json').write_text(json.dumps({'status':'empirical screen, not a certificate','seed':60209,'samples':NS,'tested':tested,'finite':len(rows),'base_loss':base_loss,'base_sample_f':f3,'rows':rows[:100]},indent=2))
