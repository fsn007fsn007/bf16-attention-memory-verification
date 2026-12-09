import numpy as np, math, itertools, json
from pathlib import Path
from R6_D_geometry import POS,U
from scipy.optimize import brentq
rng=np.random.default_rng(60210); NS=1000000; M=14; T=2**20; B=79360-256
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
for h in (4,):
 prev=x[:,:h-1].sum(1); total=prev+x[:,h-1]; b=total-x[:,0]/256
 for s in ([83456] if h==4 else [91648]):
  cap=s-256-prev
  # Match the exact conservative 64u family, not the original larger family.
  w=64; posbin=np.array([(v+w*U-1)//(w*U) for v in POS]); losses=np.zeros(1021,dtype=int); minval=np.zeros(1021)
  for j in np.unique(posbin):
   j=int(j); v=POS[int(np.searchsorted(posbin,j))]; minval[j]=v/U; losses[j]=(j*w*U-v+U-1)//U
  losses=np.maximum.accumulate(losses[::-1])[::-1]
  top=np.ceil(x[:,:h]/w).astype(int); z=top[:,3]; sup=top[:,:3].sum(1)*w; cap=s-256-sup
  b=top.sum(1)*w-4*losses[z]-255
  eligible=(sup<B)&(cap>=1)&(b>=s-255)&(cap<minval[z])&(x[:,4]<minval[z])
  for L in ([4] if h==4 else [6]):
   keep=eligible&(x[:,h+L]<=cap); nn=keep.sum(); f=nn/NS
   if nn<80:continue
   yy=x[keep]; bb=target(b[keep]); p43=float(bb@H[h]);
   warm=(yy[:,h:] > cap[keep,None]).sum(1); Ah=2**h*math.comb(128,h)
   ah=T/Ah*(1+2*np.mean([math.comb(h+int(l),h)-1 for l in warm]))
   exact=json.loads(Path(__file__).with_name('R6_E_exact_mass.json').read_text())[-1]; print('grid sample f',f,'exact f',exact['F_exact'],'sample ah',ah,'exact ah',exact['ah_upper'],flush=True); f=exact['F_exact']; ah=exact['ah_upper']
   # Cross target CDF comes from exact counted histogram (rather than the sample).
   hist=np.zeros(size); K=int(exact['K'])
   for key,mass in exact['hist']:hist[math.ceil(key/step)]+=int(mass)/K
   bb=np.cumsum(hist); p43=float(bb@H[h])
   q=f3exact/(f3exact+f); base_loss=-math.log2(f3exact)+dl(a3)
   def mixed_loss(p):
    a=q*q*a3+(1-q)**2*ah+2*q*(1-q)*T*p
    return -math.log2(f3exact+f)+dl(a)
   p_limit=brentq(lambda p:mixed_loss(p)-base_loss,0,1.5e-6,xtol=1e-15)
   print('p_limit',p_limit,'p_estimate',p43,flush=True)
   for w3 in (1,):
    for wh in (1,):
     tested+=1; N3=f3exact*w3; Nh=f*wh; F=N3+Nh; q=N3/F
     a=q*q*a3+(1-q)**2*ah+2*q*(1-q)*T*p43
     loss=-math.log2(F)+dl(a)
     if math.isfinite(loss):rows.append(dict(loss=loss,h=h,S=s,L=L,f=f,nn=int(nn),p43=p43,ah=ah,w3=w3,wh=wh,a=a))
rows.sort(key=lambda r:r['loss']); base_loss=-math.log2(f3exact)+dl(a3)
print('base loss',base_loss,'tested',tested,'finite',len(rows),flush=True)
for r in rows[:8]:print(r,flush=True)
for h in (4,5):print('best h',h,next((r for r in rows if r['h']==h),None),flush=True)
Path(__file__).with_name('R6_E_grid_validation_results.json').write_text(json.dumps({'status':'exact gridded mass and within-stratum bound; cross probability empirical, not a certificate','seed':60210,'samples':NS,'tested':tested,'finite':len(rows),'base_loss':base_loss,'base_sample_f':f3,'rows':rows[:100]},indent=2))
