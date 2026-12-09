import itertools as it, math, json
from collections import Counter
import numpy as np
import mpmath as mp
out={}
# G1: a fully enumerated toy R2 contract, not full BF16 domain.
def bf(x):
    a=np.asarray(x,dtype=np.float32); u=a.view(np.uint32); return ((u+np.uint32(0x7fff)+((u>>16)&1))>>16).astype(np.uint16)
def sig(hist,qs,app):
    k=np.array([a for a,b in hist]); v=np.array([b for a,b in hist]); s=[]
    for q in qs:
        w=np.exp(q*k); D=w.sum(); N=w@v
        s.append(N/D)
        for a,b in app:
            z=math.exp(q*a);s.append((N+z*b)/(D+z))
    return tuple(bf(s).tolist())
keys=[-1,0,1]; vals=[1,1+1/128,1+2/128]; alphabet=list(it.product(keys,vals)); qs=[-1,0,1]; app=alphabet
for n in (1,2,3):
    hs=list(it.combinations_with_replacement(alphabet,n)); cs=Counter(sig(h,qs,app) for h in hs)
    ds=[h for h in hs if len({k for k,v in h})==n];dc=Counter(sig(h,qs,app) for h in ds)
    out[f'G1_toy_T{n}']={'histories':len(hs),'classes':len(cs),'max_class':max(cs.values()),'distinct_key_histories':len(ds),'distinct_key_classes':len(dc),'reciprocal_mean':len(cs)/len(hs),'collision_prob':sum(c*c for c in cs.values())/len(hs)**2}
# G2: every scalar pair in all bands is not needed: test relative exponent offsets and mantissas (exact integer units when shift >=-1).
f=np.arange(128,dtype=np.int64); x=128+f; t=255-f
inc=[2*(509-2*i) for i in range(127)]+[511]; step=sum(inc); P=np.r_[0,np.cumsum(inc[:-1])]
mins={}
for j in range(-5,6):
    # potential difference in units 512, product in units 512
    d=4*t[:,None]*(x[None,:]*(2.0**j)-x[:,None])-(j*step+P[None,:]-P[:,None]);
    if j==0: np.fill_diagonal(d,np.inf)
    mins[str(j)]=float(d.min()*512)
out['08_scalar_gap_sample']=mins
mp.mp.dps=65;T=2**20;M=29440**128;R=128*230*step;N=(M+R)//(R+1)
# lower bound for binomial(N,T) using N-T+1 and Stirling upper bound
v=65279; tt=mp.mpf(T); logfac=(tt+mp.mpf('.5'))*mp.log(tt)-tt+mp.log(2*mp.pi)/2+1/(12*tt)
B=(tt*mp.log(N-T+1)-logfac+tt*128*mp.log(v))/mp.log(2)
out['08_count']={'potential_step_per_band':step,'range_bound':R,'bits_lower_real':mp.nstr(B,50),'integer_bits_lower':int(mp.ceil(B)),'percent':float(100*B/(T*4096))}
# 09 test finite / overflow products on all 64 bits, deterministic random address pairs
rng=np.random.default_rng(20261209); A=np.float32(2.**80); b=np.float32(2.**-64); z=rng.integers(0,2,(128,64)); K=np.stack((np.where(z==0,A,b),np.where(z==0,b,A)),axis=-1).reshape(128,128).astype(np.float32);Q=-K.reshape(128,64,2)[:,:,::-1].reshape(128,128)
with np.errstate(over='ignore',invalid='ignore'):
    S=np.sum(Q[:,None,:]*K[None,:,:],axis=-1,dtype=np.float32)
out['09']={'finite_diagonal':bool(np.all(np.diag(S)==-2**23)),'negative_infinite_offdiag':bool(np.all(np.isneginf(S[~np.eye(128,dtype=bool)])))}
# 11,55 sequential rounding witnesses (normalization after summation)
L=np.float32(2**30); small=np.float32(1); seq=lambda arr: __import__('functools').reduce(lambda a,b:np.float32(a+b),arr,np.float32(0))
out['11_55']={'L,-L,1':float(seq([L,-L,small])),'L,1,-L':float(seq([L,small,-L]))}
# 15,16,18: marker reconstruction and weighted cube inverse
D=7.3; NN=-1.2; mass=2.5;y0=NN/(D+mass);y1=(NN+mass)/(D+mass)
out['16']={'D_reconstructed':mass/(y1-y0)-mass,'N_reconstructed':y0*mass/(y1-y0)}
rho=math.tanh(math.sqrt(2)); k=np.array([[1+rho,1-rho],[1-rho,1+rho]])/2
K2=np.kron(k,k); pop=np.array([1,2,3,7]); W=K2*pop[None,:]/(K2@pop)[:,None]; W_inv=np.diag(1/pop)@np.linalg.inv(K2)@np.diag(K2@pop)
out['18']={'inverse_formula_error':float(np.max(np.abs(W@W_inv-np.eye(4)))),'distance_bound':2/np.linalg.norm(W_inv,np.inf)}
# 22/24 exhaustive Boolean and 3-level tables on r=2,3; sign-query distances
for r,Lv in [(2,2),(3,2),(2,3)]:
    K=np.array([[1.]])
    for _ in range(r):K=np.kron(K,k)
    tables=np.array(list(it.product(range(Lv),repeat=2**r)),dtype=float); Y=tables@K.T; best=math.inf; edges=0
    for i in range(len(Y)-1):
        ds=np.max(np.abs(Y[i+1:]-Y[i]),axis=1);best=min(best,float(ds.min()));edges+=int(np.sum(np.isclose(ds,rho**r,atol=1e-10,rtol=0)))
    out[f'22_24_r{r}_L{Lv}']={'tables':len(Y),'min_distance_unit_spacing':best,'predicted':rho**r,'threshold_pairs':edges}
out['22_large']={str(r):{'rho_power':rho**r,'MiB':2**r*128/8/2**20} for r in [17,19,20]}
# 29-35: restricted finite suffix dictionary, exact rational arithmetic at q=0
from fractions import Fraction as F
# values close to 1, using unit 1/256. nearest-even to multiples of 2 in this binade
round_near=lambda x:round(x/2)*2
for T0 in [2,3,4,8]:
    hist=list(it.combinations_with_replacement(range(256,265,2),T0)); sums=sorted(set(map(sum,hist))); first=Counter()
    for i,a in enumerate(sums):
        for b0 in sums[i+1:]:
            for H in range(5):
                ss=range(256*H,264*H+1,2) if H else [0]
                if any(round_near(F(a+s,T0+H))!=round_near(F(b0+s,T0+H)) for s in ss):first[H]+=1;break
            else:first['>4']+=1
    out[f'29_35_toy_T{T0}']=dict(first)
# 37 random fingerprints on finite addresses; public randomness independent of query
m=1024; trials=4096; bits=6; h=rng.integers(0,1<<bits,(trials,2));out['37_hash']={'trials':trials,'false_positive_rate':float(np.mean(h[:,0]==h[:,1])),'target':2**-bits}
# 44 linear systematic volume bound sample
out['44']={str(t0):math.ceil(128-math.log2(sum(math.comb(128,i) for i in range(t0+1)))) for t0 in [1,4,8,16,32,64]}
# 48 separable transform matches dense
r=8;arr=rng.normal(size=(2,)*r); tmp=arr.copy();K=np.array([[1.]])
for j in range(r):
    K=np.kron(K,k);tmp=np.moveaxis(np.tensordot(k,tmp,axes=(1,j)),0,j)
out['48']={'max_error':float(np.max(np.abs(tmp.ravel()-K@arr.ravel()))),'T':2**r}
# 50 reduced-format exact sumset counts by enumeration
Fset={0}|{s*m*2**e for s in [-1,1] for m in range(4,8) for e in range(5)}|set(range(-3,4));sumset={0}
for n in range(1,5):
    sumset={a+b0 for a in sumset for b0 in Fset};out[f'50_toy_n{n}']={'alphabet':len(Fset),'distinct_sums':len(sumset)}
# 52 binary cube projection exact integer uniqueness at r=16
proj=np.array(list(it.product([-1,1],repeat=16)),dtype=np.int64)@(2**np.arange(16));out['52']={'unique':len(np.unique(proj)),'total':len(proj)}
with open('./B3_3_group_tests_results.json','w') as f0:json.dump(out,f0,indent=2)
print(json.dumps(out,indent=2))
