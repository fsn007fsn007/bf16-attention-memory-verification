from pathlib import Path
HERE = Path(__file__).resolve().parent
import math, itertools, json
import numpy as np
import mpmath as mp
from scipy.optimize import minimize_scalar
mp.mp.dps=90
mp.iv.dps=80
out={}
def cert_log(N,T,full,restricted):
    # Robbins with binomial enclosure: exact integer parameters, interval arithmetic
    iv=mp.iv; n=iv.mpf(T); ln2=iv.log(2)
    common=(n+iv.mpf('0.5'))*iv.log(n)-n+iv.log(2*iv.pi)/2
    m=T-1; NN=iv.mpf(N); rr=iv.mpf(m)/NN
    sums=[m*(m+1)//2,m*(m+1)*(2*m+1)//6,(m*(m+1)//2)**2]
    corr=sum(iv.mpf(v)/(k*NN**k) for k,v in enumerate(sums,1))
    rem=n*rr**4/(4*(1-rr))
    num=n*iv.log(N)-corr-common+n*(full*iv.log(65279)+restricted*iv.log(65277))
    l=(num-rem-1/(12*n))/ln2
    u=(num-1/(12*n+1))/ln2
    lo=mp.mpf(l.a._mpi_[0]); hi=mp.mpf(u.b._mpi_[1]);
    assert mp.ceil(lo)==mp.ceil(hi),(lo,hi)
    return {'bits':int(mp.ceil(lo)),'log2_lower':mp.nstr(lo,35),'log2_upper':mp.nstr(hi,35),'percent':float(100*mp.ceil(lo)/(4096*T))}
for bands,dim,full,res,label in [(233,128,128,0,'R3_233'),(231,4,251,1,'R2_4D_unscaled'),(227,4,251,1,'R2_4D_scaled')]:
    D=dim*bands*97793+1; N=((128*bands)**dim+D-1)//D
    print(label,'address count',N)
    out[label]={'bands':bands,'address_count':str(N),'rows':[]}
    for T in [2**17,2**19,2**20]:
        row={'T':T,**cert_log(N,T,full,res)};out[label]['rows'].append(row);print(row)
# sharp second threshold for Boolean values on full legal ball (continuous upper and a legal lower).
# for a=1,b=16, alpha=1/sqrt(128): scale q_i directly. enumerate special BF16 magnitudes in [0,b*sqrt(r)].
F=np.array([np.float32(2.**(e-127)*(1+f/128)) if e else np.float32(f*2.**-133) for e in range(255) for f in range(128)],np.float64)
for r in [2,3,17,19,20]:
    alpha=1/math.sqrt(128);b=16.;Q=b*math.sqrt(r);rho=math.tanh(alpha*b)
    def fn(s):
        o=math.sqrt(max(0,(Q*Q-s*s)/(r-1)))
        return (1+math.tanh(alpha*s))/2*math.tanh(alpha*o)**(r-1)
    opt=minimize_scalar(lambda s:-fn(s),bounds=(0,Q),method='bounded',options={'xatol':1e-12})
    s=F[F<=Q]; o=np.sqrt(np.maximum(0,(Q*Q-s*s)/(r-1))); bidx=np.searchsorted(F,o,side='right')-1
    # feasible equal other amplitudes, plus greedy next BF16 level for as many others as budget allows
    low=F[bidx];high=F[np.minimum(bidx+1,len(F)-1)]; room=np.maximum(0,Q*Q-s*s-(r-1)*low*low)
    diff=high*high-low*low
    m=np.minimum(r-1,np.floor(np.divide(room,diff,out=np.zeros_like(room),where=diff>0))).astype(int)
    # guard floating arithmetic, then confirm dyadic squared budget exactly via Python ratios
    ok=s*s+(r-1-m)*low*low+m*high*high<=Q*Q+1e-9
    val=(1+np.tanh(alpha*s))/2 * np.tanh(alpha*low)**(r-1-m)*np.tanh(alpha*high)**m
    val[~ok]=-1
    idx=int(np.argmax(val)); from fractions import Fraction as Fr
    ss,lo,hi=map(lambda x:Fr(float(x)),[s[idx],low[idx],high[idx]])
    assert ss**2+(r-1-int(m[idx]))*lo**2+int(m[idx])*hi**2<=int(b*b*r)
    out.setdefault('cube_second',[]).append({'r':r,'epsilon_first':rho**r,'epsilon_second_lower_legal':float(val[idx]),'epsilon_second_upper_continuous_numerical':-opt.fun,'special_q':float(ss),'others_low':float(lo),'others_high':float(hi),'high_count':int(m[idx])})
    print('cube',out['cube_second'][-1])
# brute check anisotropic sign-grid second distance using all ternary differences for r<=3
for r in [1,2,3]:
    rh=np.linspace(.55,.85,r)
    W=np.array([[1.]])
    for p in rh: W=np.kron(W,np.array([[1+p,1-p],[1-p,1+p]])/2)
    n=2**r; chi=np.array([(-1)**i.bit_count() for i in range(n)])
    diffs=np.array(list(itertools.product([-1,0,1],repeat=n)),np.int8)
    keep=(np.any(diffs!=0,1)&np.any(diffs!=chi,1)&np.any(diffs!=-chi,1))
    vals=np.max(np.abs(diffs[keep]@W.T),axis=1)
    # nonconstant g may boundary in any direction: min over axes of threshold, attained masked parity
    want=min((1+p)/2*np.prod(np.delete(rh,i)) for i,p in enumerate(rh))
    assert abs(vals.min()-want)<1e-12
out['cube_smoke']='all ternary differences for r=1,2,3 anisotropic sign grids'
with open(str(HERE / 'B3_3_round2_additional_results.json'),'w') as f:json.dump(out,f,indent=2)
