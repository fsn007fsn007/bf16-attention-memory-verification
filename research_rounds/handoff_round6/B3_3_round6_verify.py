import itertools as it, math, json
from collections import Counter, deque
from pathlib import Path
import numpy as np
import mpmath as mp
from scipy.optimize import differential_evolution, minimize
HERE=Path(__file__).resolve().parent
# SECOND-THRESHOLD GRAPH: exact combinatorial verification (r=2,3,4).
def A(r,k):
    return sum((-1)**(j+1)*math.comb(r,j)*2**j*math.comb(2**(r-j),k) for j in range(1,r+1) if k<=2**(r-j))
def savings(r):
    return 2*sum(A(r,k) for k in range(1,2**(r-2)))+A(r,2**(r-2))+2

def graph_check(r):
    T=2**r; full=(1<<T)-1; H=[sum(1<<x for x in range(T) if (x>>i)&1==b) for i in range(r) for b in (0,1)]
    def neighbors(s):
        a=[s^h for h in H if s&h in (0,h)]
        if s in (0,full):a.append(s^full)
        return a
    seen=set(); saving=0; comps=Counter()
    for s in range(1<<T):
        if s in seen: continue
        v=[s];seen.add(s)
        for u in v:
            for w in neighbors(u):
                if w not in seen:seen.add(w);v.append(w)
        deg=[len(neighbors(u)) for u in v];n=len(v)
        if 0 in v:
            assert n==2*r+2 and full in v and set(v)==set(H+[0,full]);saving+=2;comps['special']+=1
        elif n==1: assert deg==[0];comps['isolates']+=1
        elif n==2: assert deg==[1,1];saving+=1;comps['pairs']+=1
        elif n==4 and deg==[2]*4: saving+=2;comps['four_cycles']+=1
        else:
            assert sorted(deg)==[1]*(n-1)+[n-1];saving+=1;comps['stars']+=1
    assert saving==savings(r)
    return dict(r=r,T=T,states=(1<<T)-saving,savings=saving,components=dict(comps))
graphs=[graph_check(r) for r in (2,3,4)]
# Exhaustive ternary local classification check on r=3 (6561 patterns).
H=[np.array([int((x>>i)&1==b) for x in range(8)]) for i in range(3) for b in (0,1)]
allowed={tuple([v]*4) for v in (-1,0,1)}|{tuple(s*v) for s in (-1,1) for v in (np.array([1,1,0,0]),np.array([0,0,1,1]),np.array([1,0,1,0]),np.array([0,1,0,1]))}
allowed3={tuple([v]*8) for v in (-1,0,1)}|{tuple(s*v) for s in (-1,1) for v in H}
faces=[[b,b^(1<<i),b^(1<<j),b^(1<<i)^(1<<j)] for i,j in it.combinations(range(3),2) for b in range(8) if b&((1<<i)|(1<<j))==0]
for g in it.product((-1,0,1),repeat=8):
    assert (g in allowed3)==all(tuple(g[x] for x in face) in allowed for face in faces)
# THIRD distance: a finite 2D variational expression; numerical feasible lower estimates.
# Group 70 nontrivial patterns under sign, axis flips, axis swap.
patterns=set(it.product((-1,0,1),repeat=4))-allowed
perms=[]
for flip in range(4):
    for swap in (False,True):
        perms.append([(((x>>1)|((x&1)<<1)) if swap else x)^flip for x in range(4)])
orbits=[]
while patterns:
    g=min(patterns); orbit={tuple(s*g[i] for i in p) for p in perms for s in (-1,1)};patterns-=orbit;orbits.append(g)
# Positive legal BF16 values generated exactly in FP32, sorted. Search near continuous maximizers.
bf=np.arange(0x7f80,dtype=np.uint32)<<16
bf=bf.view(np.float32).astype(np.float64)
alpha=1/math.sqrt(128)
J=np.array([1,-1,-1,1])
def face_norm(g,a,b):
    p=(1+a)/2;q=(1+b)/2
    W=np.array([[p*q,p*(1-q),(1-p)*q,(1-p)*(1-q)], [p*(1-q),p*q,(1-p)*(1-q),(1-p)*q],[(1-p)*q,(1-p)*(1-q),p*q,p*(1-q)],[(1-p)*(1-q),(1-p)*q,p*(1-q),p*q]])
    return float(np.max(np.abs(W@(J*g))))
def optimize_pattern(g,r):
    g=np.asarray(g);budget=256*r;B=math.sqrt(budget)
    def cont(z):
        u,v=z; rem=budget-u*u-v*v
        if rem<0:return 0.
        return face_norm(g,math.tanh(alpha*u),math.tanh(alpha*v))*math.tanh(alpha*math.sqrt(rem/(r-2)))**(r-2)
    res=differential_evolution(lambda z:-cont(z),[(0,B),(0,B)],seed=173,popsize=12,tol=1e-10,polish=True)
    def nearby(x):
        i=np.searchsorted(bf,x);return bf[max(0,i-4):min(len(bf),i+5)]
    best=(-1,None)
    for u,v in it.product(nearby(res.x[0]),nearby(res.x[1])):
        rem=budget-u*u-v*v
        if rem<0:continue
        w=math.sqrt(rem/(r-2));i=max(0,np.searchsorted(bf,w,side='right')-1);lo=bf[i];hi=bf[i+1];m=r-2
        k=min(m,max(0,math.floor((rem-m*lo*lo)/(hi*hi-lo*lo))))
        while k>0 and u*u+v*v+k*hi*hi+(m-k)*lo*lo>budget:k-=1
        assert u*u+v*v+k*hi*hi+(m-k)*lo*lo<=budget+1e-9
        score=face_norm(g,math.tanh(alpha*u),math.tanh(alpha*v))*math.tanh(alpha*hi)**k*math.tanh(alpha*lo)**(m-k)
        if score>best[0]:best=(score,[float(u),float(v),float(lo),float(hi),k])
    return {'pattern':g.tolist(),'feasible':best[0],'query':best[1],'continuous_estimate':-float(res.fun)}
third=[]
for r in (17,19,20):
    rr=[optimize_pattern(g,r) for g in orbits]
    third.append(dict(r=r,first=math.tanh(alpha*16)**r,third_feasible_lower=min(x['feasible'] for x in rr),third_continuous_estimate=min(x['continuous_estimate'] for x in rr),patterns=rr))
# Order code: F_11 polynomial evaluations length 10, degree <=3.
coeff=np.asarray(list(it.product(range(11),repeat=4)),dtype=np.int64)
z=np.arange(10,dtype=np.int64); E=(coeff@np.stack([z**i for i in range(4)]))%11
n=len(E);assert n==14641 and len(np.unique(E,axis=0))==n
# Every nonzero difference polynomial has <=3 roots. Exhaustive verification suffices by linearity.
roots=(E==0).sum(1);assert roots[0]==10 and roots[1:].max()==3
rng=np.random.default_rng(20261209)
triplechecks=0
for _ in range(500):
    ids=rng.choice(n,3,replace=False);R=E[ids];union=np.zeros((10,11),dtype=bool)
    for k in range(3):union[np.arange(10),R[k]]=True
    selected=union[np.arange(10)[None,:],E].all(1)
    assert np.array_equal(np.flatnonzero(selected),np.sort(ids))
    for k in range(3):
        others=[i for i in range(3) if i!=k];unique=np.flatnonzero((R[k]!=R[others[0]])&(R[k]!=R[others[1]]));assert len(unique)>=4
    triplechecks+=1
# Exact score/weight witnesses in binary32 for all 3 possible tree outcomes; signs arbitrary.
L=np.float32(2**30);wt=np.float32(math.exp(-32));s=np.float32(wt*L)
assert s!=0 and np.float32(1+wt)==1 and np.float32(2+wt)==2
for sign in (-1,1):
    terms=np.array([L,-L,sign*s],dtype=np.float32)
    for k in range(3):
        i,j=[a for a in range(3) if a!=k];p=np.float32(np.float32(terms[i]+terms[j])+terms[k]);out=np.float32(p/np.float32(2));assert (out!=0)==(k==2)
# Independent BF16 round-to-nearest-even: residual remains nonzero.
def rne_bf16(x):
    bits=np.asarray(x,dtype=np.float32).view(np.uint32);return ((bits+np.uint32(0x7fff)+((bits>>16)&1))&np.uint32(0xffff0000)).view(np.float32)
assert rne_bf16(s/np.float32(2))>0
# Exact order-bit ceilings via interval Robbins bounds for factorials; all block sizes large.
mp.iv.dps=80;mp.mp.dps=100;iv=mp.iv

def logfac(n,upper):
    x=iv.mpf(n)
    return (x+iv.mpf('0.5'))*iv.log(x)-x+iv.log(2*iv.pi)/2+1/(12*x+(0 if upper else 1))

def bound(T,single):
    sizes=[n]*(T//n)+([T%n] if T%n else [])
    def endpoint(upper):
        return sum(((logfac(s//2,upper)+logfac(s-s//2,upper)) if single else logfac(s,upper))/iv.log(2)-s+s.bit_count() for s in sizes)
    lo=mp.mpf(endpoint(False).a._mpi_[0]);hi=mp.mpf(endpoint(True).b._mpi_[1]);assert mp.ceil(lo)==mp.ceil(hi)
    return int(mp.ceil(lo))
orders=[dict(T=T,groups=math.ceil(T/n),multi_marker_bits=bound(T,False),single_marker_bits=bound(T,True)) for T in (2**17,2**19,2**20)]
out=dict(second_graph=graphs,third_pattern_orbits=len(orbits),third=third,order=dict(labels=n,polynomial_roots_max=int(roots[1:].max()),triple_selection_checks=triplechecks,small_weight=float(wt),small_numerator=float(s),bf16_visible_residual=float(rne_bf16(s/np.float32(2))),rows=orders))
(HERE/'B3_3_round6_results.json').write_text(json.dumps(out,indent=2));print(json.dumps({k:v for k,v in out.items() if k!='third'},indent=2));print([(x['r'],x['third_feasible_lower'],x['third_continuous_estimate']) for x in third])
