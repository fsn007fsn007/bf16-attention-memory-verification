from fractions import Fraction as F
import math,json
import numpy as np
# Exact BF16 integers in units of 2^-133, including unique zero.
P=[(i if e==0 else (128+i)<<(e-1)) for e in range(255) for i in range(128)]
S=set(P)|{-x for x in P}; f=len(S); M=P[-1]; T=2**20
assert f==65279

def legal(x):
    x=F(x)*2**133
    return x.denominator==1 and x.numerator in S
# Each record is (key, value). q=(256,256*(threshold-4),0).
u=F(1,128); b=1+u/2
fixed=[((8,0,z),F(1)) for z in (-1,0,1)]
for x,y in [(7,0),(6,0),(0,2),(0,-2)]:
    fixed += [((x,y,-1),F(1)),((x,y,1),1+u)]
fixed += [((4,1,0),F(1))]
append=((8,0,0),1+2*u)
A=[F(k,64) for k in range(128,256)]+[F(k,32) for k in range(128,193)]
assert len(A)==193 and all(legal(a) for a in A)
assert all(legal(x) for k,v in fixed+[append] for x in (*k,v))
def groups(a,t):
    q=(256,256*(t-4),0)
    assert all(legal(x) for x in q)
    rows=fixed+[((a,0,0),1+u),append]
    g={}
    for k,v in rows:
        score=sum(F(x)*y for x,y in zip(k,q))
        g[score]=g.get(score,F(0))+(v-b)
    return {k:v for k,v in g.items() if v}
# Check exact exponential polynomial identity (no floating exponent evaluation).
comparisons=0
for a in A:
    for t in A:
        g=groups(a,t)
        want={} if a==t else {256*a:u/2,256*t:-u/2}
        assert g==want
        # all nonzero scores <=1536; top score 2048; positive alpha.
        assert all(s<=1536 for s in g)
        comparisons+=1
# Binary search uses the exact sign of the two surviving exponentials.
max_probes=0
for a in A:
    lo,hi=0,len(A)-1; probes=0
    while lo<hi:
        mid=(lo+hi)//2; probes+=1
        if a>A[mid]: lo=mid+1
        else: hi=mid
    assert A[lo]==a
    max_probes=max(max_probes,probes)
# Anchor boxes: for each signed coordinate, >=2 keys with signed x_i >= M/2
# and every other coordinate <= M/(4*127). Such keys beat every L1<M/4
# key for the max-absolute-coordinate direction of any nonzero q.
n=sum(2*x>=M for x in P)
C=2*sum(4*127*x<=M for x in P)-1
p=F(n,f)*F(C,f)**127
assert F(2068,10**8)<=p<=F(2069,10**8)
# (1-p)^(T-1) <= exp(-p*(T-1)) <= (1+p*(T-1)/256)^(-256)
plo=F(2068,10**8); phi=F(2069,10**8)
fail=256*(1+T*phi)/(1+plo*(T-1)/256)**256
assert fail<F(6,10**6)
# Exact lower bound on P(L1<M/4) by conditioning all coords <= a cutoff.
idx=(64551-1)//2; C2=2*idx+1
mean=F(128*2*sum(P[:idx+1]),C2*M)
interior_lower=F(C2,f)**128*(1-4*mean)
assert interior_lower>F(137,1000)
# Fixed-midpoint pair cost: (v+w)/2=b. Exact BF16 enumeration.
target=int(2*b*2**133)
pairs=sum(target-x in S for x in S)
# Monte Carlo for typical key L1 radius only; independent uniform BF16 ids.
rng=np.random.default_rng(7001); vv=np.array([float(F(x,M)) for x in P]); count=0; N=1_000_000
for _ in range(N//10000):
    ids=rng.integers(0,f,size=(10000,128),dtype=np.int32)
    count+=int((vv[np.abs(ids-(len(P)-1))].sum(axis=1)<.25).sum())
r={'alphabet':f,'history_rows':len(fixed)+1,'hidden_candidates':len(A),'exact_group_identity_comparisons':comparisons,'max_binary_search_probes':max_probes,'axis_count':n,'cold_count':C,'axis_probability':float(p),'axis_union_failure_rational_upper':float(fail),'interior_mass_rigorous_lower':float(interior_lower),'uniform_sample_size':N,'uniform_sample_interior_count':count,'uniform_sample_interior_fraction':count/N,'fixed_midpoint_ordered_pairs':pairs,'fixed_midpoint_pair_probability':pairs/f**2,'fixed_midpoint_bits_lost_per_paired_row':math.log2(f**2/pairs)/2}
print(json.dumps(r,indent=2));open('./R7_midpoint_results.json','w').write(json.dumps(r,indent=2)+'\n')
