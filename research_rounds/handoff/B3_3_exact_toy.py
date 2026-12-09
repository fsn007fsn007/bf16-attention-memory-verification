import itertools as it, json, math
from collections import Counter,defaultdict
from fractions import Fraction as F
import mpmath as mp
mp.mp.dps=90
# exact tie certificate: exponents are integers, so linear combination of exp(j)
# with rational coefficients vanishes iff every coefficient is zero (e transcendental).
keys=[-1,0,1]; vals=[128,129,130]; A=list(it.product(keys,vals)); qs=keys

def answer(h,q):
    grouped=defaultdict(lambda:[0,0])
    for k,v in h:
        grouped[q*k][0]+=v;grouped[q*k][1]+=1
    N=sum(mp.mpf(n)*mp.exp(s) for s,(n,d) in grouped.items());D=sum(mp.mpf(d)*mp.exp(s) for s,(n,d) in grouped.items()); x=N/D
    for j in [128,129]:
        # Compare with half-integer boundary in units 1/128.
        if all(2*n==(2*j+1)*d for n,d in grouped.values()):return j if j%2==0 else j+1
        margin=x-(mp.mpf(j)+mp.mpf('.5'))
        assert abs(margin)>mp.mpf('1e-70')
        if margin<0:return j
    return 130

def sig(h):return tuple(answer(h+suffix,q) for q in qs for suffix in [()]+[(a,) for a in A])
out={}
for n in [1,2,3]:
    hs=list(it.combinations_with_replacement(A,n));s=Counter(map(sig,hs));ds=[h for h in hs if len({k for k,v in h})==n];d=Counter(map(sig,ds));out[str(n)]={'histories':len(hs),'classes':len(s),'distinct_keys_histories':len(ds),'distinct_keys_classes':len(d),'max_class':max(s.values())}
# fixed q=0 restricted value family; exact rational rounding and explicit horizon witnesses
rounder=lambda x:round(x/2)*2
T=8; hist=list(it.combinations_with_replacement(range(256,265,2),T)); by={}
for h in hist:by.setdefault(sum(h),h)
found={}
for a,b in it.combinations(sorted(by),2):
    for H in range(5):
        for ss in it.combinations_with_replacement(range(256,265,2),H):
            y1,y2=rounder(F(a+sum(ss),T+H)),rounder(F(b+sum(ss),T+H))
            if y1!=y2:break
        else:continue
        if H in [2,3] and H not in found:found[H]={'history_a':by[a],'history_b':by[b],'suffix':ss,'outputs':[y1,y2],'units':'1/256'}
        break
    if len(found)==2:break
out['horizon_witnesses']=found
print(out)
with open('./B3_3_exact_toy_results.json','w') as f:json.dump(out,f,indent=2)
