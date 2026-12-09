#!/usr/bin/env python3
"""Exact cardinality of conservative gridded 4-hot strata; no statistical mass estimates.
All magnitudes are BF16 alphabet integers in units of delta=2^-133.
The upper-bin index determines a strict hot/cold separation. Conservative lower
bounds on the hot sum enforce the perturbed-query score margin. Does not certify
cross-stratum conflict probabilities."""
import math,json,bisect
from collections import defaultdict
from fractions import Fraction as Q
import numpy as np
from R6_D_geometry import POS,U,F
from R6_C_refined import coldpoly
B3=79104; S=83456; B4=S-256; h=4; n=124; L=4; A=2**h*math.comb(128,h)
def count(step):
    # bin i = ceil(magnitude / step / U), use i*step as upper and
    # actual minimum in the bin as lower. Use a uniform maximum loss
    # across the four hot coordinates to maintain exact integer convolutions.
    idx=np.array([(v+step*U-1)//(step*U) for v in POS],dtype=np.int64)
    cnt=np.bincount(idx); m=len(cnt)-1
    # Use max discrepancy of each bin. For all bins >= z use worst loss.
    losses=np.zeros(m+1,dtype=np.int64)
    for i in np.flatnonzero(cnt):
        start=int(np.searchsorted(idx,i)); v=POS[start]
        losses[i]=int((int(i)*step*U-v+U-1)//U)
    loss=np.maximum.accumulate(losses[::-1])[::-1]
    # Positive ordered four-tuples, with min upper-bin exactly z.
    # Number of ordered tuples with j occurrences of z and other entries > z.
    K=0; degree_sum=0; hist=defaultdict(int); groups=0
    for z in range(1,m+1):
        cz=int(cnt[z]);
        if not cz: continue
        high=cnt.copy(); high[:z+1]=0
        powers=[np.array([1],dtype=np.int64),high,np.convolve(high,high),None]
        powers[3]=np.convolve(powers[2],high)
        # top3 sum upper bin s = total-z, since one min is removed
        mass_by_s=np.zeros(3*m+1,dtype=np.int64)
        for j in range(1,5):
            p=powers[4-j]; shift=(j-1)*z
            v=math.comb(4,j)*cz**j
            mass_by_s[shift:shift+len(p)]+=p*v
        for s in np.flatnonzero(mass_by_s):
            s=int(s); sup=s*step; cap=B4-sup
            # Actual top-three sum <= upper bound, and min perturbed
            # score >= (s+z)*step-4*loss[z]-255 >= S-255.
            if not (sup<B3 and cap>=1 and (s+z)*step-4*int(loss[z])>=S):continue
            # All cold values strictly below the actual minimum hot magnitude.
            start=int(np.searchsorted(idx,z)); zmin=POS[start]
            if cap*U>=zmin:continue
            C=1+2*bisect.bisect_right(POS,cap*U)
            W=2*bisect.bisect_left(POS,zmin)-C+1
            assert W>=0
            hot=int(mass_by_s[s])*16
            masses=[math.comb(n,l)*W**l*C**(n-l) for l in range(L+1)]
            mass=hot*sum(masses); K+=mass; groups+=1
            degree_sum+=hot*sum(v*(math.comb(h+l,h)-1) for l,v in enumerate(masses))
            hist[(s+z)*step-4*int(loss[z])-255]+=mass
    N=math.comb(128,4)*K
    # same signed address forms a clique; other conflicts upper bounded by
    # all h-subsets of active coords, excluding original hot support.
    ah=Q(2**20,A)*(1+2*Q(degree_sum,K))
    return {'step':step,'groups':groups,'N':str(N),'K':str(K),'F_exact':float(Q(N,F**128)),'ah_upper':float(ah),'ah_rational':str(ah),'hist':[[k,str(v)] for k,v in sorted(hist.items())]}
if __name__=='__main__':
    results=[]
    for step in (512,256,128,64):
        r=count(step); results.append(r);print({k:v for k,v in r.items() if k not in ('N','K','hist','ah_rational')},flush=True)
    with open(__import__('pathlib').Path(__file__).with_name('R6_E_exact_mass.json'),'w') as f:json.dump(results,f,indent=2)
