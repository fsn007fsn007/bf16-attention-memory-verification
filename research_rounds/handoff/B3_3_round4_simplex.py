from fractions import Fraction as Q
import math,bisect
# units 2^120; use common denominator 256 (all candidates > 1 unit)
P=[(128+f)*2**(p-119) for p in range(119,128) for f in range(128)] # in units 2^112
assert P[-1]==255*256
M=P[-1]; T=2**20
# triple count by enumeration of ordered first two hot values. Count all 3 hot values > c and total >= 2M+c+M/128+256.
# Only use candidates c >= 16 units; lower cold values have lower count, not needed for existence.
import numpy as np
p=np.array(P,dtype=np.int64)
A=8*math.comb(128,3)
# optimize all c in upper BF16 bins (>=16 units), plus exact ranks.
# triple convolution via integer FFT? 65k bins, counts < 1.6e9, FFT rounding verify total; exact via direct pair histogram then suffix count.
# Count ordered triples via pair sum histogram and vectorized suffix queries. Exact integer.
hist=np.bincount((p[:,None]+p[None,:]).ravel(), minlength=2*M+1)
assert hist.sum()==len(p)**2
suffix=np.cumsum(hist[::-1],dtype=np.int64)[::-1]
best=None
for c in P:
 if c<16*256 or c>=M:continue
 # sum threshold > 2M+c+ M/128, use gap >= 1 unit
 minsum=2*M+c+M//128+256
 thresholds=minsum-p
 valid=(thresholds<=2*M)&(thresholds>=0)
 K=int(suffix[thresholds[valid]].sum())
 if K==0:continue
 # Each term automatically > c by sum threshold and others <=M. P includes all positive BF16 >c for c>=16.
 rank=(119+127)*128+bisect.bisect_right(P,c)-1
 cold=2*rank+1
 rate=math.log2(K)+125*math.log2(cold)
 item=(rate,K,c,cold)
 if best is None or item>best:best=item
print(best,'units',Q(best[2],256), 'gain bits/token',best[0]-(3*math.log2(65)+125*math.log2(64737)))
