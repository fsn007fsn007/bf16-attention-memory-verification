import numpy as np,math
# unit 2^112, all magnitudes >= 128 (positive BF16 p>=112+7=119? p=119 yields 128*1), below included cold via ranks
P=np.array([(128+f)*2**(p-119) for p in range(119,128) for f in range(128)],dtype=np.int64)
M=int(P[-1]); F=65279; A=8*math.comb(128,3)
# sorted x>=y, z<=y. cap=min(z-1,S-M/256-1-x-y) ; since S-x-y >= cap+256, z automatic
X,Y=np.meshgrid(P,P,indexing='ij'); mask=X>=Y; X=X[mask]; Y=Y[mask]; xy=X+Y
# multipliers for distinct sorted triples: 6 except 3 if two equal,1 if all equal
Yidx=np.searchsorted(P,Y); eq=X==Y
# cap might below 128; omit such triples (lower bound). C formula: 2*((119+127)*128-1+rank)+1
base=(119+127)*128-1
# precompute float logs for cold count
logs=125*np.log2(2*(base+np.arange(len(P)+1))+1)
# cap as value in units, min S-255-1-x-y
# optimize vectorized with candidate S coarse; only include cap>=128 and possible z

def evalS(S):
 cap=S-256-xy
 lo=np.searchsorted(P,S-xy,side='left'); nz=Yidx-lo+1
 valid=(cap>=128)&(nz>0)
 n=nz[valid]; eqv=eq[valid]
 mult=np.where(eqv,3*n-2,6*n-3) # for eq: z=y all equal, rest 3; else z=y 3, rest 6
 rank=np.searchsorted(P,cap[valid],side='right')
 v=np.log2(mult)+logs[rank]
 vmax=v.max(); return vmax+math.log2(np.exp2(v-vmax).sum()), int(valid.sum())
best=(-1,None)
for S in range(30000,190001,1000):
 try: v,n=evalS(S)
 except ValueError:continue
 if v>best[0]:best=(v,S,n)
print('coarse',best,flush=True)
for S in range(best[1]-1000,best[1]+1001,16):
 v,n=evalS(S)
 if v>best[0]:best=(v,S,n)
print('fine',best,'gain',best[0]-(math.log2(2306624)+125*math.log2(64515)),flush=True)
