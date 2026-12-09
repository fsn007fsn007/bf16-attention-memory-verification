import numpy as np,math
P=np.array([(128+f)*2**(p-119) for p in range(119,128) for f in range(128)],dtype=np.int64)
M=int(P[-1]); F=65279; A=8*math.comb(128,3)
X,Y=np.meshgrid(P,P,indexing='ij'); mask=X>=Y; X=X[mask]; Y=Y[mask]; xy=X*X+Y*Y
Yidx=np.searchsorted(P,Y); eq=X==Y
base=(119+127)*128-1
logs=125*np.log2(2*(base+np.arange(len(P)+1))+1)
# work with squared ranks exactly; cap^2 < R^2 - x²-y², z² >= R² - x²-y²
P2=P*P

def evalS(S):
 cut=S-xy
 lo=np.searchsorted(P2,cut,side='left'); nz=Yidx-lo+1
 valid=(cut>P2[0])&(nz>0)
 n=nz[valid]; eqv=eq[valid]; mult=np.where(eqv,3*n-2,6*n-3)
 v=np.log2(mult)+logs[lo[valid]]
 vmax=v.max(); return vmax+math.log2(np.exp2(v-vmax).sum()),int(valid.sum())
best=(-1,None)
for R in range(2000,113001,1000):
 try:v,n=evalS(R*R)
 except ValueError:continue
 if v>best[0]:best=(v,R,n)
print('coarse',best,flush=True)
for R in range(best[1]-1000,best[1]+1001,16):
 v,n=evalS(R*R)
 if v>best[0]:best=(v,R,n)
print('fine',best,'gain vs round4',best[0]-(math.log2(2306624)+125*math.log2(64515)),'gain vs round5 linear',best[0]-2020.7407561650161,flush=True)
