import numpy as np,math
P=np.array([(128+f)*2**(p-119) for p in range(119,128) for f in range(128)],dtype=np.int64); M=int(P[-1]); F=65279
X,Y=np.meshgrid(P,P,indexing='ij'); mask=X>=Y; X=X[mask]; Y=Y[mask]; xy=X+Y; Yidx=np.searchsorted(P,Y); eq=X==Y
# count all positive BF16 <= integer cap units, including lower normal bands
Psmall=np.array([(128+f)<<(p-112) if p>=112 else 0 for p in range(112,119) for f in range(128)],dtype=np.int64) # wrong shift? use exact units P(p)= (128+f)*2^(p-119). Need rational 1/128 units
Pall=np.array([(128+f)<<(p-112) for p in range(112,128) for f in range(128)],dtype=np.int64) # 128 units per old unit
base=(112+127)*128-1
C=np.array([2*(base+np.searchsorted(Pall,k*128,side='right'))+1 for k in range(1,65537)],dtype=np.int64)
logs=125*np.log2(C)
def ev(S):
 m=(S+511)//512+1
 cap=S-m-xy; lo=np.searchsorted(P,S-xy,side='left');nz=Yidx-lo+1
 valid=(cap>=1)&(cap<=65536)&(nz>0)&(S-xy>=128)
 n=nz[valid]; mult=np.where(eq[valid],3*n-2,6*n-3);v=np.log2(mult)+logs[cap[valid]-1]; vm=v.max(); return vm+math.log2(np.exp2(v-vm).sum())
best=(-1,None)
for S in range(66000,100001,500):
 v=ev(S)
 if v>best[0]:best=(v,S)
for S in range(best[1]-500,best[1]+501,4):
 v=ev(S)
 if v>best[0]:best=(v,S)
print(best,'margin',(best[1]+511)//512+1,'gain',best[0]-2020.7407561650161)
