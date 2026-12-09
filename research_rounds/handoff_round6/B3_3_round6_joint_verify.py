import math,itertools,json
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import mpmath as mp
H=Path(__file__).resolve().parent
E=233;Q=29824;U=97793;d=123
shell=lambda k:(Q**k+k*E*U)//(k*E*U+1)
N=shell(d);G=shell(3);assert G>=math.ceil(2**20/3)
# Exact geometry for three local labels, all legal BF16 dyadics.
A=1024;local=[(0,4*A),(A,A),(4*A,0)]
content=[(-1,0),(-1,-1),(0,-1)]
order=[(F(-4,A),F(-12,A)),(F(16,A),F(16,A)),(F(-12,A),F(-4,A))]
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
for i,q in enumerate(content):
 scores=[dot(q,k) for k in local];assert all(scores[i]-scores[j]>=1024 for j in range(3) if i!=j);assert all(x<=0 and x%128==0 for x in scores)
for i,q in enumerate(order):
 scores=[dot(q,k) for k in local];other=[j for j in range(3) if j!=i];assert scores[other[0]]==scores[other[1]]==scores[i]+32;assert all(x%4==0 for x in scores)
S=126*36672*256+2*A;Sg=3*36672*256
assert S<2**31 and S%256==0 and Sg+64<2**26
# 128 rounded operations bound for one-sign content, signed order (small local terms).
gamma=F(128,2**24-128);eta=F(1,2**142)
assert (1-gamma)*(S+127**2*128)-eta-S>128
assert (1-gamma)*2**31-eta-S>128
# If a group differs by >=2 bands, score gap >=127^2*128. Signed local terms <=64 abs sum.
# Cross magnitude C is at least group magnitude minus 64; absolute sum <= C+128.
assert (1-gamma)*(Sg+127**2*128)-gamma*128-eta-Sg>128
assert (1-gamma)*(2**26-128)-gamma*128-eta-Sg>128
# Verify group-shell scalar potential and all adjacent gaps with exact integer units.
# p offset, f; at c=15 each band potential U(p,f)=p*97793+2f(510-f), units 64.
for f in range(127):assert 2*(f+1)*(510-f-1)-2*f*(510-f)==2*(509-2*f)
assert U-2*127*(510-127)==511
# Sample local order and arbitrary binary trees on the three nonzero leaves.
L=np.float32(2**30);w=np.float32(math.exp(-32));v=[L,-L,L]
for small in (0,2):
 a=np.array(v,np.float32);a[small]=np.float32(a[small]*w)
 for isolated in range(3):
  j,k=[x for x in range(3) if x!=isolated];y=np.float32(np.float32(a[j]+a[k])+a[isolated])/np.float32(2);assert (y!=0)==(small==isolated)
# Joint count; fixed padding, no charge for the selected group supports.
mp.iv.dps=80;mp.mp.dps=100;iv=mp.iv
rows=[]
for T in (2**17,2**19,2**20):
 g=T//3;z=iv.mpf(g)*(3*iv.log(N)+3*127*iv.log(65279)+iv.log(3))/iv.log(2)
 lo=mp.mpf(z.a._mpi_[0]);hi=mp.mpf(z.b._mpi_[1]);assert mp.ceil(lo)==mp.ceil(hi)
 b=int(mp.ceil(lo));rows.append(dict(T=T,groups=g,bits=b,percent=100*b/(4096*T)))
out=dict(group_shell_min=G,payload_shell_min=str(N),payload_coordinates=d,free_value_coordinates=127,content_local_scores=[[int(dot(q,k)) for k in local] for q in content],order_local_scores=[[int(dot(q,k)) for k in local] for q in order],rows=rows)
(H/'B3_3_round6_joint_results.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
