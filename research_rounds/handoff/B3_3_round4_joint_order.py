import math,json,itertools
from pathlib import Path
import numpy as np
import mpmath as mp
mp.mp.dps=100;mp.iv.dps=80;iv=mp.iv
HERE=Path(__file__).resolve().parent
# group address: 4 reciprocal exponent pairs, 25 symbols each
P=list(range(-96,97,8));assert len(P)==25
K=[(2.**p,2.**(-p)) for p in P]
Q=[(-2.**(23-p),-2.**(23+p)) for p in P]
assert all(2**-126<=abs(x)<=2**127 for row in K+Q for x in row)
# individual pair self is -2^24, every mismatch has at least one product of magnitude >=2^31
for i,j in itertools.product(range(25),repeat=2):
 a,b=Q[i];x,y=K[j]
 assert (a*x+b*y==-2**24) if i==j else max(abs(a*x),abs(b*y))>=2**31
# group constant and payload self bound, in the full reference dimension
G=4*2**24;d=117;S=G+d*36672*256
assert S<2**31 and S//256<2**24
from fractions import Fraction as F
gamma=F(128,2**24-128)
assert (1-gamma)*(S+127**2*128)-S>128
assert (1-gamma)*2**31-S>128
# common numerator tree: each possible isolated leaf yields a distinct two-coordinate signature
L=np.float32(2**30);rows=np.array([[1,L],[L,1],[-L,-L]],dtype=np.float32)
sigs=[]
for i in range(3):
 j,k=[v for v in range(3) if v!=i];out=np.float32(np.float32(rows[j]+rows[k])+rows[i])/np.float32(3)
 sigs.append([float(x) for x in out])
assert len(set(tuple(x) for x in sigs))==3
N=(29824**d + d*233*97793)//(d*233*97793+1)
rr=[]
for T in (2**17,2**19,2**20):
 g=T//3;assert g+(T%3>0)<=25**4
 Lg=iv.mpf(g)*(3*iv.log(N)+3*126*iv.log(65279)+iv.log(3))/iv.log(2)
 lo=mp.mpf(Lg.a._mpi_[0]);hi=mp.mpf(Lg.b._mpi_[1]);assert mp.ceil(lo)==mp.ceil(hi)
 rr.append({'T':T,'groups':g,'joint_bits':int(mp.ceil(lo)),'percent':float(100*mp.ceil(lo)/(4096*T)), 'separate_order_contribution_log2':float(g*math.log2(3))})
out={'group_addresses':25**4,'payload_dimensions':d,'group_score_magnitude':G,'self_score_upper_bound':S,'shell_lower_bound':str(N),'triple_signatures':sigs,'rows':rr}
print(json.dumps(out,indent=2));(HERE/'B3_3_round4_joint_order_results.json').write_text(json.dumps(out,indent=2))
