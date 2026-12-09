import math,bisect,json,itertools,random
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
import mpmath as mp
mp.mp.dps=100; mp.iv.dps=80; iv=mp.iv
HERE=Path(__file__).resolve().parent
# Units u=2^112; positive BF16 in upper nine normal bands. Cold threshold >=16*256.
P=[(128+f)*2**(p-119) for p in range(119,128) for f in range(128)]
M=P[-1]; assert M==255*256
p=np.array(P,dtype=np.int64); A=8*math.comb(128,3); F=65279
hist=np.bincount((p[:,None]+p[None,:]).ravel(),minlength=2*M+1)
assert hist.sum()==len(P)**2
suffix=np.cumsum(hist[::-1],dtype=np.int64)[::-1]
best=None
for c in P:
 if c<16*256 or c>=M: continue
 # 129*S > 128*(2M+c)+3M. Choose gap at least 1/128 u by integer ceiling.
 S=(128*(2*M+c)+3*M)//129+1
 thresholds=S-p
 valid=(thresholds<=2*M)&(thresholds>=0)
 K=int(suffix[thresholds[valid]].sum())
 if not K:continue
 rank=(119+127)*128+bisect.bisect_right(P,c)-1; C=2*rank+1
 item=(math.log2(K)+125*math.log2(C),K,c,C,S)
 if best is None or item>best:best=item
_,K,c,C,S=best
hot=[v for v in P if v>c]
# independent pair-loop with binary search, counts actual triple set and feasible sums from convolution
K2=sum(len(hot)-bisect.bisect_left(hot,S-x-y) for x in hot for y in hot)
assert K==K2
# min gap base and perturbed (in units u); use target component >= S-2M
G0=S-(2*M+c); G1=Q(129*S-128*(2*M+c)-3*M,128)
assert G0>0 and G1>0
# bound total gap for cold q with an extra delta coordinate; G0*u-2M_real*delta >2^100
assert min(G0,G1)*2**112 >2**100
# enumerate feasible triple sums via exact set of pair sums and all hot entries, limited by S
ps=set(x+y for x in hot for y in hot); sums={x+y for x in ps for y in hot if x+y>=S}
nbits=(len(sums)-1).bit_length()+2*(len(hot)-1).bit_length()+125*16
# verify exact BF16 counts for C against full format
Pfull=[j for j in range(128)]+[(128+f)<<(e+126) for e in range(-126,128) for f in range(128)]
assert len(Pfull)==32640
assert 2*sum(0<x<=c*2**245 for x in Pfull)+1==C # u/delta=2^245
assert [x//2**245 for x in Pfull if x>c*2**245]==hot

def fact(n):
 if n==0:return iv.mpf(0),iv.mpf(0)
 x=iv.mpf(n); v=(x+iv.mpf('0.5'))*iv.log(x)-x+iv.log(2*iv.pi)/2
 return v+1/(12*x+1),v+1/(12*x)
def h2(x):return (-x*iv.log(x)-(1-x)*iv.log(1-x))/iv.log(2)
rows=[]
for T in (2**17,2**19,2**20):
 a,b=fact(A); d,e=fact(T); f,g=fact(A-T)
 v=iv.mpf(T)*(iv.log(K)+125*iv.log(C)+127*iv.log(F)+iv.log(F-2))
 lo=(a-e-g+v)/iv.log(2); hi=(b-d-f+v)/iv.log(2)
 l=mp.mpf(lo.a._mpi_[0]); h=mp.mpf(hi.b._mpi_[1]); assert mp.ceil(l)==mp.ceil(h)
 rr=dict(T=T,bits=int(mp.ceil(l)),percent=float(100*mp.ceil(l)/(4096*T)),log_lower=mp.nstr(l,50),log_upper=mp.nstr(h,50))
 eps=iv.mpf('0.001'); loss=A*h2(2*eps)+T*(h2(eps)+128*eps*iv.log(F)/iv.log(2)+nbits*h2(2*eps))
 rl=mp.mpf((lo-loss).a._mpi_[0]); rh=mp.mpf((hi-loss).b._mpi_[1]); assert mp.ceil(rl)==mp.ceil(rh)
 rr.update(randomized_bits=int(mp.ceil(rl)),randomized_percent=float(100*mp.ceil(rl)/(4096*T)),randomized_log_lower=mp.nstr(rl,50),randomized_log_upper=mp.nstr(rh,50))
 rows.append(rr)
out=dict(addresses=A,hot_tuple_count=K,cold_count=C,cold_units_2_112=c,minsum_units_2_112=S,min_gap_base_units=str(G0),min_gap_hot_perturbation_units=str(G1),hot_coordinate_levels=len(hot),feasible_sum_count=len(sums),payload_binary_steps_at_most=nbits,rows=rows)
print(json.dumps(out,indent=2));(HERE/'B3_3_round4_simplex_results.json').write_text(json.dumps(out,indent=2))
