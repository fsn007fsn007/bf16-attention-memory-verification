"""Conservative-margin randomized extension, separate from refined deterministic bound."""
import json,math,bisect
from pathlib import Path
import mpmath as mp
mp.mp.dps=100;mp.iv.dps=80;iv=mp.iv
HERE=Path(__file__).resolve().parent
D=json.loads((HERE/'B3_3_round5_results.json').read_text()); S=D['S'];m=D['margin'];A=D['addresses'];K=int(D['payload_count']);V=int(D['value_count']); F=65279
P=[(128+f)*2**(p-119) for p in range(119,128) for f in range(128)]
sums=set(); used=set()
for i,x in enumerate(P):
 for j,y in enumerate(P[:i+1]):
  cap=S-m-x-y
  if cap<128:break
  l=bisect.bisect_left(P,S-x-y)
  if l>j:continue
  used.update((x,y)); used.update(P[l:j+1]);sums.update(x+y+z for z in P[l:j+1])
steps=(len(sums)-1).bit_length()+2*(len(used)-1).bit_length()+125*16

def fact(n):
 if n==0:return iv.mpf(0),iv.mpf(0)
 x=iv.mpf(n); v=(x+iv.mpf('0.5'))*iv.log(x)-x+iv.log(2*iv.pi)/2
 return v+1/(12*x+1),v+1/(12*x)
def h2(x):return (-x*iv.log(x)-(1-x)*iv.log(1-x))/iv.log(2)
rows=[];eps=iv.mpf('0.001')
for T in (2**17,2**19,2**20):
 a,b=fact(A); c,d=fact(T);e,f=fact(A-T)
 v=iv.mpf(T)*(iv.log(K)+iv.log(V));lo=(a-d-f+v)/iv.log(2);hi=(b-c-e+v)/iv.log(2)
 loss=A*h2(2*eps)+T*(h2(eps)+eps*iv.log(V)/iv.log(2)+steps*h2(2*eps))
 l=mp.mpf((lo-loss).a._mpi_[0]);h=mp.mpf((hi-loss).b._mpi_[1]);assert mp.ceil(l)==mp.ceil(h)
 bits=int(mp.ceil(l));rows.append(dict(T=T,bits=bits,percent=100*bits/(4096*T),log_lower=mp.nstr(l,50),log_upper=mp.nstr(h,50)))
out=dict(S=S,margin=m,feasible_hot_sum_count=len(sums),feasible_hot_magnitudes=len(used),binary_steps_per_row_at_most=steps,epsilon=0.001,rows=rows)
print(json.dumps(out,indent=2));(HERE/'B3_3_round5_randomized_results.json').write_text(json.dumps(out,indent=2))
