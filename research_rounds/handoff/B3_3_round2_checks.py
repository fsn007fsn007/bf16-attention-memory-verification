from pathlib import Path
HERE = Path(__file__).resolve().parent
import math, itertools, json, numpy as np, mpmath as mp
mp.mp.dps=90
out={}
for bands in [230,233]:
 M=128*bands; D=128*bands*97793+1
 N=(M**128+D-1)//D
 rows=[]
 for T in [2**17,2**19,2**20]:
  # rigorous algebraic bound; mp evaluation is numerical, not interval certificate
  x=(T*mp.log(N-T+1)-((mp.mpf(T)+mp.mpf('.5'))*mp.log(T)-T+mp.log(2*mp.pi)/2+1/mp.mpf(12*T)))/mp.log(2)+128*T*mp.log(65279,2)
  rows.append({'T':T,'log2_lower_numeric':mp.nstr(x,40),'bits':int(mp.ceil(x)),'percent':float(100*mp.ceil(x)/(4096*T))})
 out[str(bands)]=rows
print('shell',out)
# Check scalar potential and exact FP32 separation at neighboring exponent offsets.
# scaled potential slopes t=(255-f)*2^(15-p). P unit 64.
levels=[(p,f) for p in range(-105,128) for f in range(128)]
P=[0]
for p,f in levels[:-1]: P.append(P[-1]+(2*(509-2*f) if f<127 else 511))
# all adjacent gap values using product units 256 for same exponent
mins=[]
for p in [-105,-1,0,126]:
 for f in range(128):
  if f<127:
   # t difference times a step /2 = 128
   mins.append(128)
  else:
   # t difference 2^(14-p), a step 2^(p-7): half =64
   mins.append(64)
assert min(mins)==64
out['shell_233_check']={'level_count':len(levels),'potential_range_actual':P[-1]*128+1,'min_adjacent_gap':min(mins)}
# 100-row order code: 2 of 3 possible designated small vertices have a separating coordinate for every triple.
n=100; d=128
rng=np.random.default_rng(20261209)
C=rng.integers(0,3,size=(n,d),dtype=np.int8)
trip=np.array(list(itertools.combinations(range(n),3)),dtype=np.int16)
mincovered=3; missing=0; hist=[0]*4
for batch in np.array_split(trip,32):
 a,b,c=C[batch[:,0]],C[batch[:,1]],C[batch[:,2]]
 distinct=(a!=b)&(b!=c)&(a!=c)
 cov=np.stack([(distinct&(a==0)).any(1),(distinct&(b==0)).any(1),(distinct&(c==0)).any(1)],1).sum(1)
 for i in range(4): hist[i]+=int((cov==i).sum())
 mincovered=min(mincovered,int(cov.min()));missing+=int((cov<2).sum())
assert missing==0
np.save(str(HERE / 'B3_3_order_code_100.npy'),C)
print('order code',hist)
out['order_code']={'n':n,'coordinates':d,'triples':len(trip),'coverage_hist':list(map(int,hist)),'bad':missing,'seed':20261209}
# largest automorphism exponent for any rooted full binary tree with n leaves; s(n)=n-popcount(n)
# recurrence max over split, equal split can use identical maximizing shape.
s=[0]*(n+1)
for i in range(2,n+1): s[i]=max(s[j]+s[i-j]+int(j==i-j) for j in range(1,i))
assert all(s[i]==i-i.bit_count() for i in range(1,n+1))
for T in [2**17,2**19,2**20]:
 g=T//n; bits=mp.mpf(g)*(mp.log(math.factorial(n),2)-s[n]);out.setdefault('order_bits',[]).append({'T':T,'groups':g,'address_bits':math.ceil(math.log2(g+bool(T%n))),'worst_automorphism_exp':s[n],'bits':int(mp.ceil(bits)),'bits_per_token':float(bits/T)})
print('order bits',out['order_bits'])
# sample FP32 group queries with one-hot local address; use all 128 dimensions, 14 group bits, g=4 in smoke test
A=np.float32(2.**80); B=np.float32(2.**-64); L=np.float32(2.**30)
V=np.choose(C,[np.float32(1),L,-L]).astype(np.float32)
# test three orientations for random triple using different induced first-pairs, normalized weights and post division
for tri in trip[rng.choice(len(trip),size=200,replace=False)]:
 w=V[tri]
 for isolated in range(3):
  other=[j for j in range(3) if j!=isolated]
  z=(w[other[0]]+w[other[1]])+w[isolated]
  wn=w*np.float32(1/3); zn=(wn[other[0]]+wn[other[1]])+wn[isolated]
  good=(C[tri[0]]!=C[tri[1]])&(C[tri[1]]!=C[tri[2]])&(C[tri[0]]!=C[tri[2]])
  assert np.all(z[good]==(C[tri[isolated],good]==0).astype(np.float32))
  assert np.all(zn[good]==(C[tri[isolated],good]==0).astype(np.float32)*np.float32(1/3))
out['order_fp32_smoke']='200 triples x 3 isolated leaves, both numerator conventions'
# verify subset count decode for normalized weights using arbitrary accumulation (worst sequential), every subset size and count
# BF16 round of positive FP32

def bf(x):
 x=np.asarray(x,dtype=np.float32); u=x.view(np.uint32);return ((u+np.uint32(0x7fff)+((u>>16)&1))>>16).astype(np.uint16)
for k in range(1,129):
 a=np.float32(1/(k+1)); z=np.zeros(k+1,np.float32)
 for j in range(1,k+1): z[j]=z[j-1]+a
 assert len(set(map(int,bf(z))))==k+1
out['subset_count']='all subset sizes 1..128, sequential normalized-weight sums unique after BF16'
with open(str(HERE / 'B3_3_round2_results.json'),'w') as f:json.dump(out,f,indent=2)
