import bisect,math,json
from pathlib import Path
from collections import Counter
import mpmath as mp
mp.mp.dps=100; mp.iv.dps=80; iv=mp.iv
F=65279; d=128; A=8*math.comb(d,3)
P=[(128+f)*2**(p-119) for p in range(119,128) for f in range(128)]
M=P[-1]; S=80384; margin=(S+511)//512+1; assert margin==158
# x>=y>=z, allowed cold maximum cap=S-margin-x-y, require cap>=1.
# count hot triples by cold rank. All legal z>=S-x-y>cap.
Psmall=[(128+f)<<(p-112) for p in range(112,128) for f in range(128)]
hist=Counter(); total=0
for ix,x in enumerate(P):
 for iy,y in enumerate(P[:ix+1]):
  cap=S-margin-x-y
  if cap<1:break
  lo=bisect.bisect_left(P,S-x-y)
  if lo>iy:continue
  n=iy-lo+1
  count=3*n-2 if x==y else 6*n-3
  C=2*((112+127)*128-1+bisect.bisect_right(Psmall,cap*128))+1
  hist[C]+=count;total+=count
# independent ordered pair enumeration with maximum x, choose y and z as a multiset;
# cross-check via explicit sorted triples (only ~million), and actual BF16 cold count.
Pfull=[j for j in range(1,128)]+[(128+f)<<(p+126) for p in range(-126,128) for f in range(128)]
assert len(Pfull)==32639
hist2=Counter()
for ix,x in enumerate(P):
 for iy,y in enumerate(P[:ix+1]):
  cap=S-margin-x-y
  if cap<1:break
  lo=bisect.bisect_left(P,S-x-y)
  if lo>iy:continue
  C=2*bisect.bisect_right(Pfull,cap<<245)+1
  for z in P[lo:iy+1]:
   assert x+y+z>=S and z>cap
   mult=1 if x==y==z else 3 if x==y or y==z else 6
   hist2[C]+=mult
assert hist==hist2
K=sum(n*C**125 for C,n in hist.items())
# value restriction now all vectors except all-extreme coordinates, use any non-extreme coord for witness.
V=F**128-2**128

def fact(n):
 if n==0:return iv.mpf(0),iv.mpf(0)
 x=iv.mpf(n); v=(x+iv.mpf('0.5'))*iv.log(x)-x+iv.log(2*iv.pi)/2
 return v+1/(12*x+1),v+1/(12*x)
rows=[]
for T in (2**17,2**19,2**20):
 a,b=fact(A);c,e=fact(T);f,g=fact(A-T)
 v=iv.mpf(T)*(iv.log(K)+iv.log(V));lo=(a-e-g+v)/iv.log(2);hi=(b-c-f+v)/iv.log(2)
 l=mp.mpf(lo.a._mpi_[0]);h=mp.mpf(hi.b._mpi_[1]);assert mp.ceil(l)==mp.ceil(h)
 bits=int(mp.ceil(l)); rows.append(dict(T=T,bits=bits,percent=100*bits/(4096*T),log_lower=mp.nstr(l,50),log_upper=mp.nstr(h,50)))
out=dict(S=S,margin=margin,addresses=A,hot_triples=total,cold_alphabet_classes=len(hist),min_cold_count=min(hist),max_cold_count=max(hist),payload_count=str(K),value_count=str(V),histogram={str(c):n for c,n in sorted(hist.items())},rows=rows)
print(json.dumps({k:v for k,v in out.items() if k not in ('payload_count','value_count','histogram')},indent=2));Path(__file__).with_name('B3_3_round5_refined_results.json').write_text(json.dumps(out,indent=2))
