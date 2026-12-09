import math
from fractions import Fraction
F=65279
# all positive normal magnitudes in units 2^120, for upper 8 bands, and rank via raw BF16 bits
levels=[]
for p in range(118,128):
 for f in range(128):
  levels.append((Fraction(128+f)*Fraction(2)**(p-127), (p+127)*128+f))
# positive raw index r gives r positive finite patterns <= magnitude, including subnormals
best=[]
from bisect import bisect_right
vals=[x for x,r in levels]
T=2**20
for h in range(2,9):
 A=math.comb(128,h)*2**h
 if A<T: continue
 # estimate log binomial robust enough to rank
 addr=(math.lgamma(A+1)-math.lgamma(T+1)-math.lgamma(A-T+1))/math.log(2) if A<10**12 else T*math.log2(A)-math.lgamma(T+1)/math.log(2)
 bbest=None
 for ia,(a,ar) in enumerate(levels):
  if a<64:continue
  for ib in range(ia,len(levels)):
   b,br=levels[ib]
   # choose positive cold gap >= 1 unit of 2^120 after hot query perturbation
   cmax=h*a-(h-1)*b-b/128-1
   if cmax<=0: break
   j=bisect_right(vals,cmax)-1
   if j<0:continue
   c,cr=levels[j]; C=2*cr+1; K=br-ar+1
   bits=addr+T*(h*math.log2(K)+(128-h)*math.log2(C)+127*math.log2(F)+math.log2(F-2))
   item=(bits/(4096*T)*100,h,A,str(a),str(b),str(c),K,C,bits)
   if bbest is None or item>bbest:bbest=item
 best.append(bbest)
print(*best,sep='\n')
