from fractions import Fraction as Fr
from itertools import combinations_with_replacement as cwr
import math
def rne(x): # x in units 1/256, values in [256,512): grid step 2
    assert 256<=x<512
    q=x/2; f=math.floor(q); r=q-f
    if r>Fr(1,2) or (r==Fr(1,2) and f%2==1): f+=1
    return 2*f
S=[256,258,260,262,264]
def first(A,B,Hmax=4):
    for H in range(Hmax+1):
        for suf in cwr(S,H):
            a=rne(Fr(sum(A)+sum(suf),len(A)+H)); b=rne(Fr(sum(B)+sum(suf),len(B)+H))
            if a!=b: return H,suf,a,b
for A,B in [((256,)*6+(258,264),(256,)*6+(260,264)),((256,)*4+(262,264,264,264),(256,)*4+(264,)*4)]:
    print(first(A,B))
