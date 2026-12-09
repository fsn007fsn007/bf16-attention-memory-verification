#!/usr/bin/env python3
"""R6-C: integer certificate for a conservative 3-hot / 3-warm BF16 family.
Requires NumPy. All certificate assertions use integer or rational arithmetic.
Floating point output is purely informational.
"""
import math
import numpy as np
from collections import defaultdict
from fractions import Fraction as Q

f=65279
T=2**20
n=125
step=256
# Exact magnitude bins, in u=2**112 units, including both signs and one zero.
cnt=np.zeros(256,dtype=np.int64)
boundary=np.zeros(256,dtype=np.int64)
cnt[0]=boundary[0]=1
for code in range(1,32640):
    e,m=divmod(code,128)
    a,shift=(128+m,e-254) if e else (m,-253)
    # a*2**shift is magnitude divided by 256*u
    if shift>=0:
        b=a<<shift
        exact=True
    else:
        b=a>>(-shift)
        exact=(a==(b<<(-shift)))
    cnt[b]+=2
    if exact: boundary[b]+=2
less=np.r_[0,np.cumsum(cnt)]
Ccnt=less[:-1]+boundary
assert int(cnt.sum())==f
def coldpoly(C,W,n,L):
    return sum(math.comb(n,l)*W**l*C**(n-l) for l in range(L+1))

def exact_warm(Sbin,L=3):
 groups=[]; hist=defaultdict(int)
 for z in range(1,256):
  for s in range(max(2*z,Sbin-z),min(510,Sbin-5)+1):
   cap=Sbin-4-s
   if not (1<=cap<z):continue
   lo=max(z,s-255); hi=min(255,s//2)
   if lo>hi:continue
   b=np.arange(lo,hi+1,dtype=np.int64); a=s-b
   mult=np.where(a==z,1,np.where((a==b)|(b==z),3,6))
   Hweights=cnt[a]*cnt[b]*int(cnt[z])*mult
   H=sum(int(v) for v in Hweights)
   assert int(cnt.max())**3*6 < 2**63
   if not H:continue
   C=int(Ccnt[cap]); W=int(less[z])-C
   if W<0:continue
   cold=coldpoly(C,W,n,L)
   hist[s+z-1]+=H*cold
   groups.append((z,s,cap,a,b,Hweights,H,C,W))
 K=sum(hist.values())
 Fscale=2**20
 Fq=[]; cur=0
 for i in range(800):
  cur+=hist[i]
  Fq.append((cur*Fscale+K-1)//K)
 Fq=np.array(Fq,dtype=np.int64)
 numerator=0
 for z,s,cap,a,b,hw,H,C,W in groups:
  if not W:continue
  w=cnt[cap:z].copy()
  w[0]=int(less[cap+1])-C
  assert int(w.sum())==W
  wr=np.array([1],dtype=np.int64)
  for r in range(1,min(L,3)+1):
   assert 3*W**r*Fscale < 2**63
   wr=np.convolve(wr,w)
   # convolution valid: dot(wr,Fq[i:i+len(wr)]) at i, use upper sum+4
   lookup=np.correlate(Fq,wr,mode='valid')
   off=r*cap+4
   if r==1:
    Hcross=sum(int(x)*int(y) for x,y in zip(hw,lookup[s+off]+lookup[a+z+off]+lookup[b+z+off]))
   elif r==2:
    # use Python int for products if overflow risk
    Hcross=sum(int(x)*int(y) for x,y in zip(hw,lookup[a+off]+lookup[b+off]+lookup[z+off]))
   else:
    Hcross=H*int(lookup[off])
   assert Hcross>=0
   numerator+= Hcross*math.comb(n,r)*coldpoly(C,W,n-r,L-r)
 N=math.comb(128,3)*K
 F=N/f**128
 cross=numerator/(K*Fscale)
 a=T/(2**3*math.comb(128,3))*(1+2*cross)+T/N
 return F,cross,a,-math.log2(F)+dcost(a) if a<1 else None,N,K,numerator,Fscale


def ln_unit_bounds(x,n=60):
    z=(x-1)/(x+1)
    assert 0<=z<=Q(1,3)
    lo=2*sum((z**(2*k+1)/(2*k+1) for k in range(n)),Q(0))
    hi=lo+2*z**(2*n+1)/((2*n+1)*(1-z*z))
    return lo,hi
l2,u2=ln_unit_bounds(Q(2))
def ln_bounds(x):
    x=Q(x); k=0
    while x<1: x*=2; k-=1
    while x>2: x/=2; k+=1
    l,u=ln_unit_bounds(x)
    return (l+k*l2,u+k*u2) if k>=0 else (l+k*u2,u+k*l2)
def dcost(a):
    if a==0: return 0.0
    return (1+(1-a)*math.log1p(-a)/a)/math.log(2)
if __name__=="__main__":
    F,cross,aa,loss,N,K,num,scale=exact_warm(316)
    A=8*math.comb(128,3)
    assert 100000*N>=4454*f**128
    assert 1000*T*((K*scale+2*num)*N+A*K*scale)<=636*A*K*scale*N
    print("F >= 0.04454, a <= 0.636 for T=2**20: exact integer checks passed")
    print("Informational estimates:",F,cross,aa,loss)
    lf,uf=ln_bounds(f)
    lF,uF=ln_bounds(Q(4454,100000))
    keyloss=-lF/l2
    for t in (2**17,2**19,2**20):
        # scale conservative a linearly, includes the self-exclusion term.
        a=Q(636*t,1000*T)
        l1a,u1a=ln_bounds(1-a)
        delloss=(1+(1-a)/a*u1a)/l2
        assert 2*t*2**128<=f**128
        # Stirling upper bound on log2(t!) using 0.5 ln(2*pi)<1.
        B0lo=256*t*lf/u2-(Q(t)+Q(1,2))*(t.bit_length()-1)+(Q(t)-1-Q(1,12*t))/u2
        Blow=B0lo-t*(keyloss+delloss)-1
        print("T=",t,"certified bit lower bound =",math.ceil(Blow))
        if t==T:
            assert math.ceil(Blow)==4268642274
