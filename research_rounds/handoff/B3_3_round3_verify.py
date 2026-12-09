from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from math import comb, isqrt
import math,json,itertools
import mpmath as mp
import numpy as np
HERE=Path(__file__).resolve().parent
mp.mp.dps=100; mp.iv.dps=80; iv=mp.iv
out={}
def ceil(x): return -(-x.numerator//x.denominator)
def floor(x): return x.numerator//x.denominator

def lower_bits(N,T,dv=128):
    t=iv.mpf(T); a=iv.mpf(N)
    fact=(t+iv.mpf('.5'))*iv.log(t)-t+iv.log(2*iv.pi)/2
    lo=(t*iv.log(a-T+1)-fact-1/(12*t)+t*dv*iv.log(65279))/iv.log(2)
    hi=(t*iv.log(a)-fact-1/(12*t+1)+t*dv*iv.log(65279))/iv.log(2)
    l=mp.mpf(lo.a._mpi_[0]); h=mp.mpf(hi.b._mpi_[1]); assert mp.ceil(l)==mp.ceil(h)
    return {'T':T,'bits':int(mp.ceil(l)),'percent':float(100*mp.ceil(l)/(4096*T)), 'log_lower':mp.nstr(l,40),'log_upper':mp.nstr(h,40)}

def shell(E,prune):
    d=128; L=128*E; P=E-1; total=L**d
    canonical=(L-P)**d+d*P*(L-P)**(d-1) if prune else total
    frac=F(canonical,total)
    f=[2*j*(510-j) for j in range(128)]
    mean=d*(F(97793*(E-1),2)+F(sum(f),128))
    variance=d*(F(97793**2*(E**2-1),12)+F(sum(x*x for x in f),128)-F(sum(f),128)**2)
    # choose radius near optimal sqrt(3 variance / retained fraction); exact rational certificate below.
    r0=isqrt(floor(3*variance/frac)); best=None
    for r in range(r0-5,r0+6):
        points=floor(mean+r)-ceil(mean-r)+1
        mass=canonical-(total*variance/(r*r))
        N=ceil(mass/points)
        if best is None or N>best[0]:best=(N,r,points,mass)
    N,r,points,mass=best
    return {'E':E,'fraction_retained':float(frac),'radius':r,'shell_levels':points,'mean':str(mean),'variance':str(variance),'N':str(N),'rows':[lower_bits(N,T) for T in (2**17,2**19,2**20)]}
out['R3_233_concentration']=shell(233,False)
out['R3_234_canonical_concentration']=shell(234,True)
# Verify adjacent increment, boundary conflicts, and canonical count by enumeration in a reduced analogue.
# Actual BF16 local oriented divergence: use rational coordinates normalized by scale c=14.
from fractions import Fraction as Q
A=[Q(128+f)*Q(2)**(p-7) for p in range(3) for f in range(128)]
S=[-Q(255-f)*Q(2)**(14-p) for p in range(3) for f in range(128)]
phi=[Q(0)]
for a,b,s,t in zip(A,A[1:],S,S[1:]):phi.append(phi[-1]+(s+t)*(b-a)/2)
small=[]
for i in range(len(A)):
    for j in range(max(0,i-3),min(len(A),i+4)):
        if i==j:continue
        gap=phi[j]-phi[i]-S[i]*(A[j]-A[i])
        if gap<104:small.append((i,j,int(gap)))
        if abs(i-j)>=2: assert gap>=104
assert {g for i,j,g in small}=={32,64}
assert all((g==32)==(min(i,j)%128==127) for i,j,g in small)
# far differences at least nearest two-step divergence; convexity makes the rest monotone.
out['local_gaps']={'tested_ordered_pairs':sum(min(len(A),i+4)-max(0,i-3)-1 for i in range(len(A))),'small_gap_values':[32,64]}
# Horizon buckets: exact BF16 integer units. Each of four consecutive midpoint choices in each bucket.
M=255<<253
Fpos=[j for j in range(128)]+[(128+f)<<(p+126) for p in range(-126,128) for f in range(128)]
assert len(Fpos)==32640 and Fpos[-1]==M
alphabet=Fpos+[-v for v in Fpos if v]
def islegal(x):
    x=abs(x)
    return x<=M and (x==0 or (x.bit_length()-(x&-x).bit_length()+1)<=8)
def split2(x):
    s=-1 if x<0 else 1; x=abs(x); shift=max(0,x.bit_length()-8); a=(x>>shift)<<shift; b=x-a
    assert islegal(a) and islegal(b),(x,a,b)
    return s*a,s*b
buckets=[]
for p in [-125]+list(range(-111,114,14)):
    lo=-1000 if p==-125 else p-7; hi=p+6
    buckets.append((p,lo,hi,0))
buckets += [(121,120,127,1),(121,120,127,-1)]
assert len(buckets)==20
coverage=Counter(); nchecks=0
for p,lo,hi,sign in buckets:
    vs=[]
    for v in alphabet:
        exp=abs(v).bit_length()-1-133 if v else -999
        if lo<=exp<=hi and (sign==0 or (v>0)==(sign>0)):
            vs.append(v);coverage[v]+=1
    for f in range(4):
        a=(128+f)<<(p+126); b=a+(1<<(p+126)); ss=sign or 1; a*=ss;b*=ss
        assert islegal(2*a) and islegal(2*b)
        mid=(a+b)//2;assert 2*mid==a+b
        for v in vs:
            x=3*mid-v; a1,b1=split2(x);assert a1+b1==x;nchecks+=1
assert set(coverage)==set(alphabet) and set(coverage.values())=={1}
out['horizon']={'buckets':len(buckets),'all_values':len(alphabet),'two_term_checks':nchecks,'rows':[{'T':T,'H':3*T-(T+19)//20} for T in (2**17,2**19,2**20)]}
# Exact general n-sumset width for powers of two >=128 (integer interval construction).
for n in (128,256,512,1024,2**17,2**19,2**20):
    low=2*(n-32)*M+1; high=2*n*M+1
    assert (low-1).bit_length()==(high-1).bit_length()==262+(n.bit_length()-1)
    out.setdefault('sumset_width',[]).append({'n':n,'bits':(low-1).bit_length()})
# Full 3D shell count: use exact integer mantissa convolution and exponent multiplicities.
m=np.array([2*j*(510-j) for j in range(128)],dtype=np.int64)
mc=np.bincount((m[:,None,None]+m[None,:,None]+m[None,None,:]).ravel())
for E in (231,227):
    # possible mantissa sums in a single residue mod 97793. parity restricts carries to 2 bands.
    band=97793
    ec=np.convolve(np.convolve(np.ones(E,dtype=np.int64),np.ones(E,dtype=np.int64)),np.ones(E,dtype=np.int64))
    best=(0,None,None)
    for r in np.flatnonzero(mc[:band] + np.pad(mc[band:2*band],(0,max(0,2*band-len(mc))))[:band] + np.pad(mc[2*band:],(0, max(0,3*band-len(mc))))[:band]):
        arr=mc[r::band]; z=np.convolve(arr,ec); k=int(np.argmax(z)); v=int(z[k]);
        if v>best[0]:best=(v,int(r),k)
    out.setdefault('3D_max_shell',[]).append({'E':E,'count':best[0],'residue':best[1],'quotient':best[2]})
print(json.dumps(out,indent=2));(HERE/'B3_3_round3_results.json').write_text(json.dumps(out,indent=2))
