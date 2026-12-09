#!/usr/bin/env python3
"""R6-C refined exact count; Python integers for masses, int64 for bounded convolution.
Conditional on the local perturbation-isolation theorem. No floating-point values
are used in the certificate. Run: python R6_C_refined.py --steps 256 128 64 32
"""
import argparse, math, time, json
from fractions import Fraction as Q
from collections import defaultdict
import numpy as np
def coldpoly(C,W,n,L):
    return sum(math.comb(n,l)*W**l*C**(n-l) for l in range(L+1))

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


F=65279; A=8*math.comb(128,3); T=2**20; n=125

def count(step,S=80896,L=3):
    assert step in (256,128,64,32,16,8,4,2,1) and S%step==0
    sb=S//step; nb=65280//step+1; margin=2+256//step
    cnt=np.zeros(nb,dtype=np.int64); boundary=cnt.copy(); cnt[0]=boundary[0]=1
    for code in range(1,32640):
        e,m=divmod(code,128); a,shift=(128+m,e-246) if e else (m,-245)
        shift-=step.bit_length()-1
        if shift>=0: b=a<<shift; exact=True
        else: b=a>>(-shift); exact=a==(b<<(-shift))
        cnt[b]+=2
        if exact: boundary[b]+=2
    assert int(cnt.sum())==F
    less=np.r_[0,np.cumsum(cnt)]; Ccnt=less[:-1]+boundary
    hist=defaultdict(int); groups=[]
    nz=np.flatnonzero(cnt)
    maxb=nb-1
    for z0 in nz[1:]:
        z=int(z0)
        for s in range(max(2*z,sb-z,sb-margin-z+1),min(2*maxb,sb-margin-1)+1):
            cap=sb-margin-s
            if not (1<=cap<z): continue
            lo=max(z,s-maxb); hi=min(maxb,s//2)
            if lo>hi: continue
            b=nz[np.searchsorted(nz,lo):np.searchsorted(nz,hi,side='right')]; a=s-b
            sel=cnt[a]>0; a=a[sel]; b=b[sel]
            if not len(a):continue
            mult=np.where(a==z,1,np.where((a==b)|(b==z),3,6))
            hw=cnt[a]*cnt[b]*int(cnt[z])*mult
            H=int(hw.sum()); C=int(Ccnt[cap]); W=int(less[z])-C
            assert H>0 and W>=0 and 6*F**3<2**63
            cold=coldpoly(C,W,n,L)
            hist[s+z]+=H*cold
            groups.append((z,s,cap,a,b,hw,H,C,W))
    K=sum(hist.values()); N=math.comb(128,3)*K
    assert K>0
    scale=2**24; cur=0; fq=[]
    for i in range(3*maxb+margin+2):
        cur+=hist[i]; fq.append((cur*scale+K-1)//K)
    assert cur==K
    fq=np.array(fq,dtype=np.int64); num=0
    # If a cross-address candidate uses a cold coordinate, score <= (S-256)u,
    # vs target >= (S-255)u. Otherwise it uses three signed hot/warm coords.
    # A candidate with bins summing to b scores strictly below (b+3)*step*u.
    # Hence conflict requires target bin sum <= b+2+256/step (8200/u < 1).
    for z,s,cap,a,b,hw,H,C,W in groups:
        if not W:continue
        w=cnt[cap:z].copy(); w[0]=int(less[cap+1])-C
        assert int(w.sum())==W
        wr=np.array([1],dtype=np.int64)
        for r in range(1,L+1):
            assert 3*W**r*scale<2**63
            wr=np.convolve(wr,w)
            off=r*cap+margin
            # Only compute the range of correlations actually needed.
            idx=(np.r_[s,a+z,b+z] if r==1 else np.r_[a,b,z] if r==2 else np.array([0]))+off
            low,high=int(idx.min()),int(idx.max())
            lookup=np.correlate(fq[low:high+len(wr)],wr,mode='valid')
            off-=low
            if r==1: hc=sum(int(x)*int(y) for x,y in zip(hw,lookup[s+off]+lookup[a+z+off]+lookup[b+z+off]))
            elif r==2: hc=sum(int(x)*int(y) for x,y in zip(hw,lookup[a+off]+lookup[b+off]+lookup[z+off]))
            else: hc=H*int(lookup[off])
            assert hc>=0
            num+=hc*math.comb(n,r)*coldpoly(C,W,n-r,L-r)
    return N,K,num,scale,len(groups)

def certify(N,K,num,scale):
    # Round conservatively to rational denominators, avoiding huge rational logs.
    den=10**10; f_lo=Q(N*den//F**128,den)
    abar=Q(T,A)*(1+2*Q(num,K*scale))+Q(T,N)
    a_hi=Q(math.ceil(abar*den),den)
    assert 0<f_lo<=Q(N,F**128) and abar<=a_hi<1
    lf,uf=ln_bounds(F); lF,_=ln_bounds(f_lo); kloss=-lF/l2
    results={}
    for t in (2**17,2**19,2**20):
        a=a_hi*t/T; _,u1a=ln_bounds(1-a)
        dloss=(1+(1-a)/a*u1a)/l2
        assert 2*t*2**128<=F**128
        B0lo=256*t*lf/u2-(Q(t)+Q(1,2))*(t.bit_length()-1)+(Q(t)-1-Q(1,12*t))/u2
        B=math.ceil(B0lo-t*(kloss+dloss)-1)
        results[str(t)]=B
    return {'F_lower':str(f_lo),'a_upper':str(a_hi),'F_approx':float(f_lo),'a_approx':float(a_hi),'cross_approx':float(Q(num,K*scale)),'bits':results}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--steps',nargs='+',type=int,default=[256,128,64,32]);p.add_argument('--threshold',type=int,default=80896);p.add_argument('--out',default='R6_C_refined_results.json');args=p.parse_args()
    out=[]
    for step in args.steps:
        start=time.monotonic(); N,K,num,scale,g=count(step,args.threshold); res=certify(N,K,num,scale)
        res.update(step=step,threshold=args.threshold,groups=g,seconds=round(time.monotonic()-start,3),N=str(N),K=str(K),conflict_numerator=str(num),conflict_scale=scale)
        out.append(res)
        with open(args.out,'w') as f:json.dump(out,f,indent=2)
        print({k:v for k,v in res.items() if k not in ('N','K','conflict_numerator')},flush=True)
