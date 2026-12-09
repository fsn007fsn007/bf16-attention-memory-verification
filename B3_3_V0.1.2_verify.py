"""Theorem 11 exact-dyadic boundary audit and interval-enclosed counts.
Run with Python 3 and mpmath. Prior V0.1.1 verifier remains separate.
No real-exact softmax is simulated by floating-point underflow.
"""
from fractions import Fraction as F
from pathlib import Path
import json, random
import mpmath as mp
P=lambda e: F(2**e) if e>=0 else F(1,2**(-e))
delta=P(-133); M=255*P(120); mu=P(102); G=P(233)
def flog(x):
    p=x.numerator.bit_length()-x.denominator.bit_length()
    return p-(x<P(p))
def legal(x):
    x=abs(F(x))
    return x==0 or (x<=M and (x/P(max(-133,flog(x)-7))).denominator==1)
positive=[i*delta for i in range(1,128)]+[(128+f)*P(p-7) for p in range(-126,128) for f in range(128)]
A=[-x for x in reversed(positive)]+[F(0)]+positive
assert len(A)==65279 and all(legal(x) for x in A)
R=[x for x in A if abs(x)<P(98)]; assert len(R)==57599
address=[x for x in A if abs(x)>=P(124)]; assert len(address)==1024
assert all(legal(x/2) and (x/P(117)).denominator==1 for x in address)
D=5*(2040**2-128**2)+1; C=(1024**5+D-1)//D
assert (D,C)==(20726081,54322856)
# A restricted coordinate can have either sign, including endpoints.
rmax=R[-1]
# Every adjacent difference in the full finite BF16 alphabet; all distinct
# difference magnitudes suffice to verify the dyadic scale-selection identities.
diffs={y-x for x,y in zip(A,A[1:])}
endpoints=[F(0),delta,-delta,M,-M,rmax,-rmax]+[sgn*(128+f)*P(p-7) for p in (-126,-125,-103,-34,-1,0,1,59,97,98,102,124,126,127) for f in (0,1,126,127) for sgn in (-1,1)]
diffs.update(abs(x-y) for x in endpoints for y in endpoints if x!=y)
rng=random.Random(11012)
diffs.update(abs(x-y) for x,y in (rng.sample(A,2) for _ in range(4096)))
count=0
for diff in diffs:
    a=mu*diff; nu=P(min(127,flog(diff))); Y=P(flog(a/(2*nu)))
    assert legal(nu) and legal(Y) and legal(mu)
    assert P(102)<=a/nu<P(104) and nu*P(98)<=a/16
    assert a/4<nu*Y<=a/2
    for x,xp in ((-rmax,rmax),(rmax,-rmax),(F(0),F(0))):
        assert a+nu*x-nu*Y>=7*a/16
        assert nu*Y-nu*xp>3*a/16
        count+=1
# Concrete same-address, different-payload probes with both reserved indices.
# Scores are exact Fractions; other addresses are signed/permuted shell members.
addr=[P(124),129*P(117),P(125),P(126),P(127)]
other=[-addr[0],*addr[1:]]
assert all(x in address for x in addr+other)
assert sum(x*x for x in addr)==sum(x*x for x in other)
assert sum(x*(x-y)/2 for x,y in zip(addr,other))>=G
reserved=(0,1); probes=0
for j in (0,1,2,122):
    ell=next(i for i in reserved if i!=j)
    pool=R if j in reserved else A
    for lo,hi in [(pool[0],pool[-1]),(F(0),delta),(-delta,F(0)),(P(97),P(97)+P(90))]:
        assert lo in pool and hi in pool
        a=mu*(hi-lo); nu=P(min(127,flog(hi-lo))); Y=P(flog(a/(2*nu)))
        for xell,xpell in ((-rmax,rmax),(rmax,-rmax)):
            x=[F(0)]*123; xp=x.copy(); y=x.copy(); z=x.copy()
            x[j]=hi;xp[j]=lo;y[j]=lo;z[j]=pool[-1]
            x[ell]=xell;xp[ell]=xpell;y[ell]=Y;z[ell]=rmax
            q=[v/2 for v in addr]+[F(0)]*123;q[5+j]=mu;q[5+ell]=nu
            assert all(legal(t) for t in q+addr+x+xp+y+other+z)
            dot=lambda k:sum(i*l for i,l in zip(q,k))
            sa,sb,ss,sz=map(dot,(addr+x,addr+xp,addr+y,other+z))
            assert sa-ss>=7*a/16 and ss-sb>3*a/16 and min(sa,sb)-sz>P(232)
            probes+=1
# All adjacent pairs have a distinct midpoint and separation at least delta.
# Direction/sign of witness follows analytically from tanh monotonicity.
assert all(y-x>=delta and x<(x+y)/2<y for x,y in zip(A,A[1:]))
assert A[-1]-A[-2]==P(120) and A[1]-A[0]==P(120)
# tanh(t/2)>=t/3 on [0,1] follows from tanh(u)>=u-u^3/3 for 0<=u<=1/2.
# With t=3*2^-35 the lower bound is delta*t/6 = 2^-169.
assert delta*3*P(-35)/6==P(-169)
# e^-x < 2^-x for x>0, so no transcendental underflow is used.
assert P(228)>149+173 and P(232)>149+169
expected={17:527479859,19:2108868139,20:4216680341}; rows={}
for prec in (80,120):
    mp.mp.dps=prec
    for p,B in expected.items():
        T=2**p
        L=(mp.loggamma(C+1)-mp.loggamma(T+1)-mp.loggamma(C-T+1))/mp.log(2)+T*(249*mp.log(65279,2)+2*mp.log(57599,2))
        assert int(mp.ceil(L))==B
        rows[str(T)]={'bits':B,'MiB':str(mp.nstr(mp.mpf(B)/2**23,20)), 'percent':str(mp.nstr(mp.mpf(100)*B/(4096*T),20)), 'fractional_part':str(mp.nstr(L-mp.floor(L),20))}
# Directed interval arithmetic and strict Robbins factorial enclosures.
iv=mp.iv;iv.dps=75
for p,B in expected.items():
    T=2**p
    def fact(n):
        t=iv.mpf(n);b=(t+iv.mpf('0.5'))*iv.ln(t)-t+iv.ln(2*iv.pi)/2
        return b+1/(12*t+1), b+1/(12*t)
    cl,ch=fact(C);tl,th=fact(T);rl,rh=fact(C-T)
    payload=T*(249*iv.ln(65279)+2*iv.ln(57599))
    lo=(cl-th-rh+payload)/iv.ln(2);hi=(ch-tl-rl+payload)/iv.ln(2)
    assert lo>B-1 and hi<B
    rows[str(T)]['interval_ceiling_verified']=True
out={'theorem':11,'contract':'R2 H=1; unscaled and standard exact scaling','address_shell_upper':D,'address_count_certificate':C,'finite_numeric_values_checked':len(A),'address_values_checked':len(address),'reserved_values':len(R),'distinct_differences_checked':len(diffs),'exact_scale_and_reserved_endpoint_checks':count,'concrete_payload_probes':probes,'adjacent_value_pairs_checked':len(A)-1,'rows':rows,'R3_new_claim':False,'novelty_audit':'pending for Theorem 11','scope':'Exact-dyadic checks and interval ceiling verification; no simulated real-exact softmax or GPU tests.'}
Path(__file__).with_name('B3_3_V0.1.2_theorem11_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
