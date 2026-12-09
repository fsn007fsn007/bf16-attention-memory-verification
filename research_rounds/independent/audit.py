import sys, math
from fractions import Fraction as Q
import mpmath as mp
import numpy as np

# ---------- 1. exact single-coordinate oriented Bregman gaps, scale-free (c param) ----------
def levels(c, prange):
    A=[]; S=[]
    for p in prange:
        for f in range(128):
            A.append(Q(128+f)*Q(2)**(p-7)); S.append(Q(255-f)*Q(2)**(c-p))  # S = t >0
    P=[Q(0)]
    for i in range(1,len(A)):
        P.append(P[-1]+(S[i-1]+S[i])*(A[i]-A[i-1])/2)
    return A,S,P

for c in (18,15,14):
    A,S,P=levels(c,range(0,6))
    n=len(A); small={}; mn_far=None; mn_all=None
    for i in range(128*2,128*4):        # x in bands 2,3
        for j in range(n):
            if i==j: continue
            g=S[i]*(A[j]-A[i])-(P[j]-P[i])
            assert g>0
            mn_all=g if mn_all is None or g<mn_all else mn_all
            if abs(j//128-i//128)>=2:
                mn_far=g if mn_far is None or g<mn_far else mn_far
            if g<128:
                key=(int(g),abs(i-j),'bdry' if min(i,j)%128==127 and abs(i-j)==1 else 'inband')
                small[key]=small.get(key,0)+1
    print('c',c,'min gap',mn_all,'min |dp|>=2',mn_far,'claimed',127**2*2**(c-8),'gaps<128:',small)
    # unit check of potential increments
    u=Q(2)**(c-9)
    inc=[(P[k+1]-P[k])/u for k in range(128*2,128*3+1)]
    assert all(x.denominator==1 for x in inc); print('  P increments/unit: first',inc[0],'boundary',inc[127],'band total',sum(inc[:128]))

# ---------- 2. FP32 margins ----------
u=Q(1,2**24); g128=128*u/(1-128*u)
for c,S,small,far,cut in ((18,128*36672*2**11,1024,127**2*1024,2**34),(15,128*36672*2**8,128,127**2*128,2**31),(14,128*36672*2**7,128,127**2*64,2**30)):
    eta=Q(1,2**142)
    farm=(1-g128)*(S+far)-S-eta
    cutm=(1-g128)*cut-S-eta
    print('c',c,'S',S,'S<2^24*unit',S< 2**24*2**(c-7),'exact-branch gap',small,'far margin',float(farm),'C>=cut margin',float(cutm))
print('ln threshold -150 ln2 =',150*math.log(2))

# ---------- 3. float32 simulation: random trees, same-sign sums vs exact ----------
rng=np.random.default_rng(1)
def tree_sum(v,rng):
    v=list(v)
    while len(v)>1:
        k=rng.integers(len(v)-1); a=v.pop(k); b=v.pop(k); v.insert(k,np.float32(a+b))
    return v[0]
worst=0
for trial in range(3000):
    c=14
    px=rng.integers(-106,128,128); fx=rng.integers(0,128,128)
    py=np.clip(px+rng.integers(-1,2,128),-106,127); fy=rng.integers(0,128,128)
    t=[np.float32(-(255-int(f))*2.0**(c-int(p))) for p,f in zip(px,fx)]
    a=[np.float32((128+int(f))*2.0**(int(p)-7)) for p,f in zip(py,fy)]
    with np.errstate(all='ignore'):
        prods=[np.float32(ti*ai) for ti,ai in zip(t,a)]
        ex=sum(Q(-(255-int(fx_))*(128+int(fy_)))*Q(2)**(c-7+int(py_)-int(px_)) for fx_,fy_,px_,py_ in zip(fx,fy,px,py))
        s=tree_sum(prods,rng)
    if np.isinf(s): assert s<0; continue
    err=abs(Q(float(s))-ex)/abs(ex); worst=max(worst,err)
print('worst rel err',float(worst),'gamma127',float(127*u/(1-127*u)))

# ---------- 4. counts ----------
mp.mp.dps=60
def bits(N,T):
    # lower bound log2 binom(N,T) >= T log2(N-T+1) - log2 T!, log T! <= Robbins upper
    lt=(mp.mpf(T)+mp.mpf('0.5'))*mp.log(T)-T+mp.log(2*mp.pi)/2+mp.mpf(1)/(12*T)
    x=(T*mp.log(mp.mpf(N-T+1))-lt)/mp.log(2)+128*T*mp.log(65279)/mp.log(2)
    return x
def shell_count(E,prune,r=None,conc=True):
    d=128;L=128*E;P=E-1;tot=L**d
    can=(L-P)**d+d*P*(L-P)**(d-1) if prune else tot
    # exact per-coordinate distribution of U
    U=[97793*n+2*f*(510-f) for n in range(E) for f in range(128)]
    mu1=Q(sum(U),L); var1=Q(sum(x*x for x in U),L)-mu1**2
    mean=d*mu1;var=d*var1
    if not conc:
        return -(-can//(d*(max(U)-min(U))+1)),mean,var
    pts=(mean+r).__floor__()-(mean-r).__ceil__()+1
    mass=can-tot*var/(r*r)
    assert mass>0
    N=-(-mass.numerator//(mass.denominator*pts))
    return N,mean,var
for name,E,prune,r in (('230 fullrange',230,False,None),('233 fullrange',233,False,None),('233 conc',233,False,128895789),('234 canon conc',234,True,150752684),('234 canon fullrange',234,True,None)):
    N,mean,var=shell_count(E,prune,r,conc=r is not None)
    row=[]
    for T in (2**17,2**19,2**20):
        x=bits(N,T); b=int(mp.ceil(x)); row.append((T,b,float(100*mp.mpf(b)/(4096*T)),mp.nstr(x-mp.floor(x),8)))
    print(name,'mean',mean,'var',var,row)
