# Certificate of fourth distance, and exact finite essential-coordinate hierarchy.
import numpy as np, mpmath as mp, itertools, math, subprocess, pathlib,json
from fractions import Fraction
p=pathlib.Path(__file__).resolve().parent
mp.mp.dps=60; mp.iv.dps=50; iv=mp.iv
I=iv.mpf
def tanh(x):
    z=iv.exp(2*x);return (z-1)/(z+1)
def lower(x): return float(x.a)-1e-13
def upper(x): return float(x.b)+1e-13
def mid(x):return (float(x.a)+float(x.b))/2
alpha=1/iv.sqrt(I(128));rho=tanh(16*alpha);t0=I('16.1875')**2
lam=alpha/(iv.sqrt(t0)*(iv.exp(2*alpha*iv.sqrt(t0))-iv.exp(-2*alpha*iv.sqrt(t0)))/2)
# lambda = alpha / (sqrt(t0) * sinh(2 alpha sqrt(t0)))
assert 0<lower(lam)<upper(lam)<.001
# all grid inputs are enclosed to <1e-13 by the 50-digit intervals.
rows=[]
for i in range(577):
    u=I(i)/8; x=tanh(alpha*u); e=iv.exp(-lam*u*u)
    assert upper(x)-lower(x)<1e-11 and upper(e)-lower(e)<1e-11
    rows.append((mid(x),mid(e)))
subprocess.run(['g++','-O3','-std=c++17',str(p/'cube_grid.cpp'),'-o',str(p/'cube_grid')],check=True)
raw=str(len(rows))+'\n'+'\n'.join(f'{x:.17g} {e:.17g}' for x,e in rows)+'\n'
out=subprocess.check_output([str(p/'cube_grid')],input=raw.encode()).decode().splitlines()
grid={k:float(line.split()[0]) for k,line in zip((2,3),out)}
# Inputs and intermediates have bounded magnitudes <= 16; fewer than 50 elementary operations
# in any single objective evaluation. The explicit 1e-9 padding covers all grid roundoff.
# Interpolation error: |second partial| < .08, as proved in report.
def bf_floor(x):
    b=int(np.float32(x).view(np.uint32))&0xffff0000
    f=lambda n:np.array(n,dtype=np.uint32).view(np.float32).item()
    return f(b) if f(b)<=x else f(b-65536)
def bf_next(x):return np.array(int(np.float32(x).view(np.uint32))+65536,dtype=np.uint32).view(np.float32).item()
def fill(r,u):
    n=r-len(u);E=Fraction(256*r)-sum(Fraction(x)**2 for x in u)
    lo=bf_floor(math.sqrt(float(E/n)));hi=bf_next(lo)
    j=min(n,max(0,int((E-n*Fraction(lo)**2)//(Fraction(hi)**2-Fraction(lo)**2))))
    v=[lo]*(n-j)+[hi]*j
    assert sum(Fraction(x)**2 for x in list(u)+v)<=256*r
    return v

def patterns(k):
    g=np.array(list(itertools.product([-1,0,1],repeat=2**k)),dtype=np.int8);idx=np.arange(2**k)
    essential=sum((g!=g[:,idx^(1<<j)]).any(axis=1) for j in range(k))
    g=g[essential==k]
    if k==2: mask=(np.sum(g==0,axis=1)==1)&(abs(g.sum(axis=1))==3)
    else: mask=(np.sum(g==0,axis=1)==2)&(abs(g.sum(axis=1))==6)&np.array([len(z:=np.flatnonzero(x==0))==2 and (int(z[0])^int(z[1]))==7 for x in g])
    return g,mask

def lower_all(r,k):
    g,mask=patterns(k);idx=np.arange(2**k);J=np.array([(-1)**int(i).bit_count() for i in idx]);best=np.zeros(len(g));candidates=[(16.,)*k]
    if k==2:candidates+=list(set(itertools.permutations((12.625,15.875))))
    else:candidates+=list(set(itertools.permutations((12.375,16.,16.))))+list(set(itertools.permutations((12.3125,16.125,16.125))))
    for u in candidates:
        rest=fill(r,u);R=I(1)
        for v in rest:R*=tanh(alpha*I(v))
        R/=rho**r
        W=np.array([[1.]])
        for v in u:
            t=tanh(alpha*I(v));a=(1+t)/2;b=(1-t)/2
            W=np.kron(W,np.array([[mid(a),mid(b)],[mid(b),mid(a)]]))
        # <=8 terms in dot, interval-to-double error and matrix ops <= 1e-10;
        # using 1e-8 conservative absolute normalized padding.
        best=np.maximum(best,np.max(abs((g*J)@W.T),axis=1)*mid(R)-1e-8)
    return {'count':len(g),'candidate_count':int(mask.sum()),'candidate_lower':float(best[mask].min()),'other_lower':float(best[~mask].min())}
res={'lambda':mid(lam),'grid_raw':grid,'rows':[]}
for r in (17,19,20):
    row={'r':r,'P':mid(rho**r)}
    for k in (2,3):
        C=tanh(alpha*iv.sqrt(t0))**(r-k)*iv.exp(lam*(256*r-(r-k)*t0))/rho**r
        assert upper(C)<3
        ub=upper(C)*(grid[k]+1e-9)+k*.08*(.125**2)/8
        row[f'k{k}']={**lower_all(r,k),'upper':ub}
    assert row['k2']['upper']<row['k3']['candidate_lower'],row
    assert row['k3']['upper']<row['k3']['other_lower'],row
    assert row['k3']['upper']<row['k2']['other_lower'],row
    res['rows'].append(row)
print(json.dumps(res,indent=2));(p/'cube_cert_results.json').write_text(json.dumps(res,indent=2))
