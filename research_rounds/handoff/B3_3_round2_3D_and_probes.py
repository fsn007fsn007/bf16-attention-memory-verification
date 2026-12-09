from pathlib import Path
HERE = Path(__file__).resolve().parent
import itertools, math, collections, json
import mpmath as mp
mp.mp.dps=100; mp.iv.dps=80
iv=mp.iv
out={}
B=97793; target=164348
sol=[f for f in itertools.combinations_with_replacement(range(128),3) if sum(2*x*(510-x) for x in f)==target]
assert len(sol)==24 and all(len(set(f))==3 for f in sol)
out['mantissa_triples']=sol

def fact_bounds(n):
    if n==0:return iv.mpf(0),iv.mpf(0)
    x=iv.mpf(n);a=(x+iv.mpf('0.5'))*iv.log(x)-x+iv.log(2*iv.pi)/2
    return a+1/(12*x+1),a+1/(12*x)
def binom_bound(N,T):
    a,b=fact_bounds(N);c,d=fact_bounds(T);e,f=fact_bounds(N-T)
    return a-d-f,b-c-e
for E,scale in [(231,'unscaled'),(227,'scaled')]:
    ps=3*(E-1)//2
    n=sum((-1)**j*math.comb(3,j)*math.comb(ps-j*E+2,2) for j in range(4) if ps-j*E>=0)
    N=n*144
    print(scale,'addresses',N,'exponent triples',n)
    out[scale]={'bands':E,'exponent_sum':ps,'address_count':N,'rows':[]}
    for T in (2**17,2**19,2**20):
        a,b=binom_bound(N,T)
        v=iv.mpf(T)*(252*iv.log(65279)+iv.log(65277))
        a=(a+v)/iv.log(2);b=(b+v)/iv.log(2)
        lo=mp.mpf(a.a._mpi_[0]);hi=mp.mpf(b.b._mpi_[1]);assert mp.ceil(lo)==mp.ceil(hi)
        row={'T':T,'bits':int(mp.ceil(lo)),'log2_lower':mp.nstr(lo,40),'log2_upper':mp.nstr(hi,40),'percent':float(100*mp.ceil(lo)/(4096*T))}
        out[scale]['rows'].append(row);print(row)
# all-subsets adaptive systematic raw-bit probe lower bound, one Boolean value per token.
T=2**20; g=math.ceil(T/100)
for t in [1,4,8,16,32,50]:
    p=mp.mpf(g*t)/T
    h=-p*mp.log(p,2)-(1-p)*mp.log(1-p,2)
    bits=max(0,int(mp.ceil(T*(1-h)))) if p<=mp.mpf('.5') else 0
    out.setdefault('systematic_entropy',[]).append({'T':T,'groups':g,'probes_per_group_query':t,'redundancy_bits_at_least':bits})
print('probe bound',out['systematic_entropy'])
# numerical check for midpoint witness with very tiny score gap and real arithmetic
mp.mp.dps=500
D=mp.mpf(2)**-133;M=mp.mpf(255)*2**120
# v, lower, upper all exact dyadic legal values; low/subnormal/binade boundary and near max
samples=[(mp.mpf(0),-D,D),(D,0,2*D),(-D,-2*D,0),(mp.mpf(1),mp.mpf(1)-mp.mpf(2)**-8,mp.mpf(1)+mp.mpf(2)**-7),(M-2**120,M-2*2**120,M)]
nchecks=0
for alpha,gap in [(mp.mpf(1),mp.mpf(512)),(1/mp.sqrt(128),mp.mpf(8192)/mp.sqrt(128))]:
    for v,down,up in samples:
        for bgH in [-M,-1,0,1,M]:
            for bgL in [-M,0,M]:
                w=down if bgH>=v else up
                midpoint=(v+w)/2
                # deliberately overbudgeted total relative loser weight: T*exp(-gap+1/16)
                z=mp.mpf(2)**20*mp.exp(-gap+mp.mpf(1)/16)
                qgap=alpha*D**2
                high=(v+w+z*bgH)/(2+z)
                low=(v+mp.exp(qgap)*w+z*bgL)/(1+mp.exp(qgap)+z)
                assert (high-midpoint)*(v-w)>0
                assert (low-midpoint)*(w-v)>0
                assert abs(high-midpoint)<D/2
                assert abs(low-midpoint)<abs(v-w)/2+D/2
                nchecks+=1
out['midpoint_numeric_checks']=nchecks
with open(str(HERE / 'B3_3_round2_3D_and_probes_results.json'),'w') as f:json.dump(out,f,indent=2)
