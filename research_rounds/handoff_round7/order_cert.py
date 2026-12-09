"""Positive single-coordinate order witness. Exact rational FP32 cell checks.
NumPy proposes witnesses; interval exp and rational cells certify them.
"""
import numpy as np, math, json, pathlib,itertools
from fractions import Fraction as Q
import mpmath as mp
p=pathlib.Path(__file__).resolve().parent
mp.iv.dps=60; iv=mp.iv; I=iv.mpf
STEP=Q(1,2**18)
def bits(x): return int(np.float32(x).view(np.uint32))
def frombits(i):return np.array(i,dtype=np.uint32).view(np.float32).item()
def rational(x):return Q(float(x))
def asiv(q):return I(q.numerator)/I(q.denominator)
def rnd_cell(b):
    z=rational(frombits(b)); lo=(z+rational(frombits(b-1)))/2; hi=(z+rational(frombits(b+1)))/2
    return lo,hi
def exact_product(wb,m,nb):
    v=rational(frombits(wb))*Q(m,128);l,h=rnd_cell(nb)
    assert (l<v<h) or ((v==l or v==h) and nb%2==0)
    return v
cache={}
def exp_cert(i):
    if i in cache:return cache[i]
    w=np.float32(math.exp(i*float(STEP)));b=bits(w);l,h=rnd_cell(b);e=iv.exp(asiv(i*STEP));assert e>asiv(l) and e<asiv(h),(i,b)
    cache[i]=b;return b
def bf16_chunks(i):
    assert i<0 and -i<2**24
    return [Q(-((-i>>j)&255),2**18)*2**j for j in (0,8,16)]
def is_bf16(q):
    if not q:return True
    f=np.float32(float(q));return Q(float(f))==q and bits(f)&65535==0

def verify_score(i):
    chunks=bf16_chunks(i); assert sum(chunks)==i*STEP
    for c in chunks: assert is_bf16(c*Q(1,2**80))
    assert -64 < i*STEP-14 < 0
    return chunks
xs=np.arange(-24*2**18,-20*2**18,dtype=np.int32);ws=np.exp(xs.astype(np.float64)*float(STEP)).astype(np.float32)
large={};small={};count=0;minratio=1.;maxratio=0.
for m in range(128,256):
    N=(ws*np.float32(m/128)).astype(np.float32); b=N.view(np.uint32)
    hits=np.flatnonzero((b&0x1ffff)==0x8000);assert len(hits)>0
    j=int(hits[0]);i=int(xs[j]);nb=int(b[j]);wb=exp_cert(i);exact_product(wb,m,nb);verify_score(i)
    assert nb&0x1ffff==0x8000
    n=rational(frombits(nb));u=rational(frombits(nb+1))-n
    large[m]={'score_units':i,'weight_bits':f'{wb:08x}','numerator_bits':f'{nb:08x}','candidate_count':len(hits)}
    table={}
    for m2 in range(128,256):
        y=round(math.log(float(u*Q(3,8)/Q(m2,128)))/float(STEP));s_wb=exp_cert(y);verify_score(y)
        s=np.float32(frombits(s_wb)*np.float32(m2/128));sb=bits(s);exact_product(s_wb,m2,sb)
        sr=rational(frombits(sb))/u;assert Q(3,10)<sr<Q(9,20)
        minratio=min(minratio,float(sr));maxratio=max(maxratio,float(sr));count+=1
        # The upper bound <1/2 ulp makes one addition vanish. Two terms
        # each >0.3 ulp have sum >0.6 ulp even after FP32 rounding.
        assert bits(np.float32(frombits(nb)+frombits(sb)))==nb
        assert bits(np.float32(frombits(nb)+np.float32(2*frombits(sb))))==nb+1
        table[m2]={'score_units':y,'weight_bits':f'{s_wb:08x}','numerator_bits':f'{sb:08x}'}
    small[m]=table
# Check the representative exact midpoint and tree witnesses.
assert large[128]['score_units']==-6281438
assert large[128]['numerator_bits']=='2e2c8000'
# All historical weights in all witnesses <= exp(-20). Denominator = 1.
assert iv.exp(-20)*3 < I(1)/2**26
# All scores assembled from at most three private eval symbols, plus 14 exact -1 terms.
# Pair-agreement of degree<=3 polynomials <=3. For target triple: 10>9,
# private symbols >=10-6=4, enough for 3 BF16 chunks.
from math import factorial
bounds=[]
for T in (2**17,2**19,2**20):
    groups=[11**4]*(T//(11**4));rem=T%(11**4)
    if rem:groups.append(rem)
    L=I(0);U=I(0)
    for n in groups:
        # Robbins bounds for factorial, valid n>=1.
        x=I(n);common=(x+I('0.5'))*iv.log(x)-x+iv.log(2*iv.pi)/2
        f_lo=(common+1/(12*x+1))/iv.log(2);f_hi=(common+1/(12*x))/iv.log(2)
        L+=f_lo-(n-n.bit_count());U+=f_hi-(1 if n>=2 else 0)
    lower_bits=math.ceil(float(L.a));upper_bits=math.ceil(float(U.b))
    bounds.append({'T':T,'groups':len(groups),'order_lower_bits':lower_bits,'restricted_order_upper_bits':upper_bits,'marker_plus_order_lower_bits':lower_bits+7*T})
res={'large_witnesses':large,'small_witnesses':small,'verified_products':count+128,'verified_distinct_exp_cells':len(cache),'min_small_to_ulp':minratio,'max_small_to_ulp':maxratio,'bounds':bounds}
(p/'order_cert_results.json').write_text(json.dumps(res,separators=(',',':')))
print(json.dumps({k:v for k,v in res.items() if k not in ['large_witnesses','small_witnesses']},indent=2))
