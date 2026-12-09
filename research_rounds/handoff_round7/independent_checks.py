"""Independent finite checks of the essential-face theorem and midpoint triple witness."""
import numpy as np,itertools,json,math,pathlib
p=pathlib.Path(__file__).resolve().parent
# Every ternary 3-cube / Boolean 4-cube: if m coordinates are essential,
# then a fully essential k-face exists for every k<=m.
def check_faces(r,alphabet):
    g=np.array(list(itertools.product(alphabet,repeat=2**r)),dtype=np.int8)
    idx=np.arange(2**r);m=sum((g!=g[:,idx^(1<<j)]).any(axis=1) for j in range(r))
    for k in range(1,r+1):
        found=np.zeros(len(g),dtype=bool)
        for dirs in itertools.combinations(range(r),k):
            rest=[j for j in range(r) if j not in dirs]
            for a in range(2**len(rest)):
                x=sum(((a>>i)&1)<<j for i,j in enumerate(rest))
                face=np.array([x+sum(((v>>i)&1)<<j for i,j in enumerate(dirs)) for v in range(2**k)])
                f=g[:,face];ii=np.arange(2**k)
                found|=np.logical_and.reduce([(f!=f[:,ii^(1<<j)]).any(axis=1) for j in range(k)])
        assert np.all(found==(m>=k))
    return len(g)
fc=[check_faces(3,[-1,0,1]),check_faces(4,[0,1])]
# All 128^3 marker triples, with each selected large mantissa and both small mantissas.
res=json.loads((p/'order_cert_results.json').read_text());tested=0
bf=lambda f:(f.view(np.uint32)+np.uint32(0x7fff)+((f.view(np.uint32)>>16)&1))>>16
for m in range(128,256):
    nb=int(res['large_witnesses'][str(m)]['numerator_bits'],16);n=np.array(nb,dtype=np.uint32).view(np.float32)
    s=np.array([int(res['small_witnesses'][str(m)][str(j)]['numerator_bits'],16) for j in range(128,256)],dtype=np.uint32).view(np.float32)
    a=s[:,None];b=s[None,:]
    small_first=np.float32(n+np.float32(a+b));large_first1=np.float32(np.float32(n+a)+b);large_first2=np.float32(np.float32(n+b)+a)
    assert np.all(bf(small_first)==(nb>>16)+1)
    assert np.all(bf(large_first1)==nb>>16) and np.all(bf(large_first2)==nb>>16)
    tested+=128**2
# Independently verify selectors: 500 target triples, against all 14,641 polynomials.
rng=np.random.default_rng(71209);coeff=np.array(list(itertools.product(range(11),repeat=4)),dtype=np.int16);x=np.arange(10,dtype=np.int16)
code=(coeff@np.stack([x**i%11 for i in range(4)]))%11
for _ in range(500):
    t=rng.choice(len(code),3,replace=False);target=code[t]
    legal=(code[:,None,:]==target[None,:,:]).any(axis=1).all(axis=1)
    assert np.array_equal(np.flatnonzero(legal),np.sort(t))
    for j in range(3):assert np.all(target[j]!=target[np.arange(3)!=j],axis=0).sum()>=4
out={'essential_face_arrays':fc,'marker_triples_all_tree_outcomes':tested,'selector_triples':500,'selector_records':len(code)}
(p/'independent_checks_results.json').write_text(json.dumps(out,indent=2));print(out)
