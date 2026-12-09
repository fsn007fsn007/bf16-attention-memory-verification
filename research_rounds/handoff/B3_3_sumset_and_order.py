import itertools as it, math, json
import numpy as np
# F_{p,B}={0} U { +/- odd*2^e: odd<2^p, e>=0, bit_length(odd)+e<=B}
def exact_two(p,B):
    odds=list(range(1,2**p,2)); E={o:B-o.bit_length() for o in odds if o.bit_length()<=B}
    odds=list(E)
    # Equal valuations. Odd part of sum/difference is always <=2^p-1.
    for a in odds:
        for b in odds:
            lim=B-max(a.bit_length(),b.bit_length())
            for v in (a+b,abs(a-b)):
                if not v:continue
                s=(v&-v).bit_length()-1; w=v>>s
                E[w]=max(E.get(w,-1),lim+s)
    # d>=p+1 is unique because residues +/- a modulo 2^(p+1) are disjoint.
    # d>=2p+1 has w>2^(2p)-1, beyond all d<=p results.
    cut=2*p
    for d in range(1,min(B-1,cut)+1):
        for b in odds:
            for a in odds:
                lim=B-max(a.bit_length(),b.bit_length()+d)
                if lim<0:continue
                for w in (a+(b<<d),abs(a-(b<<d))):
                    E[w]=max(E.get(w,-1),lim)
    tail=0
    for d in range(cut+1,B):
        for b in odds:
            lim=B-b.bit_length()-d
            if lim>=0:tail+=2*len(odds)*(lim+1)
    return 1+2*(sum(v+1 for v in E.values())+tail),len(E),tail
for p in range(1,6):
    for B in range(p, min(2*p+5,12)):
        F={0}|{s*o*2**e for s in [-1,1] for o in range(1,2**p,2) for e in range(B-o.bit_length()+1)}
        a=len({x+y for x in F for y in F});b=exact_two(p,B)[0];assert a==b,(p,B,a,b)
print('small formats exact comparison passed')
count,head,tail=exact_two(8,261)
print('BF16 |2F|',count,'head odd parts',head,'tail positive values',tail,'bits',math.ceil(math.log2(count)))
# All three possible two-leaf subtrees and all six permutations; coordinate that preserves 1 determines isolated leaf.
L=np.float32(2**30); V=np.array([[1,L,L],[L,1,-L],[-L,-L,1]],dtype=np.float32)
results={}
for pair in [(0,1),(0,2),(1,2)]:
    iso=3-sum(pair); outcomes=set()
    for perm in it.permutations(range(3)):
        W=V[list(perm)]; res=np.float32(np.float32(W[pair[0]]+W[pair[1]])+W[iso])/np.float32(3);outcomes.add(tuple(map(float,res)))
    results[str(pair)]=sorted(outcomes)
    assert len(outcomes)==3
print(results)
with open('./B3_3_sumset_and_order_results.json','w') as f:json.dump({'BF16_2F':count,'head_odd_parts':head,'tail_positive_values':tail,'bits':math.ceil(math.log2(count)),'order_outcomes':results,'small_format_validation':'all p=1..5, B=p..min(2p+4,11)'},f,indent=2)
