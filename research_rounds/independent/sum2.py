# Independent |2F| via 2-adic valuation partition. Units 2^-133. value = m*2^t, m odd signed, |m|<256, |m|2^t<=M.
import numpy as np
M=255*2**253
def ms(t):  # legal signed odd mantissas at trailing exponent t
    r=[m for m in range(1,256,2) if m*2**t<=M]
    return np.array(r+[-m for m in r],dtype=np.int64)
MS=[ms(t) for t in range(262)]
assert sum(len(x) for x in MS)==65278
total=1 # zero
G=53
for v in range(262):
    b=MS[v]
    keys=[b.copy()]  # a+0
    big=0
    for t in range(v+1,262):
        a=MS[t]
        if len(a)==0: continue
        g=t-v
        if len(b)==0: break
        if g<=G:
            keys.append(((a[:,None]<<g)+b[None,:]).ravel())
        else:
            big+=len(a)*len(b)
    for e in range(max(0,v-10),v):  # same-exponent pairs with valuation v
        a=MS[e]
        if len(a)==0: continue
        s=(a[:,None]+a[None,:]).ravel()
        s=s[s!=0]
        k=v-e
        sel=s[(s % (1<<k)==0) & ((s>>k)%2!=0)]
        keys.append(sel>>k)
    u=np.unique(np.concatenate(keys))
    assert np.all(u%2!=0)
    total+=len(u)+big
print(total)
