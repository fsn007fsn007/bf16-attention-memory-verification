# independent check of 20-bucket mirror certificate, units delta=2^-133
M=255*2**253
def legal(x):
    u=abs(x)
    if u==0: return True
    if u>M: return False
    while u%2==0: u//=2
    return u<256
A=[0]
for t in range(0,262):
    for m in range(1,256,2):
        v=m<<t
        if v<=M: A+= [v,-v]
A=sorted(set(A)); print(len(A))
Aset=set(A)
def rne(x2):  # x2 = exact value*2 (to handle midpoints) -> check tie direction for midpoint z in units
    pass
def expo(v):  # floor log2 |v| in real units
    return abs(v).bit_length()-1-133
buckets=[(-125,-999,-119,0)]+[(p,p-7,p+6,0) for p in range(-111,114,14)]+[(121,120,127,1),(121,120,127,-1)]
assert len(buckets)==20
cover={}
def inb(v,b):
    p,lo,hi,s=b
    if v==0: return b is buckets[0]
    e=expo(v)
    if not(lo<=e<=hi): return False
    return s==0 or (s>0)==(v>0)
bad=0;checks=0
def two(x):
    # exhaustive-ish: try greedy top 8 bits then remainder; also brute alternative if fails
    if legal(x): return True
    s=1 if x>0 else -1;u=abs(x)
    sh=max(0,u.bit_length()-8); a=(u>>sh)<<sh
    for aa in (a, a+(1<<sh)):
        if legal(aa) and legal(u-aa): return True
    return False
for v in A:
    bs=[b for b in buckets if inb(v,b)]
    assert len(bs)==1,(v,bs)
    p,lo,hi,s=bs[0]; sg=-1 if s<0 else 1
    for f in range(4):
        a=(128+f)<<(p-7+133); b=(129+f)<<(p-7+133)
        assert legal(a) and legal(b) and legal(2*a) and legal(2*b) and (a+b)%2==0
        assert a.bit_length()-1-133==p  # normal, binade p
        z=sg*(a+b)//2
        x=3*z-v; checks+=1
        if not two(x): bad+=1
print('checks',checks,'bad',bad)
# tie parity: f even -> lower mantissa even -> ties to a (toward smaller magnitude)
