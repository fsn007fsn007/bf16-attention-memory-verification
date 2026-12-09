import bisect
from fractions import Fraction as Fr
from mpmath import mp
mp.dps=60
P=[]
for e in range(1,255):
    for m in range(128): P.append((1+Fr(m,128))*Fr(2)**(e-127))
u=Fr(2)**112; mm=65280; S=139259
hot=sorted(int(x/u) for x in P if x>8256*u and x<=mm*u)
hs=set(hot)
sums=set(); permag=0
cnt={}
for a in hot:
    for b in hot:
        for c in hot[bisect.bisect_left(hot,S-a-b):]:
            pass
# feasible sums: a+b+c>=S with all in hot
pair={}
for a in hot:
    for b in hot: pair[a+b]=pair.get(a+b,0)+1
fs=set()
for c in hot:
    for s2 in pair:
        if s2+c>=S: fs.add(s2+c)
print("feasible sums",len(fs),"hot list",len(hot))
# max choices of first magnitude given sum, and of second given sum & first
mx1=0;mx2=0
for s in fs:
    firsts=[a for a in hot if any((s-a-b) in hs for b in hot)]
    mx1=max(mx1,len(firsts))
print("max first-magnitude choices",mx1)
h2=lambda p: -p*mp.log(p,2)-(1-p)*mp.log(1-p,2)
e=mp.mpf('0.001'); A=8*(128*127*126//6); T=2**20
L=mp.mpf('4265693615.18773391919164')
B=L-A*h2(2*e)-T*(h2(e)+128*e*mp.log(65279,2)+2027*h2(2*e))
print(int(mp.ceil(B)), float(mp.ceil(B)/(4096*T)*100), "steps",27+125*16)
