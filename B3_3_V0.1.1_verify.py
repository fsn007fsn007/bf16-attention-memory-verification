import math,json,random,itertools
from fractions import Fraction as F
from pathlib import Path
import mpmath as mp
import numpy as np
mp.mp.dps=100
T=2**20; d=128; raw=16*T*256; M=255*2**120; delta=F(1,2**133)
def pow2(p): return F(2**p) if p>=0 else F(1,2**(-p))
def bflegal(x):
 x=abs(F(x))
 if x==0:return True
 if x>M:return False
 p=x.numerator.bit_length()-x.denominator.bit_length()
 if x<pow2(p):p-=1
 return (x/pow2(max(-133,p-7))).denominator==1

def bf(x):
 a=np.asarray(x,dtype=np.float32); u=a.view(np.uint32); v=((u+np.uint32(0x7fff)+((u>>16)&1))&np.uint32(0xffff0000)).view(np.float32)
 return np.where(v==0,np.float32(0),v).astype(np.float32)

def alphabet(lo,hi,scale):
 a=[];s=[];phi=[F(0)]
 for p in range(lo,hi+1):
  for f in range(128):
   a.append((128+f)*pow2(p-7));s.append(-(255-f)*pow2(scale-p))
 assert all(bflegal(x) for x in a+s)
 for i in range(len(a)-1):
  assert a[i+1]>a[i] and s[i+1]>s[i]
  phi.append(phi[-1]+(s[i]+s[i+1])*(a[i+1]-a[i])/2)
 unit=pow2(scale-9)
 gaps=[(s[i+1]-s[i])*(a[i+1]-a[i])/2 for i in range(len(a)-1)]
 assert all((x/unit).denominator==1 for x in phi)
 assert min(gaps)==unit
 assert all(g==(2*unit if i%128!=127 else unit) for i,g in enumerate(gaps))
 assert -phi[-1]/unit <= (hi-lo+1)*97793
 return a,s,phi,unit

def log2(x):return mp.log(x,2)
def bound(C):
 # Certified analytic enclosure for falling factorial; numerical logs evaluated at 100 dps,
 # repeated at 150 below; not directed-rounding interval arithmetic.
 x=T*log2(C)-mp.loggamma(T+1)/mp.log(2)+T*d*log2(65279)
 err=-T*mp.log1p(-mp.mpf(T-1)/C)/mp.log(2)
 assert mp.ceil(x)==mp.ceil(x-err)
 b=int(mp.ceil(x));return {'bits':b,'MiB':float(mp.mpf(b)/2**23),'percent':float(mp.mpf(b)*100/raw),'gap_to_R1_percentage_points':None,'log2_code_size':float(log2(C)), 'ceiling_distance':str(mp.nstr(min(x-mp.floor(x),mp.ceil(x)-x),18)), 'falling_factorial_error_upper_bits':str(mp.nstr(err,8))}
def ceildiv(a,b):return (a+b-1)//b
def shell(E,extra):return ceildiv((256*E+extra)**d,d*255**2*4**(E-1)+1)
def pot(E,n=128):return ceildiv((128*E)**n,n*E*97793+1)
A,S,P,U=alphabet(-102,127,18); A2,S2,P2,U2=alphabet(-103,127,17)
assert 2*mp.mpf(M)*T*mp.exp(-256)<mp.power(2,-134)
# All feasible exponent windows, scale shift chosen largest legal q exponent.
# Include the subnormal tail relative to the chosen grid (a>=-126).
windows=[]
for a in range(-126,128):
 for b in range(a+1,129):
  E=b-a; shift=128-b; gap=pow2(shift+2*(a-7))
  if gap>=256:windows.append((E,a,b,shift))
maxE=max(x[0] for x in windows); assert maxE==117
bestE=max(set(x[0] for x in windows),key=lambda e:shell(e,255));assert bestE==91
# Exhaust all finite BF16 encodings; collapse negative zero.
bits=np.arange(65536,dtype=np.uint32); finite=bits[((bits>>7)&255)!=255]; values=(finite<<16).view(np.float32); canon=bf(values); assert len(np.unique(canon))==65279 and not np.any(np.signbit(canon[canon==0]))
assert np.all(canon==values)
# All finite numerical values in the two-winner sign-marker test.
markers=np.where(canon>=0,np.float32(-1),np.float32(1)); probe=bf((canon+markers)/np.float32(2));assert np.all(probe!=markers)
# Exhaust selected sphere scalar alphabets and power-of-two queries.
for E in [91,92,117]:
 a0=128-E; grid=pow2(a0-7)
 al=[i*grid for i in range(-127,128)]
 for j in range(E):
  al.extend(sgn*h*pow2(j)*grid for h in range(128,256) for sgn in [-1,1])
 assert len(set(al))==256*E+255 and all(bflegal(x) for x in al)
# Mirror cancellation is algebraic for all weights. Exercise exact rational weights
# and signed/extreme BF16 values; no approximation of exp is needed for this identity.
for sign in [-1,1]:
 b=sign*(1+F(1,256)); w1=F(2*sign);w2=sign*(2+F(1,64))
 assert all(bflegal(x) for x in [w1,w2]) and w1+w2==4*b
 for value in [F(0),delta,-delta,F(M),-F(M)]:
  assert bflegal(-value) and value-value+w1+w2==4*b

# R3 guard alphabet: full potential with restricted f; adjacent guarded boundary D in both directions.
a,s,p,u=alphabet(-34,59,18)
idx=[i for i in range(len(a)) if 8<=i%128<=119]; assert len(idx)==10528
Ds=[]
for i in range(93):
 l=128*i+119; r=128*(i+1)+8
 Ds.append((p[r]-p[l]-s[l]*(a[r]-a[l]),p[l]-p[r]-s[r]*(a[l]-a[r])))
assert len(set(Ds))==1
print('guard gaps',Ds[0]); gap=min(Ds[0]); assert gap>0
# Product and accum bounds. All positive magnitudes, exact products, normal throughout.
u32=F(1,2**24); gamma=127*u32/(1-127*u32)
selfmax=128*36672*2048; robust_gap=(1-u32)*((1-gamma)*gap-gamma*selfmax)
assert robust_gap>150
assert 128*61009*pow2(11+93)<pow2(127)
# Exact same-band and adversarial mixed-band checks; force scalar sequential FP32.
rng=random.Random(881); pairs=0; shell_checks=0; worst_slack=float('inf')
# Use permutation keys (guaranteed same potential) incl neighboring guard bands and extreme exponents.
def score(q,k):
 z=np.float32(0)
 for x,y in zip(q,k):z=np.float32(z+np.float32(x*y))
 return z
for trial in range(1600):
 if trial<400:
  i=trial%93; l=i*128+119;r=(i+1)*128+8
  xx=[l,r]+[i*128+8+(trial%112)]*126; yy=xx.copy(); yy[:2]=yy[:2][::-1]
 elif trial<800:
  xx=[8,93*128+119]+[8]*126; yy=xx[::-1]
 elif trial<1200:
  band=trial%94; xx=[band*128+rng.randrange(8,120) for _ in range(128)]; yy=xx.copy();rng.shuffle(yy)
 else:
  xx=rng.choices(idx,k=128);yy=xx.copy();rng.shuffle(yy)
 if xx==yy:continue
 q=np.array([float(s[i]) for i in xx],np.float32); k=np.array([float(a[i]) for i in xx],np.float32); k2=np.array([float(a[i]) for i in yy],np.float32)
 target=score(q,k); other=score(q,k2); z=np.float32(other-target)
 assert np.isfinite(target) and np.isfinite(other) and z<-150
 assert np.exp(z,dtype=np.float32)==0
 assert F(float(target))==sum(s[i]*a[i] for i in xx)
 if all(i//128==j//128 for i,j in zip(xx,yy)):assert F(float(other))==sum(s[i]*a[j] for i,j in zip(xx,yy))
 pairs+=1;worst_slack=min(worst_slack,-float(z))
# Explicit lift exact arithmetic random checks, digit and representation.
def lift(ids):
 W=int(-sum(P[i] for i in ids)/U); assert 0<=W<2**32
 bs=[(W>>(8*j))&255 for j in range(4)]
 return [A[i] for i in ids]+list(map(F,bs)),[S[i] for i in ids]+[U*256**j for j in range(4)]
for _ in range(100):
 x=rng.choices(range(len(A)),k=124);y=x.copy();y[0]=(y[0]+1)%len(A)
 k,q=lift(x);l,_=lift(y)
 assert all(bflegal(v) for v in k+q+l)
 assert sum(v*(w-z) for v,w,z in zip(q,k,l))>=512
# Marker values incl signed zero, extreme, subnormal; two winners.
for v in [0.,-0.,float(delta),-float(delta),float(M),-float(M),1.,-1.]:
 marker=np.float32(-1 if v>=0 else 1); out=bf(np.float32(np.float32(np.float32(v)+marker)/np.float32(2)))
 assert out!=marker and bf(np.float32(v))==v
assert not np.signbit(bf(-0.0))
# All baseline integer count smokes, preserved and rerun.
K=list(itertools.product(range(2),repeat=2)); V=[0,1,2]; ps=list(itertools.product(range(4),V))
def sig(h,qs):
 out=[]
 for q in qs:
  for c in sorted({sum(a*b for a,b in zip(q,k)) for k in K}):
   vs=[v for i,v in h if sum(a*b for a,b in zip(q,K[i]))==c];out.extend([len(vs),sum(vs)])
 return tuple(out)
counts=[]
for t in range(1,6):
 hs=list(itertools.combinations_with_replacement(ps,t));qs=[(1,0),(0,1)]; full=len({sig(h,K) for h in hs});proj=len({sig(h,qs) for h in hs});dp=[1]+[0]*t
 for _ in K:dp=[sum(dp[i-n]*(2*n+1) for n in range(i+1)) for i in range(t+1)]
 assert dp[t]==full
 states={(0,)*len(sig([],qs))}
 for _ in range(t):states={tuple(a+b for a,b in zip(z,sig([p],qs))) for z in states for p in ps}
 assert len(states)==proj;counts.append([t,len(hs),full,proj])
Cs={'original_euclidean':ceildiv(511**128,128*255**2+1),'audited_92_no_tail_conservative':ceildiv((256*92+1)**128,128*256**2*4**91+1),'audited_92_no_tail_sharper':shell(92,1),'sphere_92_tail':shell(92,255),'sphere_91_optimal':shell(bestE,255),'sphere_117_tail':shell(117,255),'guarded_R3':ceildiv(10528**128,128*94*97793+1),'explicit_lift':29440**124,'reciprocal_230':pot(230),'reciprocal_231':pot(231),'R1_exact':65279**128}
results={k:bound(v) for k,v in Cs.items()}; mp.mp.dps=150
assert all(bound(v)['bits']==results[k]['bits'] for k,v in Cs.items())
# Independent interval verification of integer ceilings using Robbins' strict factorial bounds.
mp.iv.dps=75; iv=mp.iv; t=iv.mpf(T); ln2=iv.ln(2)
base=(t+iv.mpf('0.5'))*iv.ln(t)-t+iv.ln(2*iv.pi)/2
lf_lo=base+1/(12*t+1); lf_hi=base+1/(12*t)
for name,C in Cs.items():
 c=iv.mpf(C); w=t*(iv.ln(c)+d*iv.ln(65279)); tail=t*iv.ln(1-(t-1)/c)
 lo=(w-lf_hi+tail)/ln2; hi=(w-lf_lo)/ln2
 b=results[name]['bits']; assert lo>b-1 and hi<b
 results[name]['interval_ceiling_verified']=True
opt=results['R1_exact']['bits'];assert opt==4273986870
# Upper multiset correction for R1; same ceiling.
m=65279**128;r=m
L0=T*log2(m*r)-mp.loggamma(T+1)/mp.log(2); uppererr=T*mp.log1p(mp.mpf(T-1)/(m*r))/mp.log(2)
assert mp.ceil(L0+uppererr)==opt
assert (t*iv.ln(iv.mpf(m*r))-lf_lo+t*iv.ln(1+(t-1)/iv.mpf(m*r)))/ln2<opt
for v in results.values():v['gap_to_R1_percentage_points']=float(mp.mpf(opt-v['bits'])*100/raw)
results['R2_mirror_H3T']=dict(results['R1_exact'])
report={'T':T,'d':d,'raw_bits':raw,'raw_MiB':512,'bounds':results,'shell_max_legal_E':maxE,'shell_optimal_E':bestE,'shell_opt_window_example':[37,128],'finite_BF16_patterns_checked':len(finite),'required_gap':str(mp.nstr(mp.log(2*mp.mpf(M)*T*mp.power(2,134)),25)), 'guard_gaps':[int(x) for x in Ds[0]],'guard_relative_gap_lower':float(robust_gap),'guard_adversarial_cases':pairs,'guard_smallest_observed_gap':worst_slack,'scalar_edges_checked':[len(A)-1,len(A2)-1,len(a)-1], 'guard_boundary_pairs_checked':len(Ds)*2,'lift_checks':100,'marker_checks':8,'exhaustive_marker_patterns':len(finite),'mirror_algebra_cases':10,'baseline_counts':counts,'R1_L_approx':str(mp.nstr(L0,35)), 'status':'Analytical proof under explicit contracts; CPU checks are not formal or production-kernel verification.'}
Path(__file__).with_name('B3_3_V0.1.1_results.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
