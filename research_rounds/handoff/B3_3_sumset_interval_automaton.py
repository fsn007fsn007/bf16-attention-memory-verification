"""Exact interval-set carry automaton for the finite BF16 integer alphabet.
No rounding, enumeration of represented integers, or numerical approximations.
"""
from collections import Counter
from pathlib import Path
import json,time,sys

def merge(intervals):
    out=[]
    for a,b in sorted(intervals):
        if out and a<=out[-1][1]+1:
            out[-1]=(out[-1][0],max(b,out[-1][1]))
        else:out.append((a,b))
    return tuple(out)

def transition(state,M,b,n):
    result=[]
    for k in range(n+1):
        intervals=[]
        for m in range(min(k,1)+1 if M else 1):
            parity=(b-m)&1
            for lo,hi in state[k-m]:
                lo+=((parity-lo)&1); hi-=((hi-parity)&1)
                if lo<=hi:intervals.append(((lo-m*M-b)//2,(hi+m*M-b)//2))
        if M and k>=2:
            intervals.extend((a-M,c+M) for a,c in result[k-2])
        result.append(merge(intervals))
    return tuple(result)

def count(p,B,n):
    L=B+(n-1).bit_length(); states={tuple(((0,0),) for k in range(n+1)):1}; cache={}; maxstates=1;maxintervals=1
    for t in range(L):
        M=(1<<min(p,max(0,B-t)))-1; nxt=Counter()
        for state,num in states.items():
            key=(M,state)
            if key not in cache:
                cache[key]=tuple(z for b in [0,1] if (z:=transition(state,M,b,n))[-1])
            for z in cache[key]:nxt[z]+=num
        states=nxt;maxstates=max(maxstates,len(states));maxintervals=max(maxintervals,max(len(a) for state in states for a in state))
    nonnegative=sum(num for state,num in states.items() if any(a<=0<=b for a,b in state[-1]))
    return 2*nonnegative-1,maxstates,maxintervals

if __name__=='__main__':
    from B3_3_sumset_automaton import brute,count as independent
    tests=[]
    for p in range(1,5):
        for B in range(p,min(9,p+5)):
            for n in range(1,4):
                a,s,i=count(p,B,n);b=brute(p,B,n);c,_=independent(p,B,n);assert a==b==c
                tests.append(dict(p=p,B=B,n=n,count=a,maxstates=s,maxintervals=i))
    print('reduced tests',len(tests),flush=True)
    results=[]
    for n in (1,2,3,4,5,6,7,8,9,10,12,16,20,24,32,40,48,56,64,65,66):
        t=time.time();a,s,i=count(8,261,n)
        if n<=4: assert a==[0,65279,1991054079,37698007274239,496515485393031935][n]
        row={'n':n,'cardinality':str(a),'bits':(a-1).bit_length(),'maxstates':s,'maxintervals':i,'seconds':time.time()-t};results.append(row);print(row,flush=True)
        Path(__file__).with_name('B3_3_sumset_interval_results.json').write_text(json.dumps({'reduced_tests':tests,'BF16':results},indent=2))
