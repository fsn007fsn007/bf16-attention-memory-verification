"""Exact finite n-fold signed floating-alphabet sumset via determinized min-cost carries.
Reduced formats are cross-checked by exhaustive sumset construction. This is an
algorithm for general n, not a polynomial-time complexity claim.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import json,math

def count(p,B,n,limit=100000):
    # positive bitstrings of length L include 0. All nF magnitudes < 2^L.
    L=B+(n-1).bit_length(); states={((0,0),):1}; maxstates=1; cache={}
    for t in range(L):
        m=(1<<min(p,max(0,B-t)))-1
        # minimal term count for every signed sum of odd digits starting at t
        sums={0:0}
        if m:
            for k in range(1,n+1):
                for x in range(-k*m,k*m+1,2):sums.setdefault(x,k)
        ds=tuple(sums.items()); nxt=Counter()
        for state,mult in states.items():
            key=(m,state)
            if key not in cache:
                a=[{},{}]
                for c,k in state:
                    for s,j in ds:
                        if k+j>n:continue
                        x=c+s;b=x&1;c2=x//2; a[b][c2]=min(a[b].get(c2,n+1),k+j)
                cache[key]=tuple(tuple(sorted(a0.items())) for a0 in a if a0)
            for nextstate in cache[key]:nxt[nextstate]+=mult
        states=nxt;maxstates=max(maxstates,len(states))
        if len(states)>limit:raise RuntimeError(('state cap',t,len(states)))
    nonneg=sum(m for state,m in states.items() if any(c==0 for c,k in state))
    return 2*nonneg-1,maxstates

def brute(p,B,n):
    A={0}|{sgn*o*(1<<e) for o in range(1,1<<p,2) for e in range(max(0,B-o.bit_length()+1)) for sgn in (-1,1)}
    r={0}
    for _ in range(n):r={x+y for x in r for y in A}
    return len(r)
if __name__=='__main__':
    tests=[]
    for p in range(1,5):
        for B in range(p,min(9,p+5)):
            for n in range(1,4):
                a,s=count(p,B,n);b=brute(p,B,n);assert a==b,(p,B,n,a,b)
                tests.append(dict(p=p,B=B,n=n,count=a,maxstates=s))
    print('reduced checks',len(tests),flush=True)
    Path(__file__).with_name('B3_3_sumset_automaton_results.json').write_text(json.dumps({'tests':tests},indent=2))
