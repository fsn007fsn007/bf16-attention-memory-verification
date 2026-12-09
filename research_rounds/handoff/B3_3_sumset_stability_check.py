"""Check the supplied exact counts and optionally recompute the finite certificates."""
import argparse,json
from pathlib import Path
from B3_3_sumset_interval_automaton import count
from B3_3_sumset_interval_automaton_v1 import count as direct
from B3_3_sumset_automaton import count as independent, brute
P=Path(__file__).resolve().parent
ap=argparse.ArgumentParser()
ap.add_argument('--recompute',action='store_true',help='Recompute all n=1..32 and n=65')
ap.add_argument('--cross-check',action='store_true',help='Cross-check direct interval recurrence at n=28,29,32 and min-cost automaton at n=1..4')
a=ap.parse_args()
payload=json.loads((P/'B3_3_sumset_interval_results.json').read_text())
rows={r['n']:r for r in payload['BF16']}
M=255*2**253; g=2**253
h=94337018207344070773941251871651506233767859892719384102282950928143758375876225
assert 32*255<65*127
assert set(range(1,33))<=rows.keys() and 65 in rows
for n,r in rows.items():
    c=int(r['cardinality']); assert c%2==1 and r['bits']==(c-1).bit_length()
    if n>=29:assert c==2*n*M+1-2*h
assert int(rows[28]['cardinality'])!=2*28*M+1-2*h
assert (2*32*M+1-int(rows[32]['cardinality']))//2==h
assert (2*65*M+1-int(rows[65]['cardinality']))//2==h
print('Stored cardinalities and stability arithmetic: PASS')
if a.recompute:
    for n in [*range(1,33),65]:
        c,_,_=count(8,261,n)
        assert c==int(rows[n]['cardinality']),n
        print('exact recomputation',n,'PASS',flush=True)
if a.cross_check:
    for n in (28,29,32):
        c,_,_=direct(8,261,n);assert c==int(rows[n]['cardinality'])
        print('direct interval',n,'PASS',flush=True)
    for n in (1,2,3,4):
        c,_=independent(8,261,n);assert c==int(rows[n]['cardinality'])
        print('independent min-cost',n,'PASS',flush=True)
    k=0
    for p in range(1,5):
        for B in range(p,min(9,p+5)):
            for n in range(1,4):
                c,_,_=count(p,B,n);d,_=independent(p,B,n);assert c==d==brute(p,B,n);k+=1
    print('small-format checks',k,'PASS')
print('All requested checks passed. The all-n conclusion also uses the fringe proof in the report.')
