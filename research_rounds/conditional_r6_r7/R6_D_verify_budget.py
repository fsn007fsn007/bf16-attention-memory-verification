import json, math
from collections import Counter
from R6_D_geometry import groups_exact,count_conflict,certify
S=79360; L=4; m=256; step=64
mapping={(z,s):l for z,s,l in json.load(open('R6_D_budget_map.json'))}
hist,groups=groups_exact(S,L,m,True,0,mapping); K=sum(hist.values()); N=math.comb(128,3)*K
print('counted',len(groups),flush=True)
K,num,scale=count_conflict(hist,groups,step,L,True,mapping); res=certify(N,K,num,scale)
res.update(threshold=S,margin=m,step=step,budget_histogram=dict(Counter(mapping.values())),N=str(N),K=str(K),conflict_numerator=str(num),conflict_scale=scale)
with open('R6_D_budget_results.json','w') as f:json.dump(res,f,indent=2)
print({k:v for k,v in res.items() if k not in ('N','K','conflict_numerator')},flush=True)
