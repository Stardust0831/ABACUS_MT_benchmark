"""Enumerate orthogonal signed permutations fixing the only oxygen modulo translations."""
from itertools import permutations, product
import csv,json
from cases import RUNS
root = RUNS / 'axis'
data=[]
for geom in ('mix','legal'):
    base=root/'raw'/'runs-axis-old'/('pw_'+geom+'_mt_2d_sym1_i0')
    coords=json.loads((base/'spec.json').read_text())['positions']
    v=[[round(a-b,6) for a,b in zip(q,coords[0])] for q in coords]
    start=len(data)
    for perm in permutations(range(3)):
        for signs in product([1,-1],repeat=3):
            rotated=[[s*p[j] for s,j in zip(signs,perm)] for p in v]
            if sorted(rotated)!=sorted(v):
                continue
            matrix=[[s*int(k==j) for k in range(3)] for s,j in zip(signs,perm)]
            data.append(dict(geometry=geom,matrix=str(matrix),map=str([1+v.index(a) for a in rotated]),
                             keeps_z=perm[2]==2))
    assert len(data)-start==4
assert sum(not r['keeps_z'] for r in data if r['geometry']=='mix')==2
assert all(r['keeps_z'] for r in data if r['geometry']=='legal')
with (root/'operations.csv').open('w') as f:
    w=csv.DictWriter(f,list(data[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(data)
