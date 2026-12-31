"""Build the compact acceptance table without discarding diagnostic runs."""
import csv
from cases import ROOT, RUNS
root = RUNS / 'initial'
root.mkdir(parents=True, exist_ok=True)
def read(name):
    path = root/(name+'.csv')
    if not path.exists():
        path = ROOT/'data'/path.name
    with path.open() as fp:
        return list(csv.DictReader(fp))
rows=read('five_point')
keep=[r for r in rows if r['job'] in ['center','validation'] or (r['job']=='refined' and r['unit']=='kbar')]
assert len(keep)==20
with (root/'acceptance.csv').open('w') as fp:
    w=csv.DictWriter(fp,fieldnames=keep[0].keys())
    w.writeheader()
    w.writerows(keep)
point=read('raw_points')
lines=['## 验收明细','']
for unit,unit_name,limit in [('eV/A','力，eV/Å',0.001),('kbar','面内应力，kbar',0.05)]:
    rr=[r for r in keep if r['unit']==unit]
    maximum=max(float(r['abs_error']) for r in rr)
    lines.extend([f'{unit_name}。共 {len(rr)} 组，最大绝对偏差 {maximum:.7g}，阈值 {limit}。','',
                  '| 作业 | 组别 | 步长 | 解析 | 五点 | 绝对偏差 |','| --- | --- | ---: | ---: | ---: | ---: |'])
    for r in rr:
        name=r['label'].split('_',1)[-1].replace('_mt_0d','').replace('_mt_2d','').replace('_center','')
        lines.append('| {} | {} | {} | {:.8f} | {:.8f} | {:.7g} |'.format(r['job'],name,r['h'],float(r['analytic']),float(r['five_point']),float(r['abs_error'])))
    lines.append('')
    assert maximum < limit
lines.append('表中组别依次为基组、盒型、长度或高度（Å）、净电荷和分量。cube 为分子，hex 为六方平板，rect 为正交平板。')
for batch in ['fd','refined','localized','density']:
    rr=[r for r in rows if r['label'].startswith(batch+'_') and r['raw_force_error']]
    if rr:
        lines.extend(['',f"单原子位移 {batch} 共 {len(rr)} 组，直接与去漂移打印值比较最大差 {max(float(r['abs_error']) for r in rr):.7g} eV/Å，与未去漂移力比较最大差 {max(float(r['raw_force_error']) for r in rr):.7g} eV/Å。"])
lines.extend(['',f"ABACUS 记录 {len(point)} 点，其中 {sum(r['converged']=='True' for r in point)} 点同时满足进程成功、SCF 收敛和总能齐备。"])
print('\n'.join(lines))
