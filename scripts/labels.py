"""Read both running logs and compare printed observables at their native precision."""
import csv,json,re

from cases import RUNS
base = RUNS / 'labels'
old,new='labels-old','labels-new'
rows=[]
values=[]
def parse(job,name):
    path=base/'raw'/('runs-'+job)/name
    spec=json.loads((path/'spec.json').read_text())
    meta=json.loads((path/'exit.json').read_text())
    t=(path/'OUT.MT/running_scf.log').read_text(errors='replace')
    assert meta['status']==0 and '#SCF IS CONVERGED#' in t,name
    e=float(re.findall(r'!FINAL_ETOT_IS\s+([-+.0-9Ee]+)',t)[-1])
    force={}
    stress={}
    raw={}
    for heading in re.finditer(r'^ #([^#\n]+)#\s*$',t,re.M):
        h=' '.join(heading[1].split())
        before=h.split(' (')[0]
        if before.lower().endswith('force'):
            lines=t[heading.end():].splitlines()
            force[before]=[float(v) for line in lines[4:4+len(spec['positions'])] for v in line.split()[-3:]]
            raw[before]=heading[1]
        if before.endswith('STRESS'):
            lines=t[heading.end():].splitlines()
            stress[before]=[float(v) for line in lines[4:7] for v in line.split()[-3:]]
    assert len(force['TOTAL-FORCE'])==12
    assert ('TOTAL-STRESS' in stress)==(spec['method']=='mt_2d')
    assert not {'MT STRESS','PCC STRESS'}.intersection(stress)
    assert ('PARTS OF STRESS:' in t)==(spec['tag']=='detail' and spec['method']=='mt_2d')
    energy_labels=re.findall(r'^\s+(E_(?:mt|pcc))\s+',t,re.M)
    if spec['method']=='none':
        assert not energy_labels
    else:
        assert set(energy_labels)=={'E_'+spec['method'].split('_')[0]}
    tags=re.findall(r'^\s*#(MT|PCC)\s+FORCE\b',t,re.M)
    return path,spec,e,force,stress,tags,raw,energy_labels
def diff(a,b):
    assert len(a)==len(b)
    return max([abs(i-j) for i,j in zip(a,b)]+[0])
def write(name,rows):
    with (base/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
for path in sorted((base/'raw'/('runs-'+new)).glob('*/exit.json')):
    name=path.parent.name
    op,os,oe,of,ost,ot,oraw,oel=parse(old,name)
    p,s,e,f,st,tags,raw,el=parse(new,name)
    for file in ['INPUT','STRU','KPT']:
        assert (op/file).read_bytes()==(p/file).read_bytes()
    label=s['method'].split('_')[0].upper()
    active=label!='NONE' and s['tag']=='detail'
    assert tags==([label] if active else []),(name,tags)
    assert ot==(['PCC'] if s['basis']=='pw' and s['tag']=='detail' else []),(name,ot)
    k=label+' FORCE'
    oldterm=of.get('PCC FORCE',[])
    term=f.get(k,[])
    if active:
        assert len(term)==12 and max(map(abs,term))>0
    if active and s['basis']=='pw':
        assert oldterm==term
    if s['tag']=='default':
        assert list(of)==list(f)==['TOTAL-FORCE']
    ordinary=lambda d:{k:v for k,v in d.items() if k not in ('PCC FORCE','MT FORCE')}
    assert ordinary(f)==ordinary(of),(name,'force mismatch')
    assert st==ost,(name,'stress mismatch')
    row=dict(label=name,basis=s['basis'],method=s['method'],detail=s['tag'],old_job=old,new_job=new,
             old_heading=oraw.get('PCC FORCE',''),new_heading=raw.get(k,''),energy_label=','.join(el),
             H1z=term[5] if term else '',old_ETOT=oe,new_ETOT=e,dE=abs(e-oe),
             dF=diff(of['TOTAL-FORCE'],f['TOTAL-FORCE']),
             dStress=diff(ost['TOTAL-STRESS'],st['TOTAL-STRESS']) if st else '',
             stress_labels=' / '.join(st))
    print(s['basis'],s['method'],s['tag'],ot,tags,row['H1z'],row['dE'],row['dF'],row['dStress'])
    rows.append(row)
    for key in ['TOTAL-FORCE',k,'TOTAL-STRESS']:
        if key not in f and key not in st: continue
        a=st.get(key,f.get(key))
        b=ost.get(key,of.get(key,oldterm))
        for j,val in enumerate(a):
            values.append(dict(label=name,part=key,row=j//3+1,col=j%3+1,old=b[j] if b else '',new=val))
assert len(rows)==14 and max(r['dE'] for r in rows)<1e-8
write('comparison.csv',rows)
write('components.csv',values)
