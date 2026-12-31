"""Read raw output from both revisions. Forces are in eV/angstrom."""
import csv, json, re
from cases import RUNS
root = RUNS / 'axis'
def write(file,rows):
    with (root/file).open('w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for row in rows for k in row)),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def read(p):
    s=json.loads((p/'spec.json').read_text())
    exit_info=json.loads((p/'exit.json').read_text())
    r={k:s[k] for k in ('label','basis','geometry','method','symmetry','step','h','cutoff','ranks')}
    r['axis']=s['axis'].replace('\n',' / ')
    r.update(exit_info)
    d=p/'OUT.MT'
    def content(path):
        return path.read_text(errors='replace') if path.exists() else ''
    text=content(d/'running_scf.log')
    warning=content(d/'warning.log')+content(p/'stdout')
    f=re.findall(r'^\s+(O1|H1|H2)\s+([-.0-9]+)\s+([-.0-9]+)\s+([-.0-9]+)\s*$',text,re.M)
    r['printed_force']=bool(f) or '#TOTAL-FORCE' in text
    r['axis_error']='symmetry must preserve the open axis' in warning
    r['converged']='#SCF IS CONVERGED#' in text and '!FINAL_ETOT_IS' in text
    r['point_group']=next(iter(re.findall(r'POINT GROUP = (\S+)',text)),'')
    r['nops']=next(iter(re.findall(r'SPACE GROUP OPERATIONS = (\d+)',text)),'')
    if r['converged']:
        r['energy']=float(re.findall(r'!FINAL_ETOT_IS\s+([-+.0-9eE]+)',text)[-1])
    for atom,*values in f:
        r.update({atom+c:float(x) for c,x in zip("xyz",values)})
    return r
rows=[read(file.parent) for file in sorted((root/'raw').glob('runs-*/*/exit.json'))]
write('raw_points.csv',rows)
new='axis-new'
old='axis-old'
tests=[r for r in rows if r['job']==new]
print('points',len(rows),'new',len(tests))
for r in tests:
    if r['status'] or not r['converged']:
        print(r['label'],r['status'],r['axis_error'],r['printed_force'])
def get(job,basis,g,sym,i=0):
    return next(r for r in rows if r['job']==job and r['label']==f'{basis}_{g}_mt_2d_sym{sym}_i{i}')
summary=[]
for basis in ('pw','lcao'):
    for g in ('mix','legal'):
        o=get(old,basis,g,1)
        ob=get(old,basis,g,0)
        n=get(new,basis,g,1)
        b=get(new,basis,g,0)
        p=[get(new,basis,g,0,i) for i in range(-2,3)]
        assert all(r['converged'] and not r['status'] for r in p)
        energies=[r['energy'] for r in p]
        e=energies
        fd=(e[4]-e[0]-8*(e[3]-e[1]))/(12*b['h'])
        for key in [a+c for a in ['O1','H1','H2'] for c in 'xyz']:
            row=dict(basis=basis,geometry=g,component=key,old_job=old,new_job=new,old_sym=o[key],old_off=ob[key],
                     old_delta=o[key]-ob[key],new_off=b[key],new_sym=n.get(key),new_delta=n[key]-b[key] if key in n else None)
            if key=='H1z':
                row.update({f'E{i-2}':v for i,v in enumerate(e)})
                row.update(h=b['h'],fd=fd,error_off=abs(b[key]-fd),error_old_sym=abs(o[key]-fd),
                           error_new_sym=abs(n[key]-fd) if key in n else None)
                print(basis,g,'H1z',o[key],ob[key],n.get(key),b[key],fd,row['error_off'],row['error_new_sym'])
            summary.append(row)
        r=max(summary[-9:],key=lambda t:abs(t['old_delta']))
        print('old max delta',r['component'],r['old_delta'])
write('forces.csv',summary)
