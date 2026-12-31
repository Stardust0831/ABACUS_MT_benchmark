"""Parse retained SCF logs, five-point stencils and the planar electrostatic profiles."""
import csv
import json
import math
import re
import sys
from collections import defaultdict
from cases import BOHR

from cases import RUNS
root = RUNS / 'initial'
HA = 27.211396
K = 1602.176634

def write_csv(name,rows):
    if not rows:
        return
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with (root / (name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,fieldnames=keys)
        w.writeheader()
        w.writerows(rows)

def extract(p,d):
    spec=json.loads((p/'spec.json').read_text())
    code=json.loads((p/'exit.json').read_text())
    row=dict(**code,**spec)
    row.pop('positions')
    row.pop('lattice')
    log = d/'running_scf.log'
    txt=log.read_text(errors='replace') if log.exists() else ''
    row['converged']=bool('#SCF IS CONVERGED#' in txt and '!FINAL_ETOT_IS' in txt and code['status']==0)
    nums=r'([-+0-9.eE]+)'
    if '!FINAL_ETOT_IS' not in txt:
        return row
    row['energy_eV']=float(re.findall(r'!FINAL_ETOT_IS\s+'+nums,txt)[-1])
    for key,label in [('nwave','Number of total plane waves'),('nrho','Number of plane waves')]:
        match=re.search(label+r'\s*=\s*(\d+)',txt)
        if match:
            row[key]=int(match[1])
    drift=re.search(r'Net force vector .*?=\s*\[([^]]+)\]',txt)
    if drift:
        row['drift_z']=float(drift[1].split(',')[-1])
    for name, pattern in [('correction_eV','E_(?:pcc|mt)'),('fermi_eV','E_Fermi'),('hartree_eV','E_Hartree'),('ewald_eV','E_Ewald'),('local_eV','E_localpp')]:
        hits=re.findall(r' +'+pattern+r' +'+nums+r' +'+nums,txt)
        if hits:
            row[name]=float(hits[-1][-1])
    if '#TOTAL-FORCE' in txt:
        lines=txt.split('#TOTAL-FORCE')[-1].splitlines()
        row.update(zip(['fx','fy','fz'],map(float,lines[5].split()[-3:])))
    if '#TOTAL-STRESS' in txt:
        lines=txt.split('#TOTAL-STRESS')[-1].splitlines()
        for i,axis in enumerate('xyz'):
            row.update(zip(['s'+axis+b for b in 'xyz'],map(float,lines[4+i].split()[-3:])))
    if ' Total dipole moment\n' in txt:
        dip=txt.split(' Total dipole moment\n')[-1].splitlines()[:3]
        for i,axis in enumerate('xyz'):
            row['dip_'+axis]=float(dip[i].split('=')[-1])-spec['q']*spec['positions'][0][i]/BOHR
    if (d/'eig_occ.txt').is_file():
        vals=[l.split() for l in (d/'eig_occ.txt').read_text().splitlines() if re.match(r'^\s*\d+\s+[-+.0-9]',l)]
        if vals:
            row['homo_eV']=max(float(v[1]) for v in vals if float(v[2])>0.1)
            row['lumo_eV']=min((float(v[1]) for v in vals if float(v[2])<0.1),default=None)
    if spec['shape'] in ['hex','rect']:
        L=spec['L']
        A=spec['volume']/L
        row['plane_gauge_eV']=row['energy_eV']
        row['sheet_field_eV_A']=2*math.pi*HA*BOHR*spec['q']/A
        if spec['method']=='mt_2d':
            row['plane_gauge_eV']-=math.pi*HA*BOHR*L*spec['q']**2/(2*A)
    return row

def profiles(p,row,profile):
    if not p.is_file():
        return
    import numpy as np
    with p.open() as f:
        next(f)
        next(f)
        atoms=int(next(f).split()[0])
        dims=[int(next(f).split()[0]) for i in range(3)]
        for i in range(atoms):
            next(f)
        v=np.fromstring(f.read(),sep=' ').reshape(*dims).mean(axis=(0,1))*HA/2
    L=row['L']
    z=np.arange(dims[2])*L/dims[2]-L/2
    for zz,vv in zip(z,v):
        profile.append(dict(job=row['job'],label=row['label'],z_A=zz,potential_eV=vv))
    for s,k in ((1,'plus'),(-1,'minus')):
        window=(s*z>0.26*L)&(s*z<0.36*L)
        slope,intercept=np.polyfit(z[window],v[window],1)
        row['slope_'+k]=float(slope)
        row['mean_'+k]=float(v[window].mean())
        row['residual_'+k]=float(slope-s*row['sheet_field_eV_A'])

def fd(rows):
    groups=defaultdict(dict)
    for r in rows:
        if r['mode']:
            groups[r['job'],r['label'].rsplit('_',1)[0] if not r['tag'] else r['label'].rsplit('_',2)[0]][r['step']]=r
    fdrows=[]
    for (job,label),pts in sorted(groups.items()):
        if len(pts)!=5 or not all(r['converged'] for r in pts.values()):
            print('incomplete',label)
            continue
        r=pts[0]
        v=[pts[i]['energy_eV'] for i in range(-2,3)]
        deriv=((v[0]-v[4])+8*(v[3]-v[1]))/(12*r['h'])
        force=r['mode'].startswith('f')
        factor=-1 if force else -K/r['volume']
        ana=r[r['mode'].split('_')[0]]
        fdval=deriv*factor
        err=abs(ana-fdval)
        raw_force=ana+r['drift_z']/(3+r['q']) if r['mode']=='fz' and 'drift_z' in r else None
        fdrows.append(dict(job=job,label=label,unit='eV/A' if force else 'kbar',h=r['h'],analytic=ana,five_point=fdval,
                           abs_error=err,three_point=(v[3]-v[1])/(2*r['h'])*factor,
                           force_before_drift_removal=raw_force,raw_force_error=abs(raw_force-fdval) if raw_force is not None else '',
                           wave_basis_counts='/'.join(str(pts[i].get('nwave','-')) for i in range(-2,3)),
                           **{'E'+str(i-2):val for i,val in enumerate(v)}))
        print(job,label,'%.8f %.8f %.4g'%(ana,fdval,err))
    write_csv('five_point',fdrows)

root.mkdir(parents=True, exist_ok=True)
rows=[]
profile=[]
for p in sorted((root/'raw').glob('runs-*/*/exit.json')):
    case=p.parent
    d=case/'OUT.MT'
    r=extract(case,d)
    if r['group'] in ('scan','precision') and r['converged'] and '--skip-profile' not in sys.argv:
        profiles(d/'potes.cube',r,profile)
    rows.append(r)
print('points',len(rows),'not converged',[r['label'] for r in rows if not r['converged']])
write_csv('raw_points',rows)
write_csv('vacuum',profile)
for group in set(r['group'] for r in rows):
    write_csv(group,[r for r in rows if r['group']==group])
fd(rows)
refs=[]
for p in sorted((root/'raw').glob('reference-*/*/log')):
    txt=p.read_text(errors='replace')
    shape,L,q=p.parent.name.split('_')
    v=re.findall(r'ENERGY\|.*?([-+0-9.]+)\s*$',txt,re.M)
    if v:
        refs.append(dict(job=p.parent.parent.name.removeprefix('reference-'),shape=shape,L=L,q=q,energy_Ha=float(v[-1]),energy_eV=float(v[-1])*HA,
                         converged='SCF run converged' in txt))
write_csv('reference',refs)
