"""Read the new raw results and compare to immutable first-round records."""
import csv
import json
import math
import re
import numpy as np
from collections import defaultdict
from cases import BOHR

from cases import RUNS
root = RUNS / 'plane-zero'
Ry=13.605698
conv=1602.176634
def write(name,rows):
    with (root/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def old(name):
    with (root.parent/'initial'/name).open() as f:
        return list(csv.DictReader(f))
def profile(path,L):
    with path.open() as f:
        next(f)
        next(f)
        nat=int(next(f).split()[0])
        shape=[int(next(f).split()[0]) for _ in range(3)]
        for _ in range(nat):
            next(f)
        potential=np.fromstring(f.read(),sep=' ').reshape(*shape).mean(axis=(0,1))*Ry
    z=np.arange(shape[-1])*L/shape[-1]-L/2
    return z,potential
def electrons(path,volume):
    # chg_rhog_io.cpp uses two header records followed by Miller triplets
    # and one complex array per spin channel. Read the zero mode explicitly.
    with path.open('rb') as f:
        header=np.fromfile(f,'<i4',5)
        n=int(header[2])
        assert header[0]==header[4]==3 and header[3]==1
        f.seek(100)
        assert np.fromfile(f,'<i4',1)[0]==3*n
        miller=np.fromfile(f,'<i4',3*n).reshape(n,3)
        zero,=np.flatnonzero((miller==0).all(axis=1))
        assert np.fromfile(f,'<i4',1)[0]==3*n
        f.seek(4,1)
        rho=np.fromfile(f,'<c16',n)
        return rho[zero].real*volume/BOHR**3
def vacuum(z,v,L):
    values={}
    for sign,name in ((1,'plus'),(-1,'minus')):
        mask=(sign*z>0.26*L)&(sign*z<0.36*L)
        values['slope_'+name]=np.polyfit(z[mask],v[mask],1)[0]
        values['mean_'+name]=v[mask].mean()
    return values
def read(path):
    s=json.loads((path/'spec.json').read_text())
    e=json.loads((path/'exit.json').read_text())
    r={k:v for k,v in s.items() if k not in ['positions','lattice','translation']}
    r.update(e)
    d=path/'OUT.MT'
    log=d/'running_scf.log'
    text=log.read_text(errors='replace') if log.exists() else ''
    r['converged']=('#SCF IS CONVERGED#' in text and '!FINAL_ETOT_IS' in text and r['status']==0)
    if not r['converged']:
        warn=d/'warning.log'
        r['empty_pool']=warn.is_file() and 'nks == 0' in warn.read_text()
        return r
    r['energy_eV']=float(re.findall(r'!FINAL_ETOT_IS\s+([-+.0-9eE]+)',text)[-1])
    for name,pattern in [('nwave','Number of total plane waves'),('nrho','Number of plane waves')]:
        hit=re.search(pattern+r'\s*=\s*(\d+)',text)
        if hit:
            r[name]=int(hit[1])
    if '#TOTAL-FORCE' in text:
        r['fz']=float(text.rsplit('#TOTAL-FORCE',1)[-1].splitlines()[5].split()[-1])
        r['drift_z']=float(re.search(r'Net force vector .*?=\s*\[([^]]+)\]',text)[1].split(',')[-1])
        r['raw_fz']=r['fz']+r['drift_z']/len(s['positions'])
    if '#TOTAL-STRESS' in text:
        lines=text.rsplit('#TOTAL-STRESS',1)[-1].splitlines()
        for i,a in enumerate('xyz'):
            for b,num in zip('xyz',lines[4+i].split()[-3:]):
                r['s'+a+b]=float(num)
        for component in ['sxx','syy','sxy']:
            r['L'+component+'_N_m']=0.01*r['L']*r[component]
        assert max(abs(r[x]) for x in ['szx','szy','szz','sxz','syz'])<1e-9
    eig=d/'eig_occ.txt'
    if eig.exists():
        levels=[l.split() for l in eig.read_text().splitlines() if re.match(r'^\s*\d+\s+[-+.0-9]',l)]
        r['homo_eV']=max(float(l[1]) for l in levels if float(l[2])>0.1)
        r['lumo_eV']=min(float(l[1]) for l in levels if float(l[2])<0.1)
    if (d/'potes.cube').exists():
        z,v=profile(d/'potes.cube',s['L'])
        r.update(vacuum(z,v,s['L']))
        raw[r['label']]=(z,v)
        for zz,vv in zip(z,v):
            profiles.append(dict(job=r['job'],label=r['label'],z_A=zz,potential_eV=vv))
    return r

raw={}
profiles=[]
rows=[read(p.parent) for p in sorted((root/'raw').glob('runs-*/*/exit.json'))]
write('points.csv',rows)
write('profiles.csv',profiles)
failed=[r for r in rows if not r['converged']]
print('total',len(rows),'failed',[(r['label'],r['status'],r.get('empty_pool')) for r in failed])
assert all(r['group']=='pool' and r['empty_pool'] for r in failed)
write('pool.csv',[r for r in rows if r['group']=='pool'])
refs=old('scan.csv')+old('precision.csv')
def getold(r,method):
    return next(a for a in refs if a['basis']==r['basis'] and a['method']==method and a['shape']=='hex'
                and int(a['L'])==r['L'] and int(a['q'])==r['q'] and float(a['cutoff'])==r['cutoff'])
def new_profile(r):
    return raw[r['label']]
scan=[]
for r in rows:
    if r['group'] not in ('scan','precision') or r['method']!='mt_2d':
        continue
    oldmt=getold(r,'mt_2d')
    if r['group']=='precision' and r['q']==0:
        pcc=None
    elif r['group']=='precision':
        pcc=next(a for a in rows if a['method']=='pcc_2d' and a['L']==r['L'])
    else:
        pcc=getold(r,'pcc_2d')
    L=r['L']
    q=r['q']
    A=r['volume']/L
    shift_e=math.pi*Ry*BOHR*L*q*q/A
    shift_v=2*math.pi*Ry*BOHR*L*q/A
    z,v=new_profile(r)
    zo,vo=profile(root.parent/'initial'/'raw'/('runs-'+oldmt['job'])/oldmt['label']/'OUT.MT/potes.cube',L)
    assert np.array_equal(z,zo)
    a={k:r[k] for k in ['job','label','basis','cutoff','L','q','energy_eV','homo_eV','lumo_eV',
                            'slope_minus','slope_plus','mean_minus','mean_plus','sxx','syy','sxy',
                            'Lsxx_N_m','Lsyy_N_m','Lsxy_N_m']}
    a.update(old_job=oldmt['job'],old_energy_eV=oldmt['energy_eV'],old_homo_eV=oldmt['homo_eV'],
             old_minus_expected_eV=shift_e,electron_shift_eV=shift_v,
             expected_energy_eV=float(oldmt['energy_eV'])-shift_e,
             expected_homo_eV=float(oldmt['homo_eV'])+shift_v,
             energy_residual_eV=r['energy_eV']-float(oldmt['energy_eV'])+shift_e,
             homo_residual_eV=r['homo_eV']-float(oldmt['homo_eV'])-shift_v,
             max_profile_residual_eV=float(np.max(abs(v-vo-shift_v))),
             predicted_slope_plus=4*math.pi*Ry*BOHR*q/A,
             predicted_delta_sxx_kbar=-shift_e*conv/r['volume'])
    if pcc:
        a.update(pcc_job=pcc['job'],pcc_energy_eV=pcc['energy_eV'],pcc_homo_eV=pcc['homo_eV'],
                 pcc_slope_minus=pcc['slope_minus'],pcc_slope_plus=pcc['slope_plus'],
                 delta_pcc_eV=r['energy_eV']-float(pcc['energy_eV']))
    if q==1 and r['group']=='scan':
        restart=root/'raw'/('runs-'+r['job'])/r['label']/'OUT.MT/MT-CHARGE-DENSITY.restart'
        if restart.exists():
            a['restart_nelec']=electrons(restart,r['volume'])
    scan.append(a)
write('comparison.csv',scan)
stress=[]
for r in rows:
    if r['group']!='equilibrium':
        continue
    source='refined.csv' if r['basis']=='pw' else 'validation.csv'
    orig=next(a for a in old(source) if a['basis']==r['basis'] and a['shape']=='hex'
              and a['q']=='1' and a['mode']=='sxx' and a['step']=='0')
    assert float(orig['cutoff'])==r['cutoff'] and float(orig['volume'])==r['volume']
    shift=next(a['predicted_delta_sxx_kbar'] for a in scan if a['basis']==r['basis']
               and a['cutoff']==r['cutoff'] and a['L']==r['L'] and a['q']==r['q'])
    unit_ratio=(4.35974394e-18/2)/(0.529177e-10)**3*1.e-8*BOHR**3/(Ry*conv)
    for component in ('sxx','syy','sxy'):
        delta=r[component]-float(orig[component])
        expected=0 if component=='sxy' else shift
        stress.append(dict(job=r['job'],basis=r['basis'],component=component,old_job=orig['job'],
                           old_kbar=orig[component],new_kbar=r[component],delta_kbar=delta,
                           predicted_kbar=expected,residual_kbar=delta-expected,
                           predicted_code_units_kbar=expected*unit_ratio,
                           residual_code_units_kbar=delta-expected*unit_ratio))
write('stress_change.csv',stress)
groups=defaultdict(dict)
for r in rows:
    if r['group']=='variation':
        groups[r['basis'],r['mode']][r['step']]=r
fd=[]
for (basis,mode),p in sorted(groups.items()):
    p[0]=next(r for r in rows if r['basis']==basis and r['group']=='equilibrium')
    h=p[1]['h']
    en=[p[i]['energy_eV'] for i in range(-2,3)]
    scale=-1 if mode.startswith('f') else -conv/p[0]['volume']
    d=scale*((en[0]-en[4])+8*(en[3]-en[1]))/(12*h)
    printed=p[0][mode.split('_')[0]]
    matched=p[0]['raw_fz'] if mode=='fz' else printed
    a=dict(job=p[0]['job'],basis=basis,mode=mode,h=h,unit='eV/A' if mode.startswith('f') else 'kbar',
           matched=matched,printed=printed,five_point=d,abs_error=abs(matched-d),printed_diff=abs(printed-d),
           three_point=scale*(en[3]-en[1])/(2*h),drift_z=p[0]['drift_z'],
           nwave='/'.join(str(p[i].get('nwave','-')) for i in range(-2,3)))
    a.update({'E'+str(i-2):x for i,x in enumerate(en)})
    fd.append(a)
    print(basis,mode,matched,d,abs(matched-d),abs(printed-d))
write('five_point.csv',fd)
assert len(fd)==10 and len(scan)==18 and len(rows)==67 and len(stress)==6
assert len(failed)==2 and {r['method'] for r in failed}=={'none','mt_2d'}
