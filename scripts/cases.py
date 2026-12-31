"""Generate inputs for one batch. Only --exe starts calculations."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import time

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / 'runs'
PP = ROOT / 'pseudopotentials'
ORB = ROOT / 'orbitals'
BOHR = 0.529177210903
CANDIDATES = []


def vec(v):
    return ' '.join(f'{a:.14f}' for a in v)

def geometry(shape, L, q, mode, delta, translation):
    if shape in ('cube','box'):
        a,b,c = (12,14,16) if shape == 'box' else (L,L,L)
        m = [[a,0,0],[0,b,0],[0,0,c]]
    else:
        a = 5.4
        b = 5.9 if shape == 'rect' else a*math.sqrt(3)/2
        c = L
        m = [[a,0,0],[0 if shape=='rect' else -a/2,b,0],[0,0,c]]
    origin = [sum(x)*0.5 for x in zip(*m)]
    coords = [[0,0,0],[0.78,0.19,0.55],[-0.74,-0.21,0.60]]
    if q:
        coords = [[0,0,0],[0.91,0.18,0.32],[-0.31,-0.88,0.33],[-0.59,0.70,0.34]]
    pos = [[(v+o+t) for v,o,t in zip(x,origin,translation)] for x in coords]
    if mode.startswith('f'):
        axis = 'xyz'.index(mode[1])
        pos[1][axis] += delta
        if mode.endswith('_center'):
            for p in pos:
                p[axis] -= delta/len(pos)
    if mode.startswith('s'):
        i,j = ['xyz'.index(k) for k in mode[1:]]
        for row in m+pos:
            row[i] += delta * row[j]
    return m,pos,a*b*c

def case(group, basis, shape, L, q, method, mode='', h=0, step=0, cutoff=0, ranks=2, nk=1,
         spin=1, xc='pbe', gpu=False, translation=(0,0,0), tag='', threshold=2e-10, extra=''):
    slab = shape in ('hex','rect')
    if not cutoff:
        cutoff = 35 if basis == 'pw' else 60
    m,pos,volume = geometry(shape,L,q,mode,h*step,translation)
    label = '_'.join(map(str,[group,basis,shape,L,q,method,mode or 'eq',step,tag])).rstrip('_')
    spec = dict(label=label,group=group,basis=basis,shape=shape,L=L,q=q,method=method,mode=mode,h=h,step=step,
                cutoff=cutoff,ranks=ranks,nk=nk,spin=spin,xc=xc,gpu=gpu,translation=translation,threshold=threshold,
                volume=volume,lattice=m,positions=pos,tag=tag)
    CANDIDATES.append((spec,extra))

def create(folder,spec,extra):
    basis = spec['basis']
    p = spec['positions']
    m = spec['lattice']
    q = spec['q']
    s = "ATOMIC_SPECIES\nO 15.999 O_ONCV_PBE-1.0.upf\nH 1.008 H_ONCV_PBE-1.0.upf\n"
    if basis=='lcao':
        s += "\nNUMERICAL_ORBITAL\nO_gga_6au_60Ry_2s2p1d.orb\nH_gga_6au_60Ry_2s1p.orb\n"
    s += "\nLATTICE_CONSTANT\n%.15f\nLATTICE_VECTORS\n" % (1/BOHR)
    s += '\n'.join(map(vec,m))
    s += "\nATOMIC_POSITIONS\nCartesian\nO\n0\n1\n"+vec(p[0])+" 1 1 1\nH\n0\n%d\n" % (len(p)-1)
    s += ''.join(vec(r)+" 1 1 1\n" for r in p[1:])
    (folder/'STRU').write_text(s)
    (folder/'KPT').write_text(f"K_POINTS\n0\nGamma\n{spec['nk']} 1 1 0 0 0\n")
    options = {'suffix':'MT','calculation':'scf','basis_type':basis,'pseudo_dir':os.path.relpath(PP,folder)+'/',
               'symmetry':spec.get('symmetry',0),'assume_isolated':spec['method'],'nelec':8,'nspin':spec['spin'],
               'dft_functional':spec['xc'],'ecutwfc':spec['cutoff'],'scf_thr':spec['threshold'],
               'scf_nmax':100,'smearing_method':'fixed','mixing_type':'broyden','mixing_beta':0.35,
               'nbands':6,'device':'gpu' if spec['gpu'] else 'cpu'}
    if basis=='lcao':
        options.update(orbital_dir=os.path.relpath(ORB,folder)+'/',ks_solver='scalapack_gvx')
    else:
        options.update(ks_solver='cg',pw_diag_thr=1e-10)
    if spec['gpu']:
        options.update(device_xc='gpu')
    if spec['xc']=='hse':
        options.update(exx_hybrid_step=20,exx_separate_loop=1)
    if spec['group'] in ('scan','pilot','shift','grids','precision','zero'):
        options.update(out_dipole=1)
        if spec['shape'] in ('rect','hex') or spec['group']=='zero':
            options.update(out_pot='2 11')
    if spec['step']==0 and spec['group'] not in ('scan','hybrid','shift','grids','precision','zero'):
        options.update(cal_force=1)
        if spec['method']=='mt_2d' and spec['group']!='trial':
            options.update(cal_stress=1)
    (folder/'INPUT').write_text('INPUT_PARAMETERS\n'+''.join(f'{k} {v}\n' for k,v in options.items())+extra)
    (folder/'spec.json').write_text(json.dumps(spec,indent=2))

def pilot():
    for basis in ['pw','lcao']:
        case('pilot',basis,'cube',9,0,'mt_0d')
        case('pilot',basis,'hex',15,1,'mt_2d',nk=2)
        case('pilot',basis,'hex',15,0,'mt_2d')
    case('pilot','lcao','cube',9,1,'mt_0d',gpu=True,spin=2)
    case('pilot','pw','cube',9,1,'mt_0d',gpu=True)

def scan():
    for basis in ('pw','lcao'):
        for q in (0,1):
            for L in (9,12,15,16):
                shape = 'box' if L==16 else 'cube'
                for method in ('none','pcc_0d','mt_0d'):
                    if shape=='box' and method=='pcc_0d':
                        continue
                    case('scan',basis,shape,L,q,method)
            for L in (15,20,25):
                for method in ('none','pcc_2d','mt_2d'):
                    case('scan',basis,'hex',L,q,method)

def fd():
    for basis in ('pw','lcao'):
        for shape,q,mode in (('cube',0,'fz'),('cube',1,'fz'),('hex',0,'fz'),('hex',1,'fz'),
                             ('rect',0,'sxx'),('rect',0,'sxy'),('hex',1,'sxx'),('hex',1,'sxy')):
            slab = shape != 'cube'
            method = 'mt_2d' if slab else 'mt_0d'
            L = 15 if slab else 9
            h = 0.003 if mode[0]=='f' else 0.0001
            for step in (0,-2,-1,1,2):
                case('fd',basis,shape,L,q,method,mode,h,step,threshold=1e-11)

def refined():
    for shape,q,mode in (('cube',0,'fz'),('cube',1,'fz'),('hex',0,'fz'),('hex',1,'fz'),
                         ('rect',0,'sxx'),('rect',0,'sxy'),('hex',1,'sxx'),('hex',1,'sxy')):
        h = 0.003 if mode=='fz' else 0.000015
        for step in (0,-2,-1,1,2):
            case('refined','pw',shape,9 if shape=='cube' else 15,q,'mt_0d' if shape=='cube' else 'mt_2d',
                 mode,h,step,threshold=1e-11,cutoff=62 if mode=='fz' else 35)

def localized():
    for shape,q,mode in (('cube',0,'fz'),('cube',1,'fz'),('hex',0,'fz'),('hex',1,'fz'),
                         ('rect',0,'sxx'),('rect',0,'sxy'),('hex',1,'sxx'),('hex',1,'sxy')):
        h = 0.003 if mode=='fz' else 0.0002
        for step in (0,-2,-1,1,2):
            case('localized','lcao',shape,9 if shape=='cube' else 15,q,'mt_0d' if shape=='cube' else 'mt_2d',
                 mode,h,step,threshold=1e-10,cutoff=100)

def center():
    for basis in ('pw','lcao'):
        for shape,q in (('cube',0),('cube',1),('hex',0),('hex',1)):
            for step in (0,-2,-1,1,2):
                case('center',basis,shape,9 if shape=='cube' else 15,q,'mt_0d' if shape=='cube' else 'mt_2d',
                     'fz_center',0.002,step,threshold=1e-11)

def precision():
    for basis in ('pw','lcao'):
        case('zero',basis,'cube',9,1,'none')
    for q in (0,1):
        for shape,L in [('cube',9),('cube',12),('hex',15),('hex',20),('hex',25)]:
            case('precision','pw',shape,L,q,'mt_0d' if shape=='cube' else 'mt_2d',ranks=1,
                 gpu=True,cutoff=70,threshold=1e-9)

def validation():
    for basis in ('pw','lcao'):
        for shape,q in (('rect',0),('hex',1)):
            for mode in (('syy',) if basis=='pw' else ('sxx','syy','sxy')):
                for step in (0,-2,-1,1,2):
                    case('validation',basis,shape,15,q,'mt_2d',mode,0.000015 if basis=='pw' else 0.0002,step,
                         threshold=1e-11,cutoff=35 if basis=='pw' else 60)

def density():
    for basis in ('lcao','pw'):
        for shape,q in (('cube',0),('cube',1),('hex',0),('hex',1)):
            for step in (0,-2,-1,1,2):
                case('density',basis,shape,9 if shape=='cube' else 15,q,'mt_0d' if shape=='cube' else 'mt_2d',
                     'fz',0.002,step,threshold=1e-10,cutoff=140 if basis=='lcao' else 70,
                     gpu=True,ranks=1,extra='' if basis=='lcao' else 'ecutrho 560\n')

def hybrid():
    for shape in ('cube','hex'):
        method = 'mt_0d' if shape=='cube' else 'mt_2d'
        L = 9 if shape=='cube' else 15
        for ranks,gpu in ((2,True),(1,True),(2,False)):
            case('hybrid','lcao',shape,L,0,method,xc='hse',gpu=gpu,ranks=ranks,tag=f'r{ranks}g{int(gpu)}',
                 threshold=1e-7,cutoff=40)

def grids():
    for basis in ('pw','lcao'):
        for shape in ('cube','hex'):
            method = 'mt_0d' if shape=='cube' else 'mt_2d'
            L = 9 if shape=='cube' else 15
            case('shift',basis,shape,L,1,method,translation=(0,0,L/2-0.20),tag='across')
            for cutoff in (45,70):
                case('grids',basis,shape,L,1,method,cutoff=cutoff,tag=str(cutoff))
    case('grids','pw','cube',9,1,'mt_0d',gpu=True,ranks=1,tag='gpu1')
    case('grids','pw','hex',15,1,'mt_2d',gpu=True,ranks=2,nk=2,tag='gpu2')
    case('grids','lcao','hex',15,0,'mt_2d',spin=2,nk=2,tag='spin2')

def plane():
    for basis in ('pw','lcao'):
        for q in (1,0):
            for L in (15,20,25):
                case('scan',basis,'hex',L,q,'mt_2d',extra='cal_stress 1\ncal_force 1\n')
        for mode in ('fz_center','fz','sxx','syy','sxy'):
            h = 0.002 if mode.startswith('f') else (0.000015 if basis=='pw' else 0.0002)
            for step in (-2,-1,1,2):
                case('variation',basis,'hex',15,1,'mt_2d',mode,h,step,threshold=1e-11)
        case('equilibrium',basis,'hex',15,1,'mt_2d',threshold=1e-11)
    for L in (15,20,25):
        for q in (0,1):
            case('precision','pw','hex',L,q,'mt_2d',ranks=1,gpu=True,cutoff=70,threshold=1e-9,
                 extra='cal_stress 1\n')
        case('precision','pw','hex',L,1,'pcc_2d',ranks=1,cutoff=70,threshold=1e-9)
    for method in ('none','mt_2d'):
        case('pool','pw','hex',15,1,method,gpu=True,ranks=2)
    case('pool','pw','hex',15,1,'mt_2d',gpu=True,ranks=2,nk=2,tag='2k')
    case('pool','pw','hex',15,1,'mt_2d',gpu=True,ranks=1,tag='1rank')

def labels():
    for basis in ('pw','lcao'):
        for method in ('mt_0d','pcc_0d','mt_2d','pcc_2d','none'):
            for detail in ([1,0] if method in ('mt_2d','pcc_0d') else [1]):
                slab=method.endswith('2d')
                extra='cal_force 1\n'
                if method=='mt_2d':
                    extra+='cal_stress 1\n'
                    if detail:
                        extra+='test_stress 1\n'
                if detail:
                    extra+='test_force 1\n'
                case('grids',basis,'hex' if slab else 'cube',15 if slab else 9,1,method,cutoff=40 if basis=='pw' else 60,
                           threshold=1e-10,tag='detail' if detail else 'default',extra=extra)


def axis(original):
    def setup(basis,g,sym,method='mt_2d',axis='isolated_2d_axis 2',step=0,tag=''):
        label=f'{basis}_{g}_{method}_sym{sym}_i{step}{tag}'
        case('trial',basis,'cube',8,0,method,cutoff=60 if basis=='lcao' else 55,
                   threshold=1.e-11,step=step,mode='fz_center',h=0.002)
        spec,_=CANDIDATES.pop()
        p=[[4.,4.,4.],[4.96,4.,4.],[4.,4.,4.96]] if g=='mix' else [[4.,4.,4.],[4.76,4.,4.58],[3.24,4.,4.58]]
        for i,r in enumerate(p):
            r[2]+=0.002*step*((i==1)-1/3)
        spec.update(label=label,positions=p,geometry=g,symmetry=sym,axis=axis)
        extra=axis+'\n' if axis else ''
        CANDIDATES.append((spec,extra))
    for b in ('pw','lcao'):
        for g in ('mix','legal'):
            for sym in (0,1):
                setup(b,g,sym,axis='pcc_2d_axis 2')
            if not original:
                for i in (-2,-1,1,2):
                    setup(b,g,0,step=i)
        if not original:
            setup(b,'mix',1,tag='_canonical')
            setup(b,'mix',1,'pcc_2d')
            setup(b,'legal',1,tag='_canonical')
            setup(b,'legal',1,'pcc_2d',axis='pcc_2d_axis 2\nisolated_2d_axis 2')
            setup(b,'legal',1,'pcc_2d',axis='pcc_2d_axis 2',tag='_legacy')
            setup(b,'legal',1,axis='isolated_2d_axis 0',tag='_x')
            setup(b,'legal',1,axis='isolated_2d_axis 1\npcc_2d_axis 1',tag='_y')


BATCHES = {
    'pilot': pilot, 'fd': fd, 'scan': scan, 'hybrid': hybrid, 'grids': grids,
    'refined': refined, 'localized': localized, 'precision': precision,
    'center': center, 'validation': validation, 'density': density, 'plane': plane,
    'axis-old': lambda: axis(True), 'axis-new': lambda: axis(False),
    'labels-old': labels, 'labels-new': labels,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('batch', choices=BATCHES)
    parser.add_argument('--exe', help='ABACUS executable on PATH or absolute path')
    parser.add_argument('--mpiexec', default='mpirun')
    parser.add_argument('--orbitals', type=Path, help='ABACUS tests/PP_ORB directory')
    args = parser.parse_args()
    global ORB
    if args.orbitals:
        ORB = args.orbitals.resolve()
    suite = {'plane': 'plane-zero', 'axis': 'axis', 'labels': 'labels'}.get(
        args.batch.split('-')[0], 'initial')
    batch = RUNS / suite / 'raw' / ('runs-' + args.batch)
    BATCHES[args.batch]()
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    failures = []
    for spec, extra in CANDIDATES:
        folder = batch / spec['label']
        folder.mkdir(parents=True, exist_ok=True)
        if (folder / 'exit.json').exists():
            continue
        create(folder, spec, extra)
        if not args.exe:
            continue
        cmd = [args.mpiexec, '-np', str(spec['ranks']), args.exe]
        start = time.monotonic()
        with (folder / 'stdout').open('w') as out:
            status = subprocess.run(cmd, cwd=folder, stdout=out, stderr=subprocess.STDOUT, env=env).returncode
        record = dict(job=args.batch, status=status, seconds=round(time.monotonic()-start, 2))
        (folder / 'exit.json').write_text(json.dumps(record))
        if status:
            failures.append(spec['label'])
    print(batch, len(CANDIDATES), 'cases')
    if failures:
        print('Nonzero exits (check expected rejection controls):', *failures)
        raise SystemExit(1)


if __name__ == '__main__':
    main()
