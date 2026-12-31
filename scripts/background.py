"""Independent checks of the periodic zero mode in the saved SCF results."""
import re,math,csv
from cases import BOHR
from math import pi
import numpy as np
from cases import ROOT, RUNS, PP
base = RUNS / 'initial'
base.mkdir(parents=True, exist_ok=True)
def pp_zero(t,z):
    pp=(PP/f'{t}_ONCV_PBE-1.0.upf').read_text()
    def read(tag):
        return np.fromstring(re.search(rf'<{tag}\s[^>]*>(.*?)</{tag}>',pp,re.S)[1],sep=' ')[:601]
    r=read('PP_R')
    rab=read('PP_RAB')
    v=read('PP_LOCAL')
    y=(r*v+2*z)*r*rab
    return 4*pi*(y[0]+y[-1]+4*y[1:-1:2].sum()+2*y[2:-1:2].sum())/3
h0=pp_zero('H',1)
o0=pp_zero('O',6)
rows=[]
def energy_screening(z,cut):
    alpha=2.9
    while alpha>0.1:
        alpha-=0.1
        if 2*z*z*(alpha/pi)**.5*math.erfc(math.sqrt(cut/(4*alpha)))<=1e-7:
            return alpha
points = base/'raw_points.csv'
if not points.exists():
    points = ROOT/'data'/points.name
for r in csv.DictReader(points.open()):
    if r['method']!='none' or r['group'] not in ('scan','zero'):
        continue
    z=8+int(r['q'])
    omega=float(r['volume'])/BOHR**3
    alpha=energy_screening(z,4*float(r['cutoff']))
    value=(h0*(z-6)+o0)/omega
    vgrid=''
    residual=''
    path=base/'raw'/('runs-'+r['job'])/r['label']/'OUT.MT'/'potes.cube'
    if path.exists():
        with path.open() as f:
            for i in range(6+z-5):
                next(f)
            vgrid=float(np.fromstring(f.read(),sep=' ').mean())
            residual=vgrid-value
    q=z-8
    L=float(r['L'])/BOHR
    rows.append(dict(label=r['label'],job=r['job'],volume_bohr3=omega,q=q,Z=z,
                     ppO_Ry_Bohr3=o0,ppH_Ry_Bohr3=h0,local0_Ry=value,mean_potes_Ry=vgrid,
                     hartree0_residual_Ry=residual,ewald_alpha=alpha,ewald_background_Ry=-pi*z*z/(alpha*omega),
                     MT2D_zero_Ry=0.5*pi*L*L*q*q/omega if r['shape']=='hex' else '',
                     width_restoration_Ry=2*pi*z*q/omega))
with (base/'background.csv').open('w') as fp:
    out=csv.DictWriter(fp,rows[0].keys())
    out.writeheader()
    out.writerows(rows)
