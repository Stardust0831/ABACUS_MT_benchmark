"""Write CP2K reference inputs. Only --exe starts calculations."""
import argparse
import subprocess
from cases import RUNS, geometry, vec

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--exe', help='CP2K executable on PATH or absolute path')
args = parser.parse_args()
root = RUNS / 'initial' / 'raw' / 'reference-cp2k'
root.mkdir(parents=True, exist_ok=True)
for q in [0,1]:
    for shape,L in [('cube',9),('cube',12),('cube',15),('box',16),('hex',15),('hex',20),('hex',25)]:
        m,p,vol=geometry(shape,L,q,'',0,(0,0,0))
        dirname = root / f'{shape}_{L}_{q}'
        dirname.mkdir(exist_ok=True)
        periodic='XY' if shape=='hex' else 'NONE'
        coordinates = '\n'.join('      '+('O' if i==0 else 'H')+' '+vec(v) for i,v in enumerate(p))
        kinds = '\n'.join(f'''    &KIND {symbol}
      BASIS_SET DZVP-MOLOPT-SR-GTH
      POTENTIAL GTH-PBE-q{val}
    &END KIND''' for symbol,val in [('H',1),('O',6)])
        lines=f'''&GLOBAL
  PROJECT mt
  RUN_TYPE ENERGY
  PRINT_LEVEL LOW
&END GLOBAL
&FORCE_EVAL
  METHOD QS
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
    POTENTIAL_FILE_NAME GTH_POTENTIALS
    CHARGE {q}
    &MGRID
      CUTOFF 280
      REL_CUTOFF 40
    &END MGRID
    &QS
      EPS_DEFAULT 1.E-11
    &END QS
    &SCF
      SCF_GUESS ATOMIC
      EPS_SCF 1.E-7
      MAX_SCF 80
      &OT
        PRECONDITIONER FULL_SINGLE_INVERSE
        MINIMIZER DIIS
      &END OT
    &END SCF
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
    &END XC
    &POISSON
      PERIODIC {periodic}
      POISSON_SOLVER MT
      &MT
        ALPHA 7.0
        REL_CUTOFF 2.0
      &END MT
    &END POISSON
  &END DFT
  &SUBSYS
    &CELL
      A {vec(m[0])}
      B {vec(m[1])}
      C {vec(m[2])}
      PERIODIC {periodic}
    &END CELL
    &COORD
{coordinates}
    &END COORD
{kinds}
  &END SUBSYS
&END FORCE_EVAL
'''
        (dirname/'mt.inp').write_text(lines)
        if args.exe:
            with (dirname/'log').open('w') as out:
                subprocess.run([args.exe, '-i', 'mt.inp'], cwd=dirname,
                               stdout=out, stderr=subprocess.STDOUT, check=True)
print(root)
