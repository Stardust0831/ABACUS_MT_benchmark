# ABACUS Martyna–Tuckerman Electrostatics Benchmarks

[中文文档 (Chinese)](README_zh.md) · [Detailed Inventory](MANIFEST.md) · [Upstream PR `deepmodeling/abacus-develop#8688`](https://github.com/deepmodeling/abacus-develop/pull/8688)

Reproducible inputs, scripts, CSV summaries, and sanitized calculation logs for self-consistent Martyna–Tuckerman (`assume_isolated mt_0d` / `mt_2d`) electrostatics in ABACUS ([PR #8688](https://github.com/deepmodeling/abacus-develop/pull/8688)). All benchmark calculations were run on the [Open-SAI cluster](https://www.open-sai.com/?lang=en-US).

## What Is Included

| Directory | Contents | Highlights |
| --- | --- | --- |
| `inputs/` | 599 reproducible input files (`INPUT`, `STRU`, `KPT` for ABACUS; `mt.inp` for CP2K) | Neutral & charged H₂O / H₃O⁺ across PW & LCAO, cubic/rectangular boxes, orthogonal & hexagonal slabs, HSE06 hybrid checks, symmetry-axis checks, and CP2K 2026.2 references |
| `outputs/` | 279 sanitized logs (`running_scf.log` / `warning.log` / `eig_occ.txt` / `cp2k.out`) | Concise, reproducible output excerpts with cluster metadata and large grid/wavefunction dumps omitted |
| `data/` | 32 aggregated CSV datasets | Full 401-point initial scan, 66 five-point finite-difference force & in-plane stress stencils, charged-slab vacuum convergence (15–25 Å), translation-invariance shifts, HSE06 multi-rank GPU/CPU agreement, symmetry/axis and force-label audits |
| `scripts/` | 10 input-generation, analysis, and offline verification scripts | `scripts/verify.py` verifies all archived input/output pairs and five-point finite-difference derivatives completely offline |
| `pseudopotentials/` | 2 Schlipf–Gygi ONCV PBE pseudopotentials (`H`, `O`) | Unchanged upstream files retaining their original CC BY-SA 4.0 copyright notices |

## Key Verification Highlights

- **Five-point finite-difference accuracy (charged hexagonal slab rerun, PW & LCAO)**: Maximum absolute error `<= 7.01e-5 eV/Å` for ionic forces and `<= 6.94e-4 kbar` for in-plane stress (including shear).
- **Charged-slab vacuum convergence (15 → 25 Å, `mt_2d`)**: Direct total energy shifts by `+2.01e-8 eV` (LCAO, 60 Ry) and `-1.12 meV` (PW, 70 Ry); every PW 70 Ry in-plane sheet-stress component $`L\sigma`$ varies by `< 0.00573 N/m`.
- **Hybrid functional consistency (neutral LCAO HSE06, LibRI + CUDA Libxc)**: 1-rank GPU, 2-rank GPU, and 2-rank CPU total energies agree within `2e-11 eV` for both `mt_0d` and `mt_2d`.
- **Cross-code box-size trends**: Includes 14 CP2K 2026.2 Martyna–Tuckerman reference inputs and outputs (`inputs/cp2k_reference/`, `outputs/cp2k_reference/`, `data/reference.csv`) for comparing box-size scaling within each code.

## Quick Start

### 1. Offline Verification of Archived Data

Requires Python 3.9+ and NumPy:

```bash
python3 scripts/verify.py
```

This checks the archived input/output pairs (195 ABACUS logs + 14 CP2K logs) and recomputes all 66 five-point finite-difference force and stress checks directly from the archived CSV tables.

### 2. Regenerating Inputs or Rerunning Calculations

List available ABACUS case batches and generate fresh inputs under `runs/`:

```bash
python3 scripts/cases.py --help
python3 scripts/cases.py scan
```

To execute reruns directly with your own ABACUS binary, pass `--exe /path/to/abacus` (plus `--orbitals DIR` for LCAO cases; copy `O_gga_6au_60Ry_2s2p1d.orb` and `H_gga_6au_60Ry_2s1p.orb` from ABACUS `tests/PP_ORB` into `orbitals/` if running the archived LCAO inputs directly).

To regenerate or rerun the CP2K 2026.2 reference inputs (requires `BASIS_MOLOPT` and `GTH_POTENTIALS`):

```bash
python3 scripts/reference.py
# or with a CP2K executable:
python3 scripts/reference.py --exe cp2k.psmp
```

See [MANIFEST.md](MANIFEST.md) for the complete batch-to-CSV mapping, column definitions, revision notes, and post-processing script order (`analyse.py` → `background.py` → `summary.py`).

## License & Attribution

- Original benchmark scripts, inputs, CSV datasets, and documentation are licensed under the [Apache License 2.0](LICENSE).
- The two unchanged ONCV PBE pseudopotentials in `pseudopotentials/` remain under their original [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/) license (Copyright 2015 The Regents of the University of California; [Schlipf & Gygi 2015](https://doi.org/10.1016/j.cpc.2015.05.011), [Hamann 2013](https://doi.org/10.1103/PhysRevB.88.085117)).
