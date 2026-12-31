# ABACUS PR #8688 benchmark inventory

[Martyna–Tuckerman electrostatics for molecules and slabs](https://github.com/deepmodeling/abacus-develop/pull/8688)

## Files and cases

`inputs/abacus/` and `outputs/abacus/` share the paths below. Each case has `INPUT`, `STRU`, `KPT` and a `running_scf.log` excerpt. Excerpts omit site metadata, intermediate iterations, dipole components and timing tables. Failed controls have a `warning.log` excerpt. Converged plane-zero cases include `eig_occ.txt`. Grid, restart and wavefunction files are excluded.

| Path or label prefix | Cases | PR evidence and CSV files under `data/` |
| --- | ---: | --- |
| `initial/scan_` | 40 | H₂O and H₃O⁺, periodic, MT and PCC controls, cubic and rectangular boxes, hexagonal slabs. See `scan.csv` and `vacuum.csv`. |
| `initial/shift_`, `grids_`, `precision_`, `zero_` | 21 | Boundary crossing by L/2 − 0.20 Å, cutoff, spin, k-point and periodic background checks. Compare `shift.csv` with unshifted `scan.csv`. See also `grids.csv`, `precision.csv`, `zero.csv`, `background.csv`. |
| `initial/center_`, `refined_`, `validation_` | 30 | Four molecular force stencils and two neutral rectangular shear stencils. See corresponding batch CSVs, `five_point.csv` and `acceptance.csv`. |
| `initial/hybrid_` | 6 | HSE06 LCAO molecule and slab, one or two GPU ranks and two CPU ranks. See `hybrid.csv`. |
| `plane-zero/` | 67 | 18 neutral/charged 15, 20 and 25 Å MT scans, three charged PW 70 Ry PCC controls, 42 force/stress calculations, four GPU pool controls. See `plane-zero/{points,comparison,profiles,stress_change,five_point,pool}.csv`. |
| `axis/{old,new}/` | 23 | PW slab symmetry with legal and mixed axes, including three expected rejections. See `axis/{raw_points,forces,operations}.csv` for both bases. |
| `labels/{old,new}/` | 8 | PW and LCAO detailed MT slab and PCC molecular force headings. See `labels/{comparison,components}.csv`. |
| `cp2k_reference/` under both input and output roots | 14 | `<shape>_<L>_<q>/mt.inp` and `cp2k.out`. See `reference.csv`. Compare box-size changes within each code because basis sets, pseudopotentials and energy origins differ. |

`raw_points.csv` contains all 401 initial ABACUS points. `pilot.csv`, `fd.csv`, `localized.csv` and `density.csv` include diagnostic runs outside the log selection. The two review `grep.csv` files record historical publication checks.

## CSV conventions

- `job`, `old_job`, `new_job` and `pcc_job` are anonymized batch keys. Join by batch and `label`. Empty cells mark unavailable or inapplicable quantities. `status` is the process exit code. Check `converged`, `empty_pool` and `axis_error` before using a point.
- `basis` is PW or LCAO. `q` is net charge in units of e. `L` is the side or height in Å, with `box` denoting 12 × 14 × 16 Å. `volume` is in Å³, `cutoff` in Ry. `ranks`, `nk`, `gpu` and `spin` describe the run.
- Energies and occupied/unoccupied levels are in eV unless marked Ha or Ry. Dipoles use e Bohr relative to O. Profiles give `z_A` and `potential_eV`. Slopes use eV/Å over 0.26 < |z|/L < 0.36. Sheet stresses in N/m equal 0.01 × L[Å] × stress[kbar].
- `mode`, `h` and `step` specify the displacement in Å or dimensionless strain. `E-2` through `E2` are SCF energies. `fz` moves H1 alone and pairs with the force before drift removal. `fz_center` holds the geometric center fixed and pairs with the printed force. Force errors use eV/Å and stress errors use kbar.
- Initial data use the boundary zero through `b58f65e`. Earlier diagnostic LCAO stresses predate the final implementation. Use `acceptance.csv` for the selected 20 stencils. The `plane-zero` batch at `4b4e4fa` already uses the source-plane zero. **Do not subtract the zero-mode shift again.** The historical `plane_gauge_eV` conversion applies only to initial MT slab data.
- Axis checks compare `b77d43d` with `46b2339`. The extra `axis-interim` rows are historical diagnostics. Label checks compare `46b2339` with `75eeb56`.

## Scripts and dependencies

- `python3 scripts/verify.py` checks the archived pairs and 66 derivatives offline. Python 3.9+ and NumPy support the full analysis. `summary.py` and `background.py` can read archived initial CSVs when no rerun tables exist. Grid-derived background fields require regenerated cubes.
- `python3 scripts/cases.py --help` lists batches. `python3 scripts/cases.py scan` generates inputs under `runs/`. Add `--exe abacus` to run with MPI on appropriately provisioned hardware. Use the corresponding revision for each batch. GPU and HSE06 cases require matching builds. Completed cases with `exit.json` are skipped. The `plane` and `axis-new` batches include intentional nonzero exits.
- LCAO requires `O_gga_6au_60Ry_2s2p1d.orb` and `H_gga_6au_60Ry_2s1p.orb` from ABACUS `tests/PP_ORB`. Place them in `orbitals/` for archived inputs or pass `--orbitals DIR` to the generator. The evidence archive did not include orbitals.
- `python3 scripts/reference.py` generates all CP2K inputs. Add `--exe cp2k.psmp` to run with CP2K 2026.2, `BASIS_MOLOPT` and `GTH_POTENTIALS`.
- After initial runs, execute `analyse.py`, `background.py` and `summary.py` in that order. Keep the initial cubes for `compare.py` after the `plane` batch. Run `axis.py` and `symmetry.py` after both axis batches, and `labels.py` after both label batches. Rerun tables stay under `runs/`.
- `LICENSE` covers original benchmark material under Apache-2.0. Both unchanged Schlipf–Gygi ONCV PBE files in `pseudopotentials/` retain their own [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/) notices, copyright 2015 The Regents of the University of California. See [Schlipf and Gygi (2015)](https://doi.org/10.1016/j.cpc.2015.05.011) and [Hamann (2013)](https://doi.org/10.1103/PhysRevB.88.085117).
