# CP2K: linear-response properties after OT when the orbitals were localized or printed

Benchmark for a fix of `PROPERTIES%LINRES` in CP2K. The error was found in own tests; no earlier report is known.

## The error

An SCF with orbital transformation (OT) keeps two copies of the occupied orbitals, `mo_coeff` and `mo_coeff_b`. Both hold the
same orbitals at the end of the SCF. Two things change `mo_coeff` alone before the response calculation starts:

* `PROPERTIES%LINRES%LOCALIZE` replaces the orbitals by localized orbitals;
* the output of the orbitals (`DFT%PRINT%MO`, `MO_CUBES`, `DOS`) replaces them by eigenvectors of the Kohn-Sham matrix.

The perturbation is then applied to the orbitals in `mo_coeff`. `PRECONDITIONER FULL_ALL` of `LINRES` copies `mo_coeff_b` to
`mo_coeff`, so the old orbitals come back, and the response equations are solved with orbitals that no longer belong to the
perturbation. There is no warning, and the solver converges.

## The fix

The response solver (`linres_solver` in `src/qs_linres_methods.F`) gives `make_preconditioner` a copy of the orbital set with
`use_mo_coeff_b = .FALSE.`, so the preconditioner is built from the present `mo_coeff` and nothing is copied back. A first version of the
fix, which set `mo_coeff_b` to `mo_coeff` before the response calculation, gave the same results; it was replaced after a code review
because it changed data of the SCF. All runs of the fix in this folder were made with the final version.

## Test set

`make_inputs.py` writes all inputs. H₂O: polarizability, atomic polar tensors (`DCDR`, `VCD`), NMR shielding and spin-spin coupling,
each with OT and with diagonalization, with the preconditioners of `LINRES` FULL_ALL, FULL_SINGLE, FULL_SINGLE_INVERSE, FULL_KINETIC,
FULL_S_INVERSE and NONE (`VCD`: two of them), with and without `LOCALIZE` where the property allows both; also 1 and 4 MPI ranks and
another preconditioner of the SCF. CH₄, NH₃, CH₂O, the CH₃ radical (doublet), O₂ (triplet), the H₂O cation (g tensor), and two crystals,
diamond and MgO with 8 atoms (polarizability): the critical combination and its neighbours.

The set was fixed before the runs, with these additions: 16 cases with `_print_` in the name (after a code review and one test with
CH₄, before they were run), six cases with xTB, molecular dynamics (2 steps) and printed orbitals with DCDR and VCD (after a second code
review, before they were run), and the reference of the four cases `_scf_full_kinetic` with the same SCF (after the runs, see below).

A case is wrong if one number differs from its reference by more than 0.01 a.u. (polarizability), 0.001 e (atomic polar tensors),
0.1 ppm (NMR), 1 ppm (g tensor), 0.1 Hz (spin-spin coupling), or if there is no result.

**Reference.** A converged response must not depend on the preconditioner, on localization or on printing. The reference of a run
with OT is therefore the run with the same SCF and `PRECONDITIONER FULL_SINGLE_INVERSE`, which does not copy orbitals
(`<system>_<property>_ot_full_single_inverse_loc`). The reference of a run with diagonalization is the run with diagonalization
and the same preconditioner. The table also gives the difference of every OT run from diagonalization.

First, diagonalization was planned as the only reference. It gives the same numbers for most systems, but for CH₄ and O₂ OT and
diagonalization differ also without `LOCALIZE` and without printing, by up to 0.04 a.u. and 0.66 e, with the current CP2K master and
with the fix alike. For the atomic polar tensors this does not go away with EPS_SCF 1E-9; for CH₄ it does when BLYP is replaced by LDA (0.0001 e; all in
`check_functional/`). It is another matter than the error shown here. Probably for the same reason the two `_scf_full_kinetic` cases with POLAR and DCDR
differ by 0.024 a.u. and 0.002 e from an OT run with another SCF preconditioner, but not from the one with the same SCF.

For H₂O and CH₄ there is also a check without linear response: dipole moments in a finite electric field (last lines of the table).
It agrees with the reference for xx and yy of H₂O (0.001 a.u.) and for CH₄ (0.008 a.u.); zz of H₂O is 3.01 instead of 3.36 a.u. with BLYP
and agrees with LDA (3.054 both, `check_functional/`).

## Result

| | the current CP2K master | with the fix |
|---|---|---|
| OT, `FULL_ALL`, localized or printed orbitals: polarizability, atomic polar tensors, spin-spin coupling | wrong in 47 of 47 | wrong in 0 of 47 |
| the same for NMR shielding and g tensor, which use their own copy of the orbitals | wrong in 0 of 12 | wrong in 0 of 12 |
| all other cases in which the response solver converged | wrong in 0 of 89 | wrong in 0 of 89 |
| response solver not converged: `FULL_KINETIC` or `NONE`, with OT and with diagonalization | 21 of 21 without a usable result | 21 of 21 without a usable result |

The localization of O₂ does not reach its own threshold in 1000 steps (CP2K says so); this does not matter here, because polarizability,
atomic polar tensors and couplings do not depend on a rotation of the occupied orbitals.

In the last group CP2K prints a warning or stops; the fix does not change it.

All cases: [table_all_cases.md](table_all_cases.md).

## How to run

```
python3 make_inputs.py
./run_all.sh <cp2k.psmp> current_CP2K_master 2     # 2 cases at the same time
./run_all.sh <cp2k.psmp of the pull request> pull_request 2
python3 make_table.py current_CP2K_master pull_request
```

Versions: CP2K master of 22 December 2026 (45d27ec), pull request built on 2b43df5 (no change of the response code between the two),
gfortran 14.3, OpenMPI, 1 thread per rank, 2 MPI ranks unless the name says otherwise. The account name and the scratch path of the cluster in all files are replaced by `user`
and `/scratch/...` (`neutral_paths.py`). Restart and wave function files are not included.
