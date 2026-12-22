#!/usr/bin/env python3
"""Writes the inputs of the test set: linear-response properties after an SCF with orbital transformation (OT) or diagonalization.

cases/<name>/run.inp; cases/list.txt holds "<name> <number of MPI ranks>". The set was fixed before the runs.
Name: <system>_<property>_<SCF>_<PRECONDITIONER of LINRES>_<loc|noloc>[_<option>].
<system>_<property>_reference: SCF by diagonalization with EPS_SCF 1E-8, PRECONDITIONER FULL_SINGLE_INVERSE; localized orbitals only
where the property needs them (NMR, EPR, SPINSPIN). The reference of the OT runs is explained in README.md.
Polarisabilities have a check without any linear response: dipole moments in a finite electric field, which needs OT
(<system>_field_<x|y|z>_<plus|minus>).
"""
import os

PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cases")

H2O = [("O", 0.0, 0.0, 0.0), ("H", 0.757, 0.586, 0.0), ("H", -0.757, 0.586, 0.0)]
CH4 = [("C", 0.0, 0.0, 0.0), ("H", 0.63, 0.63, 0.63), ("H", -0.63, -0.63, 0.63),
       ("H", -0.63, 0.63, -0.63), ("H", 0.63, -0.63, -0.63)]
NH3 = [("N", 0.0, 0.0, 0.0), ("H", 0.94, 0.0, 0.38), ("H", -0.47, 0.81, 0.38), ("H", -0.47, -0.81, 0.38)]
CH2O = [("C", 0.0, 0.0, 0.0), ("O", 0.0, 0.0, 1.21), ("H", 0.94, 0.0, -0.59), ("H", -0.94, 0.0, -0.59)]
CH3 = [("C", 0.0, 0.0, 0.0), ("H", 1.08, 0.0, 0.0), ("H", -0.54, 0.9353, 0.0), ("H", -0.54, -0.9353, 0.0)]
O2 = [("O", 0.0, 0.0, 0.60), ("O", 0.0, 0.0, -0.60)]


def fcc(a, frac, el1, el2):
    points = [(0, 0, 0), (0, .5, .5), (.5, 0, .5), (.5, .5, 0)]
    return [(el1, *[a * x for x in p]) for p in points] + [(el2, *[a * (x + f) for x, f in zip(p, frac)]) for p in points]


# atoms, multiplicity (0: closed shells), charge, cell in Angstrom
SYSTEMS = {
    "h2o": (H2O, 0, 0, 6.0), "ch4": (CH4, 0, 0, 6.0), "nh3": (NH3, 0, 0, 6.0), "ch2o": (CH2O, 0, 0, 6.0),
    "ch3_radical": (CH3, 2, 0, 6.0), "h2o_cation": (H2O, 2, 1, 6.0), "o2_triplet": (O2, 3, 0, 6.0),
    "diamond": (fcc(3.567, (.25, .25, .25), "C", "C"), 0, 0, 3.567), "mgo": (fcc(4.212, (.5, .5, .5), "Mg", "O"), 0, 0, 4.212),
}
PRECONDITIONERS = ["FULL_ALL", "FULL_SINGLE", "FULL_SINGLE_INVERSE", "FULL_KINETIC", "FULL_S_INVERSE", "NONE"]
NEEDS_LOCALIZE = ("NMR", "EPR", "SPINSPIN")
VALENCE = dict(H=1, C=4, N=5, O=6, Mg=10)

SECTION = {
    "POLAR": "      &POLAR\n        &PRINT\n          &POLAR_MATRIX\n          &END POLAR_MATRIX\n        &END PRINT\n      &END POLAR\n",
    "DCDR": "      &DCDR\n        &PRINT\n          &APT\n            FILENAME __STD_OUT__\n          &END APT\n        &END PRINT\n      &END DCDR\n",
    "VCD": "      &VCD\n        &PRINT\n          &VCD\n            FILENAME __STD_OUT__\n          &END VCD\n        &END PRINT\n      &END VCD\n",
    "NMR": "      &NMR\n        INTERPOLATE_SHIFT F\n        &PRINT\n          &SHIELDING_TENSOR\n          &END SHIELDING_TENSOR\n        &END PRINT\n      &END NMR\n",
    "EPR": "      &EPR\n        &PRINT\n          &G_TENSOR\n            &XC\n              &XC_FUNCTIONAL BLYP\n              &END XC_FUNCTIONAL\n            &END XC\n"
           "          &END G_TENSOR\n        &END PRINT\n      &END EPR\n",
    "SPINSPIN": "      &SPINSPIN\n        &PRINT\n          &K_MATRIX\n          &END K_MATRIX\n        &END PRINT\n      &END SPINSPIN\n",
}


def cp2k_input(system, prop, scf, precond, localize, method=None, scf_precond="FULL_ALL", md=0, field=None, output=None):
    atoms, multiplicity, charge, cell = SYSTEMS[system]
    all_electron = prop in NEEDS_LOCALIZE
    method = method or ("GAPW" if all_electron else "GPW")
    isolated = prop in ("DCDR", "VCD")
    run_type = "MD" if md else "ENERGY" if field else "LINEAR_RESPONSE"
    s = f"&GLOBAL\n  PRINT_LEVEL LOW\n  PROJECT response\n  RUN_TYPE {run_type}\n&END GLOBAL\n\n&FORCE_EVAL\n  METHOD QS\n  &DFT\n"
    if method != "XTB":
        s += f"    BASIS_SET_FILE_NAME {'EMSL_BASIS_SETS' if all_electron else 'GTH_BASIS_SETS' if system != 'mgo' else 'BASIS_MOLOPT'}\n"
        s += f"    POTENTIAL_FILE_NAME {'POTENTIAL' if all_electron else 'GTH_POTENTIALS'}\n"
    if charge:
        s += f"    CHARGE {charge}\n"
    if multiplicity:
        s += f"    LSD\n    MULTIPLICITY {multiplicity}\n"
    if field:
        s += "    &PERIODIC_EFIELD\n      INTENSITY {:.4f}\n      POLARISATION {} {} {}\n    &END PERIODIC_EFIELD\n".format(field[1], *[int(d == field[0]) for d in "xyz"])
    if method != "XTB":
        s += "    &MGRID\n      CUTOFF 250\n    &END MGRID\n"
    if isolated:
        s += "    &POISSON\n      PERIODIC NONE\n      POISSON_SOLVER ANALYTIC\n    &END POISSON\n"
    printed = ""
    if isolated or field:
        printed += f"      &MOMENTS\n        PERIODIC {'F' if isolated else 'T'}\n      &END MOMENTS\n"
    if output:
        keywords = {"MO": "        EIGENVALUES\n        EIGENVECTORS\n", "MO_CUBES": "        WRITE_CUBE F\n", "DOS": "        &PDOS\n        &END PDOS\n"}
        printed += f"      &{output}\n{keywords[output]}      &END {output}\n"
    if printed:
        s += f"    &PRINT\n{printed}    &END PRINT\n"
    s += f"    &QS\n      EPS_DEFAULT 1.0E-12\n      METHOD {method}\n"
    if method == "XTB":
        s += "      &XTB\n        DO_EWALD T\n      &END XTB\n"
    s += "    &END QS\n    &SCF\n      SCF_GUESS ATOMIC\n"
    if scf == "OT":
        s += "      EPS_SCF 1.0E-7\n      MAX_SCF 60\n"
        s += f"      &OT\n        MINIMIZER DIIS\n        PRECONDITIONER {scf_precond}\n      &END OT\n"
        s += "      &OUTER_SCF\n        EPS_SCF 1.0E-7\n        MAX_SCF 5\n      &END OUTER_SCF\n"
    else:
        s += "      EPS_SCF 1.0E-8\n      MAX_SCF 200\n      &DIAGONALIZATION\n      &END DIAGONALIZATION\n"
        s += "      &MIXING\n        ALPHA 0.3\n        METHOD BROYDEN_MIXING\n      &END MIXING\n"
    s += "    &END SCF\n"
    if method != "XTB":
        s += "    &XC\n      &XC_FUNCTIONAL BLYP\n      &END XC_FUNCTIONAL\n    &END XC\n"
    s += "  &END DFT\n"
    if not field:
        s += f"  &PROPERTIES\n    &LINRES\n      EPS 1.0E-10\n      MAX_ITER 1000\n      PRECONDITIONER {precond}\n"
        if prop in ("NMR", "EPR"):
            s += "      &CURRENT\n        GAUGE R_AND_STEP_FUNCTION\n        ORBITAL_CENTER WANNIER\n      &END CURRENT\n"
        if localize:
            s += "      &LOCALIZE\n        EPS_LOCALIZATION 1.0E-8\n        MAX_ITER 1000\n      &END LOCALIZE\n"
        s += SECTION[prop] + "    &END LINRES\n  &END PROPERTIES\n"
    s += f"  &SUBSYS\n    &CELL\n      ABC {cell} {cell} {cell}\n" + ("      PERIODIC NONE\n" if isolated else "") + "    &END CELL\n    &COORD\n"
    for el, x, y, z in atoms:
        s += f"      {el:2s} {x:12.8f} {y:12.8f} {z:12.8f}\n"
    s += "    &END COORD\n"
    if isolated:
        s += "    &TOPOLOGY\n      &CENTER_COORDINATES\n      &END CENTER_COORDINATES\n    &END TOPOLOGY\n"
    for el in sorted({a[0] for a in atoms}) if method != "XTB" else []:
        s += f"    &KIND {el}\n"
        if all_electron:
            s += "      BASIS_SET 6-31Gx\n      LEBEDEV_GRID 50\n      POTENTIAL ALL\n      RADIAL_GRID 50\n"
        else:
            s += f"      BASIS_SET {'DZVP-GTH' if system != 'mgo' else 'DZVP-MOLOPT-SR-GTH'}\n      POTENTIAL GTH-BLYP-q{VALENCE[el]}\n"
        s += "    &END KIND\n"
    s += "  &END SUBSYS\n&END FORCE_EVAL\n"
    if md:
        s += f"\n&MOTION\n  &MD\n    ENSEMBLE NVE\n    STEPS {md}\n    TEMPERATURE 300\n    TIMESTEP 0.5\n  &END MD\n&END MOTION\n"
    return s


def all_cases():
    """name -> (input, number of MPI ranks)"""
    cases = {}

    def add(system, prop, scf, precond, localize, option="", ranks=2, **kw):
        name = f"{system}_{prop.lower()}_{scf.lower()}_{precond.lower()}_{'loc' if localize else 'noloc'}{option}"
        cases[name] = (cp2k_input(system, prop, scf, precond, localize, **kw), ranks)

    def add_reference(system, prop):
        cases[f"{system}_{prop.lower()}_reference"] = (cp2k_input(system, prop, "DIAG", "FULL_SINGLE_INVERSE", prop in NEEDS_LOCALIZE), 2)

    # one molecule: every property, SCF method, preconditioner, with and without LOCALIZE
    for prop in ("POLAR", "DCDR", "NMR", "SPINSPIN", "VCD"):
        add_reference("h2o", prop)
        for scf in ("OT", "DIAG"):
            for precond in PRECONDITIONERS if prop != "VCD" else ["FULL_ALL", "FULL_SINGLE_INVERSE"]:
                for localize in [True] if prop in NEEDS_LOCALIZE else [True, False]:
                    add("h2o", prop, scf, precond, localize)
    # other systems: the critical combination and its three neighbours
    others = [(s, p) for p in ("POLAR", "DCDR", "NMR", "SPINSPIN") for s in ("ch4", "nh3", "ch2o", "ch3_radical", "o2_triplet")]
    others += [(s, "EPR") for s in ("ch3_radical", "h2o_cation", "o2_triplet")] + [(s, "POLAR") for s in ("diamond", "mgo")]
    for system, prop in others:
        add_reference(system, prop)
        add(system, prop, "OT", "FULL_ALL", True)
        add(system, prop, "DIAG", "FULL_ALL", True)
        add(system, prop, "OT", "FULL_SINGLE_INVERSE", True)
        if prop not in NEEDS_LOCALIZE:
            add(system, prop, "OT", "FULL_ALL", False)
    # other number of MPI ranks, other preconditioner of the SCF
    for prop in ("POLAR", "DCDR", "NMR", "SPINSPIN"):
        add("h2o", prop, "OT", "FULL_ALL", True, "_1_rank", ranks=1)
        add("h2o", prop, "OT", "FULL_ALL", True, "_4_ranks", ranks=4)
        add("h2o", prop, "OT", "FULL_ALL", True, "_scf_full_kinetic", scf_precond="FULL_KINETIC")
        # their reference with the same SCF (added after the runs: the first comparison was with an SCF with FULL_ALL)
        add("h2o", prop, "OT", "FULL_SINGLE_INVERSE", True, "_scf_full_kinetic", scf_precond="FULL_KINETIC")
    # the orbitals are printed after the SCF, no LOCALIZE where the property allows it (added after a code review, before these runs)
    for output in ("MO", "MO_CUBES", "DOS"):
        for prop in ("POLAR", "SPINSPIN"):
            add("h2o", prop, "OT", "FULL_ALL", prop == "SPINSPIN", f"_print_{output.lower()}", output=output)
    for system, prop in [(s, "POLAR") for s in SYSTEMS if s not in ("h2o", "h2o_cation")]:
        add(system, prop, "OT", "FULL_ALL", False, "_print_mo", output="MO")
    for scf, precond in (("DIAG", "FULL_ALL"), ("OT", "FULL_SINGLE_INVERSE"), ("OT", "NONE")):
        add("h2o", "POLAR", scf, precond, False, "_print_mo", output="MO")
    # semi-empirical SCF, molecular dynamics, printing with the other properties (added after a second code review, before these runs)
    for precond in ("FULL_ALL", "FULL_SINGLE_INVERSE"):
        add("h2o", "POLAR", "OT", precond, True, "_xtb", method="XTB")
        add("h2o", "POLAR", "OT", precond, True, "_md", md=2)
    for prop in ("DCDR", "VCD"):
        add("h2o", prop, "OT", "FULL_ALL", False, "_print_mo", output="MO")
    # finite electric field
    for system in ("h2o", "ch4"):
        for d in "xyz":
            for sign, e in (("plus", 0.001), ("minus", -0.001)):
                cases[f"{system}_field_{d}_{sign}"] = (cp2k_input(system, "POLAR", "OT", "", False, field=(d, e)).replace("1.0E-7", "1.0E-8"), 2)
    return cases


def main():
    cases = all_cases()
    for name, (text, _) in cases.items():
        os.makedirs(f"{PATH}/{name}", exist_ok=True)
        with open(f"{PATH}/{name}/run.inp", "w", encoding="utf-8") as f:
            f.write(text)
    with open(f"{PATH}/list.txt", "w", encoding="utf-8") as f:
        f.writelines(f"{name} {ranks}\n" for name, (_, ranks) in cases.items())
    print(len(cases), "inputs")


if __name__ == "__main__":
    main()
