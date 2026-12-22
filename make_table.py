#!/usr/bin/env python3
"""Compares all runs with the reference of the same system and property and writes table_all_cases.md.

The reference of a run with OT is <system>_<property>_ot_full_single_inverse_loc: the same SCF, but a preconditioner that does not
copy orbitals. The reference of a run with diagonalization is <system>_<property>_reference; the difference of the OT runs from it
is given in a separate column.

A case is wrong when one compared number differs by more than TOLERANCE from the reference, or when the run gives no result.
Compared numbers: POLAR all nine tensor elements; DCDR and VCD the atomic polar tensors of all atoms; NMR the total shielding
tensors of all atoms; EPR the total g tensor; SPINSPIN the Fermi contact and paramagnetic spin-orbit parts of all pairs of atoms."""
import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOLERANCE = {"polar": 0.01, "dcdr": 0.001, "vcd": 0.001, "nmr": 0.1, "epr": 1.0, "spinspin": 0.1}
UNIT = {"polar": "a.u.", "dcdr": "e", "vcd": "e", "nmr": "ppm", "epr": "ppm", "spinspin": "Hz"}
DEBYE_TO_ATOMIC_UNITS = 0.39343031
FIELD = 0.001  # atomic units
NUMBER = r"(-?\d+\.\d+(?:E[-+]\d+)?|\*+|NaN)"


def read(pattern):
    return "".join(open(f, encoding="utf-8").read() for f in sorted(glob.glob(pattern)))


def values(run, prop):
    out = read(f"{run}/run.out")
    if prop == "polar":
        block = out.split("Polarizability tensor [a.u.]")[1:]
        found = re.findall(NUMBER, block[-1].split("[ang^3]")[0]) if block else []
    elif prop in ("dcdr", "vcd"):
        block = re.split(r"Write the final (?:apt|APT) matrix per atom \(Position perturbation\)", out)[1:]
        text = re.split(r"Write the total apt matrix|NVP \|", block[0])[0] if block else ""
        found = [x for line in re.findall(r"APT \|\s+(-?\d+\.\d+\s+-?\d+\.\d+\s+-?\d+\.\d+)\s*\n", text) for x in line.split()]
    elif prop == "nmr":
        found = [x for b in read(f"{run}/response-SHIFT-*.data").split("SIGMA TOTAL")[1:] for x in re.findall(r"[XYZ][XYZ] =\s*" + NUMBER, b.split("ISOTROPY")[0])]
    elif prop == "epr":
        block = read(f"{run}/response-GTENSOR-*.data").split("gtensor_total")[1:]
        found = re.findall(r"[XYZ][XYZ]=\s*" + NUMBER, block[0].split("delta_g")[0]) if block else []
    else:
        found = re.findall(r"Isotropic (?:FC|PSO) contribution\s*=\s*" + NUMBER, read(f"{run}/response-K-*.data"))
    scale = 1.0e6 if prop == "epr" else 1.0
    return [scale * (float(x) if "*" not in x else float("nan")) for x in found]


def largest_error(a, b):
    if not a or len(a) != len(b) or any(x != x for x in a + b):
        return None
    return max(abs(x - y) for x, y in zip(a, b))


def field_polarisability(folder, system):
    diagonal = []
    for i, d in enumerate("xyz"):
        dipole = []
        for sign in ("plus", "minus"):
            m = re.search(r"Dipole moment \[Debye\]\s*\n\s*X=\s*(\S+)\s+Y=\s*(\S+)\s+Z=\s*(\S+)", read(f"{folder}/{system}_field_{d}_{sign}/run.out"))
            dipole.append(float(m.group(i + 1)))
        diagonal.append((dipole[0] - dipole[1]) * DEBYE_TO_ATOMIC_UNITS / (2 * FIELD))
    return diagonal


def main():
    versions = sys.argv[1:] or ["current_CP2K_master", "pull_request"]
    names = [line.split()[0] for line in open(f"{HERE}/cases/list.txt", encoding="utf-8")]
    cases = [n for n in names if "_reference" not in n and "_field_" not in n and "_ot_full_single_inverse_loc" not in n]
    groups = {v: {} for v in versions}
    lines = ["| test case | " + " | ".join(f"largest error, {v} | difference from diagonalization, {v}" for v in versions) + " |",
             "|" + "---|" * (1 + 2 * len(versions))]
    for c in cases:
        prop = next(p for p in TOLERANCE if f"_{p}_" in c)
        system, rest = c.split(f"_{prop}_")
        cells = []
        for v in versions:
            folder = f"{HERE}/runs/{v}"
            diagonalization = values(f"{folder}/{system}_{prop}_reference", prop)
            option = next((o for o in ("_scf_full_kinetic", "_xtb", "_md") if c.endswith(o)), "")
            reference = values(f"{folder}/{system}_{prop}_ot_full_single_inverse_loc{option}", prop) if rest.startswith("ot_") else diagonalization
            result = values(f"{folder}/{c}", prop)
            error, difference = largest_error(reference, result), largest_error(diagonalization, result)
            wrong = error is None or error > TOLERANCE[prop]
            group = "all others"
            output = read(f"{folder}/{c}/run.stdout") + read(f"{folder}/{c}/run.out")
            if "Maximum number of iterations reached" in output or "produced a non-finite step size" in output:
                group = "response solver not converged (CP2K says so)"
            elif "_ot_full_all_loc" in c:
                group = "OT, FULL_ALL, LOCALIZE"
            elif "_ot_full_all_" in c and "_print_" in c:
                group = "OT, FULL_ALL, orbitals printed"
            text = "no result" if error is None else f"{error:.4f} {UNIT[prop]}"
            cells.append((f"**{text}**" if wrong else text) + (" (not converged)" if group.startswith("response") else ""))
            if c.endswith(("_xtb", "_md")):
                cells.append("no such run")
            else:
                cells.append("no result" if difference is None else f"{difference:.4f} {UNIT[prop]}")
            groups[v].setdefault(group, []).append(wrong)
            groups[v].setdefault("total", []).append(wrong)
        lines.append(f"| {c} | " + " | ".join(cells) + " |")
    text = "\n".join(lines) + "\n\n"
    for v in versions:
        text += f"{v}: " + "; ".join(f"{g}: wrong in {sum(w)} of {len(w)}" for g, w in groups[v].items()) + "\n\n"
        for system in ("h2o", "ch4"):
            text += f"{v}, {system}, diagonal of the polarisability in a.u.: finite electric field " + ", ".join(
                f"{x:.3f}" for x in field_polarisability(f"{HERE}/runs/{v}", system))
            text += "; linear response, reference " + ", ".join(f"{x:.3f}" for x in values(f"{HERE}/runs/{v}/{system}_polar_reference", "polar")[:3])
            text += "; OT, LOCALIZE, FULL_ALL " + ", ".join(f"{x:.3f}" for x in values(f"{HERE}/runs/{v}/{system}_polar_ot_full_all_loc", "polar")[:3])
            text += "; OT, LOCALIZE, FULL_SINGLE_INVERSE " + ", ".join(f"{x:.3f}" for x in values(f"{HERE}/runs/{v}/{system}_polar_ot_full_single_inverse_loc", "polar")[:3]) + "\n\n"
    open(f"{HERE}/table_all_cases.md", "w", encoding="utf-8").write(text)
    print(text)


if __name__ == "__main__":
    main()
