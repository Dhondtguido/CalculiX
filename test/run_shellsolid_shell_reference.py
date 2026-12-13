#!/usr/bin/env python3
"""Pure-bending reference for the shell-solid built-up cantilever."""

import argparse
import os
from pathlib import Path
import subprocess
import tempfile


def solve(solver, work, nx, ny):
    name = f"shell_{nx}_{ny}"
    n = lambda i, j: i * (ny + 1) + j + 1
    rows = ["*NODE, NSET=NALL"]
    rows += [f"{n(i,j)}, {j / ny:.12g}, 0, {22 * i / nx:.12g}"
             for i in range(nx + 1) for j in range(ny + 1)]
    rows += ["*USER ELEMENT, TYPE=US45, NODES=4, INTEGRATION POINTS=12, MAXDOF=6",
             "*ELEMENT, TYPE=US45, ELSET=ESH"]
    rows += [f"{i*ny+j+1}, {n(i,j)}, {n(i,j+1)}, {n(i+1,j+1)}, {n(i+1,j)}"
             for i in range(nx) for j in range(ny)]
    rows += ["*NSET, NSET=ROOT", ", ".join(str(n(0,j)) for j in range(ny+1)),
             "*NSET, NSET=TIP", ", ".join(str(n(nx,j)) for j in range(ny+1)),
             "*MATERIAL, NAME=EL", "*ELASTIC", "30000000, 0.3",
             "*USER SECTION, ELSET=ESH, MATERIAL=EL, CONSTANTS=1", "0.25",
             "*STEP", "*STATIC", "*BOUNDARY", "ROOT, 1, 6", "*CLOAD"]
    rows += [f"{n(nx,j)}, 4, {400 * (0.5 if j in (0,ny) else 1) / ny:.12g}"
             for j in range(ny + 1)]
    rows += ["*NODE PRINT, NSET=TIP", "U", "*NODE PRINT, NSET=ROOT, TOTALS=ONLY",
             "RF", "*END STEP", ""]
    (work / f"{name}.inp").write_text("\n".join(rows))
    proc = subprocess.run([str(solver), name], cwd=work, text=True, capture_output=True,
                          env=dict(os.environ, OMP_NUM_THREADS="1"))
    log = proc.stdout + proc.stderr
    if proc.returncode or "*ERROR" in log or "Job finished" not in log:
        raise RuntimeError(log[-4000:])
    result = (work / f"{name}.dat").read_text()
    displacements = {}
    in_displacements = False
    for line in result.splitlines():
        if "displacements" in line:
            in_displacements = True
        elif "total force" in line:
            in_displacements = False
        elif in_displacements:
            values = line.split()
            if len(values) >= 4 and values[0].isdigit():
                displacements[int(values[0])] = float(values[2])
    return sum(displacements[n(nx,j)] for j in range(ny+1)) / (ny+1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("--keep", type=Path)
    args = parser.parse_args()
    solver = args.solver.resolve()
    with tempfile.TemporaryDirectory() as tmp:
        work = args.keep.resolve() if args.keep else Path(tmp)
        work.mkdir(parents=True, exist_ok=True)
        for nx, ny in ((22, 4), (44, 8), (88, 8)):
            displacement = solve(solver, work, nx, ny)
            print(f"US45 {nx} x {ny}: tip uy = {displacement:.8f} in, "
                  f"error vs -2.47808 in = {abs(displacement / -2.47808 - 1):.3%}")


if __name__ == "__main__":
    main()
