#!/usr/bin/env python3
"""C3D20R pure-bending reference for the shell-solid cantilever."""

import argparse
from collections import defaultdict
import math
import os
from pathlib import Path
import subprocess
import tempfile

import run_shellsolid_tests as mesh


def solve(solver, work, nx, ny, nz):
    mesh.B, mesh.T = 1.0, 0.25
    nodes, elements, grid = mesh.solid_mesh(0.0, 22.0, nx, ny, nz, 2)
    root = [node for (i, _, _), node in grid.items() if i == 0]
    # Consistent integration of the axial traction M*z/I on the end face.
    forces = defaultdict(float)
    points = [(-math.sqrt(3 / 5), 5 / 9), (0.0, 8 / 9),
              (math.sqrt(3 / 5), 5 / 9)]
    for j in range(ny):
        for k in range(nz):
            face = [grid[2*nx, 2*j, 2*k], grid[2*nx, 2*j+2, 2*k],
                    grid[2*nx, 2*j+2, 2*k+2], grid[2*nx, 2*j, 2*k+2],
                    grid[2*nx, 2*j+1, 2*k], grid[2*nx, 2*j+2, 2*k+1],
                    grid[2*nx, 2*j+1, 2*k+2], grid[2*nx, 2*j, 2*k+1]]
            for u, wu in points:
                for v, wv in points:
                    shape = [
                        -(1-u)*(1-v)*(1+u+v)/4,
                        -(1+u)*(1-v)*(1-u+v)/4,
                        -(1+u)*(1+v)*(1-u-v)/4,
                        -(1-u)*(1+v)*(1+u-v)/4,
                        (1-u*u)*(1-v)/2, (1+u)*(1-v*v)/2,
                        (1-u*u)*(1+v)/2, (1-u)*(1-v*v)/2,
                    ]
                    z = -0.125 + 0.25 * (k + (v+1)/2) / nz
                    traction = 400 * z / (0.25**3 / 12)
                    da = (1 / ny) * (0.25 / nz) / 4
                    for node, value in zip(face, shape):
                        forces[node] += value * traction * wu * wv * da

    resultant = sum(forces.values())
    moment = sum(force * nodes[node][2] for node, force in forces.items())
    if abs(resultant) > 1e-8 or abs(moment - 400) > 1e-8:
        raise ValueError(f"Incorrect tip load: force={resultant}, moment={moment}")

    name = f"solid_{nx}_{ny}_{nz}"
    rows = ["*NODE, NSET=NALL"]
    rows += [f"{n}, {x:.12g}, {y:.12g}, {z:.12g}"
             for n, (x, y, z) in nodes.items()]
    rows += ["*ELEMENT, TYPE=C3D20R, ELSET=SOLID"]
    for element, conn in enumerate(elements, 1):
        rows.extend(mesh.lines([element, *conn], 10))
    rows += ["*NSET, NSET=ROOT", *mesh.lines(root),
             "*MATERIAL, NAME=EL", "*ELASTIC", "30000000, 0.3",
             "*SOLID SECTION, ELSET=SOLID, MATERIAL=EL",
             "*STEP", "*STATIC", "*BOUNDARY", "ROOT, 1, 3", "*CLOAD"]
    rows += [f"{node}, 1, {force:.12g}" for node, force in forces.items()]
    rows += ["*NODE PRINT, NSET=NALL", "U", "*END STEP", ""]
    (work / f"{name}.inp").write_text("\n".join(rows))
    proc = subprocess.run([str(solver), name], cwd=work, text=True, capture_output=True,
                          env=dict(os.environ, OMP_NUM_THREADS="1"))
    log = proc.stdout + proc.stderr
    if proc.returncode or "*ERROR" in log or "Job finished" not in log:
        raise RuntimeError(log[-4000:])
    displacements = {}
    for line in (work / f"{name}.dat").read_text().splitlines():
        values = line.split()
        if len(values) >= 4 and values[0].isdigit():
            displacements[int(values[0])] = float(values[3])
    # Quadratic line integration at the mid-thickness of the end face.
    tip = 0.0
    for j in range(2*ny + 1):
        weight = (1 if j in (0, 2*ny) else 4 if j % 2 else 2) / (6*ny)
        tip += weight * displacements[grid[2*nx, j, nz]]
    return tip


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("--keep", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        work = args.keep.resolve() if args.keep else Path(tmp)
        work.mkdir(parents=True, exist_ok=True)
        for nx, ny, nz in ((4, 2, 2), (8, 2, 2), (22, 4, 2), (44, 4, 2)):
            value = solve(args.solver.resolve(), work, nx, ny, nz)
            print(f"C3D20R {nx} x {ny} x {nz}: tip uz = {value:.8f} in, "
                  f"error vs -2.47808 in = {abs(value / -2.47808 - 1):.3%}")


if __name__ == "__main__":
    main()
