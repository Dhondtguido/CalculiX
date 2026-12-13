#!/usr/bin/env python3
"""Pure bending of a solid-US45 cantilever with one interface."""

import argparse
import os
from pathlib import Path
import subprocess
import tempfile

import run_shellsolid_tests as mesh


def solve(solver, work, nx, ny, nz, shell_width):
    mesh.B, mesh.T = 1.0, 0.25
    nodes, elements, grid = mesh.solid_mesh(0.0, 11.0, nx, ny, nz, 2)
    root = [node for (i, _, _), node in grid.items() if i == 0]
    shell = {}
    for i in range(nx + 1):
        for j in range(shell_width + 1):
            node = len(nodes) + 1
            shell[i, j] = node
            nodes[node] = (11 + 11 * i / nx, j / shell_width, 0.0)
    rows = ["*NODE, NSET=NALL"]
    rows += [f"{n}, {x:.12g}, {y:.12g}, {z:.12g}"
             for n, (x, y, z) in nodes.items()]
    rows += ["*ELEMENT, TYPE=C3D20R, ELSET=SOLID"]
    for element, conn in enumerate(elements, 1):
        rows.extend(mesh.lines([element, *conn], 10))
    rows += ["*USER ELEMENT, TYPE=US45, NODES=4, INTEGRATION POINTS=12, MAXDOF=6",
             "*ELEMENT, TYPE=US45, ELSET=ESH"]
    rows += [f"{len(elements)+i*shell_width+j+1}, {shell[i,j]}, "
             f"{shell[i+1,j]}, {shell[i+1,j+1]}, {shell[i,j+1]}"
             for i in range(nx) for j in range(shell_width)]
    rows += ["*NSET, NSET=ROOT", *mesh.lines(root),
             "*NSET, NSET=EDGE", *mesh.lines(shell[0,j] for j in range(shell_width+1)),
             "*SURFACE, TYPE=ELEMENT, NAME=FACE"]
    rows += [f"{1+(nx-1)+nx*(j+ny*k)}, S4"
             for k in range(nz) for j in range(ny)]
    rows += ["*MATERIAL, NAME=EL", "*ELASTIC", "30000000, 0.3",
             "*SOLID SECTION, ELSET=SOLID, MATERIAL=EL",
             "*USER SECTION, ELSET=ESH, MATERIAL=EL, CONSTANTS=1", "0.25",
             "*SHELL TO SOLID COUPLING, NSET=EDGE, SURFACE=FACE",
             "*STEP", "*STATIC", "*BOUNDARY", "ROOT, 1, 3", "*CLOAD"]
    rows += [f"{shell[nx,j]}, 5, {400*(0.5 if j in (0,shell_width) else 1)/shell_width:.12g}"
             for j in range(shell_width+1)]
    rows += ["*NODE PRINT, NSET=NALL", "U", "*END STEP", ""]
    name = f"mixed_{nx}_{ny}_{nz}_{shell_width}"
    (work / f"{name}.inp").write_text("\n".join(rows))
    proc = subprocess.run([str(solver), name], cwd=work, text=True, capture_output=True,
                          env=dict(os.environ, OMP_NUM_THREADS="1"))
    log = proc.stdout + proc.stderr
    if proc.returncode or "*ERROR" in log or "*WARNING" in log or "Job finished" not in log:
        raise RuntimeError(log[-4000:])
    disp = {}
    for line in (work / f"{name}.dat").read_text().splitlines():
        fields = line.split()
        if len(fields) >= 4 and fields[0].isdigit():
            disp[int(fields[0])] = tuple(map(float, fields[1:]))
    weights = [(0.5 if j in (0,shell_width) else 1)/shell_width
               for j in range(shell_width+1)]
    tip = sum(w*disp[shell[nx,j]][2] for j,w in enumerate(weights))
    edge = sum(w*disp[shell[0,j]][2] for j,w in enumerate(weights))
    rotation = sum(w*disp[shell[0,j]][4] for j,w in enumerate(weights))
    solid = sum((1 if j in (0,2*ny) else 4 if j%2 else 2)/(6*ny) *
                disp[grid[2*nx,j,nz]][2] for j in range(2*ny+1))
    return tip, edge, solid, rotation


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("--keep", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        work = args.keep.resolve() if args.keep else Path(tmp)
        work.mkdir(parents=True, exist_ok=True)
        for nx, ny, nz, shell_width in ((2,2,2,2),(4,2,2,2),(4,2,2,3),
                                         (11,4,2,4),(22,4,2,4)):
            tip, edge, solid, rotation = solve(args.solver.resolve(), work, nx, ny, nz, shell_width)
            print(f"{nx=} {ny=} {nz=} {shell_width=} tip={tip:.8f} "
                  f"edge_shell={edge:.8f} edge_solid={solid:.8f} "
                  f"edge_rotation_y={rotation:.8f}")


if __name__ == "__main__":
    main()
