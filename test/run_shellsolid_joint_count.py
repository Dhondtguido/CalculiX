#!/usr/bin/env python3
"""Compare pure bending with different numbers of shell-solid interfaces."""

import argparse
import os
from pathlib import Path
import subprocess
import tempfile

import run_shellsolid_tests as mesh


def solve(solver, work, joints, total_axial=60, width=2, thickness=2,
          element_type="C3D20R"):
    mesh.B, mesh.T = 1.0, 0.25
    segments = joints + 1
    nodes, solids, shells, interfaces = {}, [], [], []
    root = []
    previous = None
    shell_last = None

    for segment in range(segments):
        first = round(total_axial * segment / segments)
        last = round(total_axial * (segment + 1) / segments)
        x0, x1 = 22 * first / total_axial, 22 * last / total_axial
        nx = last - first
        is_shell = (segment + joints) % 2 == 0
        if is_shell:
            local = {}
            for i in range(nx + 1):
                for j in range(width + 1):
                    node = len(nodes) + 1
                    local[i, j] = node
                    nodes[node] = (x0 + (x1-x0)*i/nx, j/width, 0.0)
            for i in range(nx):
                for j in range(width):
                    shells.append([local[i,j], local[i+1,j],
                                   local[i+1,j+1], local[i,j+1]])
            start = [local[0,j] for j in range(width+1)]
            end = [local[nx,j] for j in range(width+1)]
            if segment == 0:
                root = start
            shell_last = end
        else:
            local_nodes, local_elements, grid = mesh.solid_mesh(x0, x1, nx, width, thickness, 2)
            offset = len(nodes)
            nodes.update({node+offset: point for node, point in local_nodes.items()})
            start_faces, end_faces = [], []
            for index, conn in enumerate(local_elements):
                label = len(solids) + 1
                solids.append([node+offset for node in conn])
                i = index % nx
                if i == 0:
                    start_faces.append((label, 6))
                if i == nx-1:
                    end_faces.append((label, 4))
            start, end = start_faces, end_faces
            if segment == 0:
                root = [node+offset for (i, _, _), node in grid.items() if i == 0]
        if previous is not None:
            interfaces.append((start, previous) if is_shell else (previous, start))
        previous = end

    rows = ["*NODE, NSET=NALL"]
    rows += [f"{n}, {x:.12g}, {y:.12g}, {z:.12g}"
             for n, (x, y, z) in nodes.items()]
    rows += [f"*ELEMENT, TYPE={element_type}, ELSET=SOLID"]
    for number, conn in enumerate(solids, 1):
        rows.extend(mesh.lines([number, *conn], 10))
    rows += ["*USER ELEMENT, TYPE=US45, NODES=4, INTEGRATION POINTS=12, MAXDOF=6",
             "*ELEMENT, TYPE=US45, ELSET=ESH"]
    rows += [", ".join(map(str, [len(solids)+number, *conn]))
             for number, conn in enumerate(shells, 1)]
    rows += ["*NSET, NSET=ROOT", *mesh.lines(root),
             "*MATERIAL, NAME=EL", "*ELASTIC", "30000000, 0.3",
             "*SOLID SECTION, ELSET=SOLID, MATERIAL=EL",
             "*USER SECTION, ELSET=ESH, MATERIAL=EL, CONSTANTS=1", "0.25"]
    for index, (edge, faces) in enumerate(interfaces, 1):
        rows += [f"*NSET, NSET=EDGE{index}", *mesh.lines(edge),
                 f"*SURFACE, TYPE=ELEMENT, NAME=FACE{index}"]
        rows += [f"{element}, S{side}" for element, side in faces]
        rows += [f"*SHELL TO SOLID COUPLING, NSET=EDGE{index}, SURFACE=FACE{index}"]
    rows += ["*NSET, NSET=TIP", *mesh.lines(shell_last), "*STEP", "*STATIC",
             "*BOUNDARY", f"ROOT, 1, {6 if joints % 2 == 0 else 3}", "*CLOAD"]
    rows += [f"{node}, 5, {400*(0.5 if j in (0,width) else 1)/width:.12g}"
             for j, node in enumerate(shell_last)]
    rows += ["*NODE PRINT, NSET=TIP", "U", "*END STEP", ""]
    name = f"joints_{joints}_{total_axial}_{width}_{thickness}_{element_type}"
    (work / f"{name}.inp").write_text("\n".join(rows))
    proc = subprocess.run([str(solver), name], cwd=work, text=True, capture_output=True,
                          env=dict(os.environ, OMP_NUM_THREADS="1"))
    log = proc.stdout + proc.stderr
    (work / f"{name}.log").write_text(log)
    if proc.returncode or "*ERROR" in log or "*WARNING" in log or "Job finished" not in log:
        raise RuntimeError(log[-4000:])
    if log.count("shell nodes coupled") != joints:
        raise RuntimeError("Missing coupling constraints")
    disp = {}
    for line in (work / f"{name}.dat").read_text().splitlines():
        fields = line.split()
        if len(fields) >= 4 and fields[0].isdigit():
            disp[int(fields[0])] = float(fields[3])
    return sum((0.5 if j in (0,width) else 1)*disp[node]/width
               for j,node in enumerate(shell_last))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("--keep", type=Path)
    parser.add_argument("--axial", type=int, default=60)
    parser.add_argument("--width", type=int, default=2)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        work = args.keep.resolve() if args.keep else Path(tmp)
        work.mkdir(parents=True, exist_ok=True)
        for joints in (1, 2, 5, 10):
            value = solve(args.solver.resolve(), work, joints, args.axial, args.width)
            print(f"{joints:2d} interfaces: tip = {value:.8f} in, "
                  f"error vs -2.47808 in = {abs(value / -2.47808 - 1):.3%}")


if __name__ == "__main__":
    main()
