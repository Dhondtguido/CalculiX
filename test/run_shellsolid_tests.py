#!/usr/bin/env python3
"""Tests for *SHELL TO SOLID COUPLING (US45 shell + native 3D continuum elements).

Usage: test/run_shellsolid_tests.py /path/to/CalculiX [--keep DIR] [--results FILE]

A strip of length L: solid for x in [0, L/2], US45 shell for x in
[L/2, L]. The solid face x=0 is clamped (or moved rigidly). Results are
compared with exact rigid body motion, with the analytical axial
solution and with an all-solid model of the same strip.
"""
import argparse
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

L, B, T = 10.0, 2.0, 0.2
E, NU = 210000.0, 0.3


def solid_mesh(x0, x1, nx, ny, nz, order):
    """Structured hexahedral block; returns nodes, elements, grid map."""
    s = order
    grid, nodes, elems = {}, {}, []
    for k in range(s * nz + 1):
        for j in range(s * ny + 1):
            for i in range(s * nx + 1):
                if s == 2 and (i % 2) + (j % 2) + (k % 2) > 1:
                    continue
                n = len(nodes) + 1
                grid[i, j, k] = n
                nodes[n] = (x0 + (x1 - x0) * i / (s * nx), B * j / (s * ny),
                            -T / 2 + T * k / (s * nz))
    c = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
         (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
    edges = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4),
             (0, 4), (1, 5), (2, 6), (3, 7)]
    local = [tuple(s * v for v in p) for p in c]
    if s == 2:
        local += [tuple(c[a][d] + c[b][d] for d in range(3)) for a, b in edges]
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                elems.append([grid[s * i + p, s * j + q, s * k + r]
                              for p, q, r in local])
    return nodes, elems, grid


# Local corner numbering used by getnodel.f (zero-based here).
FACES = {
    4: [(0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2)],
    6: [(0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)],
    8: [(3, 2, 1, 0), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5),
        (2, 3, 7, 6), (3, 0, 4, 7)],
}


def subdivide(nodes, hexes, corners, quadratic, wedge_triangles):
    if corners == 4:
        parts = [(0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6),
                 (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6)]
        edges = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
    else:
        if wedge_triangles:
            # Extrude along x so the interface uses triangular end faces.
            parts = [(0, 3, 7, 1, 2, 6), (0, 7, 4, 1, 6, 5)]
        else:
            parts = [(0, 1, 2, 4, 5, 6), (0, 2, 3, 4, 6, 7)]
        edges = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3),
                 (0, 3), (1, 4), (2, 5)]
    midsides, elements = {}, []
    for hex_nodes in hexes:
        for part in parts:
            conn = [hex_nodes[i] for i in part]
            if quadratic:
                for i, j in edges:
                    a, b = sorted((conn[i], conn[j]))
                    if (a, b) not in midsides:
                        mid = len(nodes) + 1
                        nodes[mid] = tuple((x + y) / 2 for x, y in zip(nodes[a], nodes[b]))
                        midsides[a, b] = mid
                    conn.append(midsides[a, b])
            elements.append(conn)
    return elements


def rotation(angles):
    ax, ay, az = angles
    def mm(a, b):
        return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)]
                for i in range(3)]
    cx, sx, cy, sy, cz, sz = (math.cos(ax), math.sin(ax), math.cos(ay),
                              math.sin(ay), math.cos(az), math.sin(az))
    return mm([[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]],
              mm([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]],
                 [[1, 0, 0], [0, cx, -sx], [0, sx, cx]]))


def apply(R, v):
    return tuple(sum(R[i][k] * v[k] for k in range(3)) for i in range(3))


def lines(ids, per=8):
    ids = list(ids)
    return [", ".join(map(str, ids[i:i + per])) + ("," if i + per < len(ids)
            else "") for i in range(0, len(ids), per)]


def deck(order=2, ny_solid=4, ny_shell=4, full_solid=False, load=None,
         rigid=None, rot=(0.0, 0.0, 0.0), etype=None,
         wedge_triangles=False, nlgeom=False):
    etype = etype or ("C3D20R" if order == 2 else "C3D8I")
    count = int(etype[3:].rstrip("IRT"))
    corners = {4: 4, 6: 6, 8: 8, 10: 4, 15: 6, 20: 8}[count]
    if corners == 8:
        order = 2 if count == 20 else 1
    nx = 10 if order == 2 or corners < 8 else 40
    x1 = L if full_solid else L / 2
    nodes, elems, grid = solid_mesh(0.0, x1, 2 * nx if full_solid else nx,
                                    ny_solid, 2, order if corners == 8 else 1)
    if corners < 8:
        elems = subdivide(nodes, elems, corners, count != corners, wedge_triangles)
    nsolid = len(nodes)
    shell, edge, tip = [], [], []
    if not full_solid:
        nxs, sh = 10, {}
        for i in range(nxs + 1):
            for j in range(ny_shell + 1):
                n = len(nodes) + 1
                sh[i, j] = n
                nodes[n] = (L / 2 + L / 2 * i / nxs, B * j / ny_shell, 0.0)
        shell = [[sh[i, j], sh[i + 1, j], sh[i + 1, j + 1], sh[i, j + 1]]
                 for i in range(nxs) for j in range(ny_shell)]
        edge = [sh[0, j] for j in range(ny_shell + 1)]
        tip = [(sh[nxs, j], (0.5 if j in (0, ny_shell) else 1.0) / ny_shell,
                B * j / ny_shell) for j in range(ny_shell + 1)]
    else:
        # midplane nodes of the end face, consistent weights across y
        imax = max(i for i, _, _ in grid)
        for j in range(order * ny_solid + 1):
            if order == 2:
                w = (1 if j in (0, 2 * ny_solid) else 4 if j % 2 else 2) / 6
            else:
                w = 0.5 if j in (0, ny_solid) else 1.0
            tip.append((grid[imax, j, order], w / ny_solid,
                        B * j / (order * ny_solid)))
    root = [n for n, (x, _, _) in nodes.items() if x == 0.0]

    R = rotation(rot)
    out = ["*NODE, NSET=NALL"]
    out += ["%d, %.12f, %.12f, %.12f" % ((n,) + apply(R, p))
            for n, p in nodes.items()]
    out.append("*ELEMENT, TYPE=%s, ELSET=ESOL" % etype)
    for e, conn in enumerate(elems, 1):
        row = lines([e] + conn, 10)
        row[:-1] = [r.rstrip(",") + "," for r in row[:-1]]
        out += row
    if shell:
        out.append("*USER ELEMENT, TYPE=US45, NODES=4, INTEGRATION POINTS=12,"
                   " MAXDOF=6")
        out.append("*ELEMENT, TYPE=US45, ELSET=ESH")
        out += ["%d, %d, %d, %d, %d" % ((len(elems) + e,) + tuple(c))
                for e, c in enumerate(shell, 1)]
        out += ["*NSET, NSET=NEDGE"] + lines(edge)
        out.append("*SURFACE, NAME=SFACE, TYPE=ELEMENT")
        out += [f"{e}, S{side}"
                for e, conn in enumerate(elems, 1)
                for side, face in enumerate(FACES[corners], 1)
                if all(nodes[conn[i]][0] == x1 for i in face)]
    out += ["*NSET, NSET=NROOT"] + lines(root)
    out += ["*NSET, NSET=NTIP"] + lines([n for n, _, _ in tip])
    out += ["*MATERIAL, NAME=EL", "*ELASTIC", "%g, %g" % (E, NU),
            "*SOLID SECTION, ELSET=ESOL, MATERIAL=EL"]
    if shell:
        out += ["*USER SECTION, ELSET=ESH, MATERIAL=EL, CONSTANTS=1",
                "%g" % T,
                "*SHELL TO SOLID COUPLING, NSET=NEDGE, SURFACE=SFACE"]
    out += ["*STEP, NLGEOM" if nlgeom else "*STEP", "*STATIC", "*BOUNDARY"]
    exact = None
    if rigid:
        U, W = rigid
        def motion(p):
            x = apply(R, p)
            cr = (W[1] * x[2] - W[2] * x[1], W[2] * x[0] - W[0] * x[2],
                  W[0] * x[1] - W[1] * x[0])
            return tuple(U[i] + cr[i] for i in range(3))
        for n in root:
            u = motion(nodes[n])
            out += ["%d, %d, %d, %.12e" % (n, d + 1, d + 1, u[d])
                    for d in range(3)]
        exact = {n: motion(p) for n, p in nodes.items()}
    else:
        out.append("NROOT, 1, 3")
        out.append("*CLOAD")
        # same end torque (2.0) whatever the end section discretization
        arm2 = sum(w * (y - B / 2) ** 2 for _, w, y in tip)
        for n, w, y in tip:
            f = {"fx": (100 * w, 0, 0), "fy": (0, 10 * w, 0),
                 "fz": (0, 0, w), "mx": (0, 0, w * (y - B / 2) * 2 / arm2)}[load]
            out += ["%d, %d, %.12e" % (n, d + 1, f[d])
                    for d in range(3) if f[d]]
    out += ["*NODE PRINT, NSET=NALL", "U", "*NODE PRINT, NSET=NROOT,"
            " TOTALS=ONLY", "RF", "*END STEP", ""]
    return "\n".join(out), nodes, tip, exact, nsolid


def run(ccx, work, name, **kw):
    text, nodes, tip, exact, nsolid = deck(**kw)
    with open(os.path.join(work, name + ".inp"), "w") as fh:
        fh.write(text)
    env = dict(os.environ, OMP_NUM_THREADS="1")
    result = subprocess.run([ccx, name], cwd=work, env=env, capture_output=True,
                            text=True)
    log = result.stdout + result.stderr
    path = os.path.join(work, name + ".dat")
    if result.returncode or "*ERROR" in log or not os.path.exists(path):
        sys.exit("ccx failed for %s\n%s" % (name, log[-3000:]))
    disp, total, mode = {}, None, None
    for line in open(path):
        if "displacements" in line:
            mode = "u"
        elif "total force" in line:
            mode = "f"
        else:
            t = line.split()
            if mode == "u" and len(t) >= 4:
                disp[int(t[0])] = tuple(map(float, t[1:4]))
            elif mode == "f" and len(t) == 3:
                total = tuple(map(float, t))
    return disp, total, nodes, tip, exact, nsolid


def tipvalue(disp, tip, load):
    if load == "mx":   # twist angle of the end section
        a, b = disp[tip[0][0]], disp[tip[-1][0]]
        return (b[2] - a[2]) / B
    d = {"fx": 0, "fy": 1, "fz": 2}[load]
    return sum(w * disp[n][d] for n, w, _ in tip)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("--keep", type=Path, help="directory for generated decks and solver output")
    parser.add_argument("--results", type=Path, help="write the measured errors and limits as JSON")
    args = parser.parse_args()
    ccx = args.solver.resolve()
    with tempfile.TemporaryDirectory() as temporary:
        work = args.keep or Path(temporary)
        work.mkdir(parents=True, exist_ok=True)
        return test_suite(ccx, work, args.results)


def test_suite(ccx, work, results_path):
    failed = 0
    results = []

    def check(label, value, limit):
        nonlocal failed
        ok = value <= limit
        failed += not ok
        results.append(dict(check=label, value=value, limit=limit, passed=ok))
        print("%s %-52s %.3e (limit %.1e)" %
              ("PASS" if ok else "FAIL", label, value, limit))

    motion = ((0.3e-3, -0.2e-3, 0.5e-3), (0.4e-3, 0.7e-3, -0.6e-3))
    cases = [("C3D20R matching", dict(order=2)),
             ("C3D20R non-matching", dict(order=2, ny_shell=5)),
             ("C3D8I non-matching", dict(order=1, ny_shell=3)),
             ("C3D20R inclined in space", dict(order=2, rot=(0.4, -0.7, 1.1)))]
    cases += [(etype, dict(etype=etype, order=1, ny_shell=3))
              for etype in ("C3D4", "C3D6", "C3D8", "C3D8R",
                            "C3D10", "C3D10T", "C3D15", "C3D20")]
    cases += [(etype + " triangular face", dict(etype=etype, order=1,
                                                ny_shell=3, wedge_triangles=True))
              for etype in ("C3D6", "C3D15")]
    for i, (label, kw) in enumerate(cases):
        disp, total, nodes, _, exact, _ = run(ccx, work, "rigid%d" % i,
                                              rigid=motion, **kw)
        size = max(abs(v) for u in exact.values() for v in u)
        err = max(abs(disp[n][d] - exact[n][d]) for n in nodes
                  for d in range(3)) / size
        check("rigid motion, displacement error, " + label, err, 2e-5)
        check("rigid motion, reaction force, " + label,
              max(map(abs, total)), 1e-5)

    disp, total, _, tip, _, _ = run(ccx, work, "tension", load="fx")
    exact = 100 * L / (E * B * T)
    check("tension, tip ux vs PL/EA (relative)",
          abs(tipvalue(disp, tip, "fx") / exact - 1), 0.01)
    check("tension, reaction balance", abs(total[0] + 100), 1e-4)

    disp, total, _, tip, _, _ = run(ccx, work, "nlgeom_tension",
                                   load="fx", nlgeom=True)
    check("NLGEOM axial tension, tip ux vs PL/EA (relative)",
          abs(tipvalue(disp, tip, "fx") / exact - 1), 0.015)
    check("NLGEOM axial tension, reaction balance", abs(total[0] + 100), 1e-4)

    limits = {"fx": 0.01, "fz": 0.03, "fy": 0.03, "mx": 0.06}
    for load, label in (("fx", "tension"), ("fz", "out-of-plane bending"),
                        ("fy", "in-plane bending"), ("mx", "torsion")):
        d1, _, _, t1, _, _ = run(ccx, work, "mixed_" + load, load=load)
        d2, _, _, t2, _, _ = run(ccx, work, "solid_" + load, load=load,
                                 full_solid=True)
        a, b = tipvalue(d1, t1, load), tipvalue(d2, t2, load)
        print("     %s: coupled %.6e  all-solid %.6e" % (label, a, b))
        check(label + " vs all-solid (relative)", abs(a / b - 1),
              limits[load])

    print("----\n%d failed; decks in %s" % (failed, work))
    if results_path:
        results_path.write_text(json.dumps(results, indent=2) + "\n")
    return int(bool(failed))


if __name__ == "__main__":
    sys.exit(main())
