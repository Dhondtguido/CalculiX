#!/usr/bin/env python3
"""Adapt the abq2ccx output for the Abaqus built-up cantilever to US45."""

import argparse
from collections import defaultdict
from pathlib import Path
import re


def fields(line):
    return [field.strip() for field in line.split(",") if field.strip()]


def cards(text):
    blocks = []
    for line in text.splitlines():
        if line.startswith("**") or not line.strip():
            continue
        if line.startswith("*"):
            keyword, *parameters = fields(line.upper())
            options = dict(parameter.split("=", 1) if "=" in parameter else (parameter, "")
                           for parameter in parameters)
            blocks.append((keyword, options, line, []))
        else:
            blocks[-1][3].append(line)
    return blocks


def adapt(text, brick_type):
    blocks = cards(text)
    nodes = {}
    shell = {}
    element_sets = {}
    shell_surface = {}
    nodal_thickness = {}
    shell_rows = []
    centers = []
    extra_elements = defaultdict(list)

    for keyword, options, _, rows in blocks:
        if keyword == "*NODE":
            for row in rows:
                node, *coords = fields(row)
                nodes[int(node)] = tuple(map(float, coords))
        elif keyword == "*ELEMENT" and options["TYPE"] in {"S4", "S4R", "S8R"}:
            for row in rows:
                element, *conn = map(int, fields(row))
                shell[element] = conn
        elif keyword == "*NODAL THICKNESS":
            for row in rows:
                node_set, thickness = fields(row)
                nodal_thickness[node_set.upper()] = float(thickness)
        elif keyword == "*ELSET":
            ids = [int(value) for row in rows for value in fields(row)]
            if "GENERATE" in options:
                ids = [n for a, b, step in zip(ids[::3], ids[1::3], ids[2::3])
                       for n in range(a, b + 1, step)]
            element_sets[options["ELSET"]] = ids
        elif keyword == "*SURFACE" and options["NAME"].startswith("SHELL"):
            shell_surface[options["NAME"]] = rows

    next_node = max(nodes) + 1
    next_element = max(max(ids) for ids in element_sets.values()) + 1
    for element, conn in shell.items():
        quads = [conn]
        if len(conn) == 8:
            corners, midsides = conn[:4], conn[4:]
            # Evaluate the eight-node shape functions at the element center.
            center = [sum(nodes[n][i] for n in midsides) / 2
                      - sum(nodes[n][i] for n in corners) / 4 for i in range(3)]
            centers.append((next_node, *center))
            quads = [[corners[i], midsides[i], next_node, midsides[(i - 1) % 4]]
                     for i in range(4)]
            next_node += 1
        for index, quad in enumerate(quads):
            label = element
            if index:
                label = next_element
                extra_elements[element].append(label)
                next_element += 1
            shell_rows.append(", ".join(map(str, (label, *quad))))

    # abq2ccx preserves the unsupported coupling's surface pairs as comments.
    pairs = re.findall(r"^\*\* (Shell\w+), (Solid\d+)\s*$", text, re.MULTILINE | re.IGNORECASE)
    edges = defaultdict(set)
    for shell_name, solid_name in pairs:
        for row in shell_surface[shell_name.upper()]:
            element_set, side = fields(row.upper())
            # abq2ccx maps Abaqus E1..E4 to CalculiX S3..S6.
            edge = int(side[1:]) - 3
            if edge not in range(4):
                raise ValueError(f"Unexpected shell side {side}")
            for element in element_sets[element_set]:
                conn = shell[element]
                edges[solid_name].update((conn[edge], conn[(edge + 1) % 4]))
                if len(conn) == 8:
                    edges[solid_name].add(conn[4 + edge])
    if len(pairs) != 11 or len(edges) != 10:
        raise ValueError("Expected eleven shell surfaces grouped into ten physical joints")

    first_step = next(i for i, block in enumerate(blocks) if block[0] == "*STEP")
    first_end = next(i for i in range(first_step, len(blocks))
                     if blocks[i][0] == "*END STEP")
    loads = [row for keyword, _, _, rows in blocks[first_step:first_end]
             if keyword == "*CLOAD" for row in rows]
    if not loads:
        raise ValueError("Expected the first-step tip moment")

    output = ["** Abaqus built-up cantilever adapted for US45 and CalculiX."]
    sections = []
    for keyword, options, header, rows in blocks[:first_step]:
        if keyword == "*NODE":
            output.extend([header, *rows])
            output.extend(", ".join(map(str, center)) for center in centers)
        elif keyword == "*ELEMENT" and options["TYPE"] in {"S4", "S4R", "S8R"}:
            continue
        elif keyword == "*ELEMENT" and options["TYPE"] == "C3D8R":
            output.extend([f"*ELEMENT, TYPE={brick_type}", *rows])
        elif keyword == "*ELSET":
            if options["ELSET"].startswith(("_SHELL", "ABQ2CCX")):
                continue
            ids = element_sets[options["ELSET"]]
            expanded = [label for element in ids for label in (element, *extra_elements[element])]
            output.append(f'*ELSET, ELSET={options["ELSET"]}')
            output.extend(", ".join(map(str, expanded[i:i + 12]))
                          for i in range(0, len(expanded), 12))
        elif keyword == "*SHELL SECTION":
            section = options["ELSET"]
            thickness = (nodal_thickness[section] if "NODAL THICKNESS" in options
                         else float(fields(rows[0])[0]))
            sections += [f'*USER SECTION, ELSET={section}, '
                         f'MATERIAL={options["MATERIAL"]}, CONSTANTS=1', f"{thickness:g}"]
        elif keyword == "*NODAL THICKNESS" or (
                keyword == "*SURFACE" and options["NAME"].startswith("SHELL")):
            continue
        elif keyword == "*SOLID SECTION":
            output.append(header)
        else:
            output.extend([header, *rows])

    output += ["*USER ELEMENT, TYPE=US45, NODES=4, INTEGRATION POINTS=12, MAXDOF=6",
               "*ELEMENT, TYPE=US45", *shell_rows, *sections]
    for index, (surface, edge_nodes) in enumerate(edges.items(), 1):
        output += [f"*NSET, NSET=JOINT{index}", ", ".join(map(str, sorted(edge_nodes))),
                   f"*SHELL TO SOLID COUPLING, NSET=JOINT{index}, SURFACE={surface}"]
    output += ["*NSET, NSET=BENCH_TIP", "_G110, _G111",
               "*STEP", "*STATIC", "*CLOAD", *loads,
               "*NODE PRINT, NSET=BENCH_TIP", "U", "*END STEP"]
    return "\n".join(output) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("converted", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--brick-type", choices=("C3D8R", "C3D8I"), default="C3D8R",
                        help="replace the final solid segment for a sensitivity comparison")
    args = parser.parse_args()
    args.output.write_text(adapt(args.converted.read_text(), args.brick_type))


if __name__ == "__main__":
    main()
