"""Check complete, referentially valid ASCII FRD output for native beams.

Run in the solver working directory after cases 38 and 39. The two
synthetic cases reproduce Mecway's nodal and section-force requests.
This checks output integrity, not the interpretation of nodal BFOR
at a junction or the numerical accuracy of every beam-end force.
"""
from pathlib import Path
import math

EXPECTED_NODES = {1, 2, 3}
EXPECTED_ELEMENTS = {1: [1, 2], 2: [2, 3]}


def require(condition, path, message):
    if not condition:
        raise RuntimeError(f"{path}: {message}")


def check(path):
    nodes = set()
    elements = {}
    datasets = {}
    current = None
    eid = None
    ended = False
    for line in path.read_text(encoding="ascii").splitlines():
        fields = line.split()
        if not fields:
            continue
        tag = fields[0]
        if tag == "2C":
            current = "nodes"
        elif tag == "3C":
            current = "elements"
        elif tag == "-4":
            current = fields[1]
            datasets.setdefault(current, []).append({})
        elif tag == "-3":
            current = None
        elif tag == "9999":
            ended = True
        elif tag == "-1" and current is not None:
            ident = int(line[3:13])
            if current == "nodes":
                require(ident not in nodes, path, f"duplicate node {ident}")
                nodes.add(ident)
            elif current == "elements":
                eid = ident
                require(eid not in elements, path, f"duplicate element {eid}")
                elements[eid] = []
            else:
                block = datasets[current][-1]
                require(ident not in block, path,
                        f"duplicate {current} result at node {ident}")
                payload = line[13:]
                values = [float(payload[i:i+12].replace("D", "E"))
                          for i in range(0, len(payload), 12)
                          if payload[i:i+12].strip()]
                require(values and all(math.isfinite(v) for v in values),
                        path, f"missing or non-finite {current} values")
                block[ident] = values
        elif tag == "-2" and current == "elements":
            require(eid is not None, path, "connectivity without element")
            elements[eid].extend(int(v) for v in fields[1:])

    require(ended, path, "missing FRD end marker")
    require(nodes == EXPECTED_NODES, path, f"geometry nodes: {nodes}")
    require(elements == EXPECTED_ELEMENTS, path, f"connectivity: {elements}")
    for name in ("DISP", "STRESS", "BFOR"):
        require(name in datasets, path, f"missing {name} dataset")
        for block in datasets[name]:
            require(set(block) == nodes, path,
                    f"{name} node IDs {set(block)} != geometry {nodes}")
    tip = datasets["DISP"][-1][3]
    require(len(tip) >= 3 and abs(tip[2]) > 0., path,
            "missing or zero loaded-tip displacement")
    print(f"{path}: geometry, connectivity, DISP, STRESS and BFOR passed")


if __name__ == "__main__":
    for stem in ("38_b31e_mecway_frd", "39_b31t_mecway_frd"):
        check(Path(stem + ".frd"))
