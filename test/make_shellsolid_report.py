#!/usr/bin/env python3
"""Build a self-contained verification PDF from shell-solid regression results."""

import argparse
import json
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.platypus import Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("pdf", type=Path)
    args = parser.parse_args()
    checks = json.loads(args.results.read_text())
    styles = getSampleStyleSheet()
    story = [
        Paragraph("US45 shell-to-solid coupling", styles["Title"]),
        Paragraph("Formulation and regression results", styles["Heading2"]),
        Paragraph(
            "Place <font name='Courier'>*SHELL TO SOLID COUPLING, NSET=edge, "
            "SURFACE=face</font> after <font name='Courier'>*USER SECTION</font>. "
            "Use the nodes of a US45 shell edge and an element-face surface on the solid. "
            "The meshes can have different nodal spacing.", styles["BodyText"]),
        Paragraph(
            "The solver integrates products of shell-edge and solid-face shape functions "
            "over the strip of solid face near the shell midsurface. For each shell node "
            "the resulting weights define a translation average and a weighted moment "
            "tensor. The tensor maps the moments of the solid displacements about their "
            "weighted center to an infinitesimal rotation. The center-to-shell offset "
            "corrects the translation, and six MPCs enforce the resulting motion.",
            styles["BodyText"]),
        Paragraph(
            "With NLGEOM the elements use their nonlinear formulation and the interface "
            "retains its reference-geometry coefficients. The axial test exercises "
            "that combination at small interface rotation. Finite interface rotations "
            "remain outside the formulation.", styles["BodyText"]),
        Paragraph("Verification", styles["Heading2"]),
        Paragraph(
            "A 10 × 2 × 0.2 strip uses E = 210,000 and Poisson ratio 0.3. "
            "The solid extends over the first half of the coupled strip. "
            "The tests impose infinitesimal rigid motion at the root or apply end loads "
            "with the root fixed. References are exact rigid motion, axial displacement "
            "PL/EA with P = 100, root force balance, and an equivalent all-solid strip.",
            styles["BodyText"]),
        Spacer(1, 8),
    ]
    grouped = [
        ("Rigid displacement, relative", "rigid motion, displacement error,"),
        ("Rigid reaction, absolute", "rigid motion, reaction force,"),
    ]
    rows = [["Check", "Cases", "Max error", "Limit", "Result"]]
    for title, prefix in grouped:
        group = [check for check in checks if check["check"].startswith(prefix)]
        rows.append(row(title, group))
    rows.extend(row(check["check"], [check]) for check in checks
                if not check["check"].startswith("rigid motion,"))
    table = Table(rows, colWidths=[247, 37, 65, 65, 54], repeatRows=1)
    table.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#183649")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.HexColor("#edf3f7"), colors.white]),
        ("ALIGN", (1, 0), (-1, -1), "RIGHT"),
        ("FONTSIZE", (0, 0), (-1, -1), 8),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
        ("TOPPADDING", (0, 0), (-1, -1), 5),
    ]))
    story += [
        table, Spacer(1, 8),
        Paragraph(
            "The rigid-motion cases cover C3D4, C3D6, C3D8, C3D8R, C3D8I, C3D10, "
            "C3D10T, C3D15, C3D20 and C3D20R. Both wedge face shapes are included. "
            "The C3D20R tests include an inclined strip and matching and nonmatching meshes.",
            styles["BodyText"]),
        Paragraph(
            "Reproduction: run test/run_shellsolid_tests.py with the compiled solver "
            "and --results results.json. Then run test/make_shellsolid_report.py "
            "results.json report.pdf in a Python environment with ReportLab.",
            styles["BodyText"]),
    ]
    args.pdf.parent.mkdir(parents=True, exist_ok=True)
    SimpleDocTemplate(str(args.pdf), pagesize=A4, topMargin=36, bottomMargin=36,
                      title="US45 shell-to-solid coupling", invariant=True).build(story)


def row(title, checks):
    worst = max(checks, key=lambda check: check["value"] / check["limit"])
    return [title, str(len(checks)), f'{worst["value"]:.3e}', f'{worst["limit"]:.1e}',
            "PASS" if all(check["passed"] for check in checks) else "FAIL"]


if __name__ == "__main__":
    main()
