"""Command line interface:  python -m interlab <command>"""
from __future__ import annotations

import argparse
import json
import random
import sys
from pathlib import Path

from . import __version__
from .core import UNITS, by_material, outlier_tests, precision, read_results


def _fmt(x: float, digits: int = 3) -> str:
    return "n/a" if x != x else f"{x:.{digits}g}"


def precision_markdown(results, unit: str) -> str:
    out = ["# Precision of the method (ISO 5725-2)", "",
           f"Results in {unit}. s_r: repeatability standard deviation. s_R: reproducibility standard deviation. "
           "r and R: repeatability and reproducibility limits (2.8 times the standard deviation). "
           "HorRat: observed RSD_R divided by the RSD_R predicted by the Horwitz function with Thompson's modification.", "",
           "| Material | Labs | Results | Mean | s_r | s_R | RSD_r % | RSD_R % | r | R | Predicted RSD_R % | HorRat |",
           "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in results:
        out.append(f"| {r.material} | {r.labs} | {r.results} | {_fmt(r.mean, 4)} | {_fmt(r.s_r)} | {_fmt(r.s_R)} | {_fmt(r.rsd_r)} | {_fmt(r.rsd_R)} | "
                   f"{_fmt(r.r_limit)} | {_fmt(r.R_limit)} | {_fmt(r.predicted_rsd_R)} | {_fmt(r.horrat)} |")
    notes = [(r.material, n) for r in results for n in r.notes]
    if notes:
        out += ["", "## Notes", ""] + [f"- {m}: {n}." for m, n in notes]
    return "\n".join(out) + "\n"


def outliers_markdown(tests) -> str:
    out = ["# Outlier tests (ISO 5725-2)", "",
           "A statistic above the 5% critical value marks a straggler; above the 1% critical value, an outlier. "
           "A flagged laboratory should be investigated before any result is removed.", "",
           "| Material | Test | Laboratory | Statistic | Critical 5% | Critical 1% | Verdict |", "|---|---|---|---|---|---|---|"]
    for material, t in tests:
        out.append(f"| {material} | {t.test} | {t.lab} | {t.statistic:.3f} | {t.critical_5:.3f} | {t.critical_1:.3f} | {t.verdict} |")
    return "\n".join(out) + "\n"


def synth(labs: int, replicates: int, levels, seed: int) -> str:
    """SYNTHETIC results: one laboratory is given a bias and one a poor repeatability."""
    rng = random.Random(seed)
    lines = ["# SYNTHETIC data made by `interlab synth`. Not real measurements.", "lab,material,value"]
    for name, level in levels:
        for i in range(1, labs + 1):
            lab_effect = rng.gauss(0, 0.07 * level)
            if i == labs:
                lab_effect += 0.45 * level          # a biased laboratory
            sd = 0.05 * level * (4.0 if i == 2 else 1.0)   # laboratory 2 has poor repeatability
            for _ in range(replicates):
                lines.append(f"L{i:02d},{name},{max(0.0, level + lab_effect + rng.gauss(0, sd)):.2f}")
    return "\n".join(lines) + "\n"


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="interlab", description="Precision statistics and outlier tests for an inter-laboratory study.")
    p.add_argument("--version", action="version", version=f"interlab {__version__}")
    sub = p.add_subparsers(dest="command", required=True)
    for name, text in (("precision", "repeatability, reproducibility and HorRat for each material"),
                       ("outliers", "Cochran's and Grubbs' tests for each material")):
        c = sub.add_parser(name, help=text)
        c.add_argument("csv", help="results: lab, material, value (one row per replicate)")
        c.add_argument("--material", help="use only this material")
        c.add_argument("--out", help="write the Markdown table to this file")
        c.add_argument("--json", dest="json_out", help="write the result as JSON to this file")
        if name == "precision":
            c.add_argument("--unit", choices=sorted(UNITS), default="ppb", help="unit of the values, needed for the Horwitz prediction (default ppb)")
    s = sub.add_parser("synth", help="write a SYNTHETIC example file (not real measurements)")
    s.add_argument("out")
    s.add_argument("--labs", type=int, default=8)
    s.add_argument("--replicates", type=int, default=2)
    s.add_argument("--seed", type=int, default=1)
    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.command == "synth":
            if args.labs < 3 or args.replicates < 2:
                raise ValueError("use at least 3 laboratories and 2 replicates")
            text = synth(args.labs, args.replicates, [("puree_Pb_5ppb", 5.0), ("puree_Pb_10ppb", 10.0), ("puree_Pb_20ppb", 20.0)], args.seed)
            Path(args.out).write_text(text, encoding="utf-8")
            print(f"wrote SYNTHETIC results to {args.out}")
            return 0
        groups = by_material(read_results(args.csv))
        if args.material:
            if args.material not in groups:
                raise ValueError(f"material not found: {args.material}")
            groups = {args.material: groups[args.material]}
        if args.command == "precision":
            results = [precision(groups[m], m, args.unit) for m in sorted(groups)]
            md, payload = precision_markdown(results, args.unit), [r.as_dict() for r in results]
        else:
            tests = [(m, t) for m in sorted(groups) for t in outlier_tests(groups[m])]
            md, payload = outliers_markdown(tests), [dict(material=m, **t.as_dict()) for m, t in tests]
        if args.out:
            Path(args.out).write_text(md, encoding="utf-8")
        else:
            sys.stdout.write(md)
        if args.json_out:
            Path(args.json_out).write_text(json.dumps(payload, indent=2), encoding="utf-8")
    except (ValueError, OSError, ArithmeticError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
