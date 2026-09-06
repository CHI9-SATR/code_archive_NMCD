#!/usr/bin/env python3
"""Render the Figure 1 TikZ source from the verified study-flow ledger."""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FLOW = ROOT / "data" / "study_flow_2026-08-26.json"
TEMPLATE = Path(__file__).with_name("fig1_strobe.template.tex")
OUTPUT = ROOT / "figures" / "fig1_strobe.tex"


def fmt(value: int | float | str) -> str:
    if isinstance(value, int):
        return f"{value:,}"
    if isinstance(value, float):
        return f"{value:.2f}"
    return str(value)


def main() -> None:
    values = json.loads(FLOW.read_text(encoding="utf-8"))
    tex = TEMPLATE.read_text(encoding="utf-8")
    for key, value in values.items():
        tex = tex.replace(f"@@{key.upper()}@@", fmt(value))
    unfilled = [token for token in tex.split() if token.startswith("@@")]
    if unfilled:
        raise ValueError(f"Unfilled study-flow token(s): {unfilled}")
    OUTPUT.write_text(tex, encoding="utf-8")
    pdf = OUTPUT.with_suffix(".pdf")
    prior_mtime = pdf.stat().st_mtime_ns if pdf.is_file() else -1
    completed = subprocess.run(
        ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", OUTPUT.name],
        cwd=OUTPUT.parent,
        check=False,
    )
    # MiKTeX on some Windows installations returns a non-zero process status
    # after successfully writing the PDF because its global log cannot be
    # updated.  Preserve a hard failure when no figure was produced.
    if completed.returncode and (
        not pdf.is_file() or pdf.stat().st_mtime_ns <= prior_mtime
    ):
        raise subprocess.CalledProcessError(completed.returncode, completed.args)
    print(f"Rendered {OUTPUT.with_suffix('.pdf')}")


if __name__ == "__main__":
    main()
