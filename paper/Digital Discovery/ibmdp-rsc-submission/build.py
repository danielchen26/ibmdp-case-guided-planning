#!/usr/bin/env python3
"""Compile the official RSC Digital Discovery submission package.

Builds:
  1. ibmdp-rsc-ESI.pdf  (Supplementary Information, pass 1)
  2. ibmdp-rsc-main.pdf (Official RSC two-column article)
  3. ibmdp-rsc-ESI.pdf  (final cross-reference pass against main .aux)
  4. toc-entry.pdf      (Standalone 8 cm x 4 cm TOC graphical abstract + <=20-word text)
and verifies all cross-document references via check-xr-fallbacks.py.
"""

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def ensure_tex_on_path():
    if shutil.which("pdflatex"):
        return
    appdata = os.environ.get("APPDATA", "")
    if appdata:
        tinytex_bin = Path(appdata) / "TinyTeX" / "bin" / "windows"
        if tinytex_bin.is_dir():
            os.environ["PATH"] = f"{tinytex_bin}{os.pathsep}{os.environ['PATH']}"
    if not shutil.which("pdflatex"):
        sys.exit("ERROR: pdflatex not found on PATH. Install TinyTeX or MiKTeX first.")


def run_step(cmd, label):
    proc = subprocess.run(cmd, cwd=HERE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode != 0:
        out = proc.stdout.decode("utf-8", errors="replace")
        tail = "\n".join(out.splitlines()[-40:])
        sys.exit(f"ERROR: {label} failed (exit {proc.returncode}):\n{tail}")


def build_doc(stem, run_bibtex=True):
    print(f"\n=== Building {stem}.tex ===", flush=True)
    pdflatex = ["pdflatex", "-interaction=nonstopmode", "-file-line-error", f"{stem}.tex"]
    run_step(pdflatex, f"pdflatex pass 1 ({stem})")
    if run_bibtex:
        run_step(["bibtex", stem], f"bibtex ({stem})")
    run_step(pdflatex, f"pdflatex pass 2 ({stem})")
    run_step(pdflatex, f"pdflatex pass 3 ({stem})")


def summarize(stem):
    pdf = HERE / f"{stem}.pdf"
    log_text = (HERE / f"{stem}.log").read_text(encoding="utf-8", errors="replace")
    m = list(re.finditer(r"Output written on .* \((\d+) pages", log_text))
    pages = m[-1].group(1) if m else "?"
    undef = len(
        re.findall(
            r"There were undefined references|Citation.*undefined|\?\?",
            log_text,
        )
    )
    overfull = len(re.findall(r"Overfull \\hbox", log_text))
    size_kb = pdf.stat().st_size / 1024
    print(f"  {pdf.name:<22} {pages:>3} pages   {size_kb:7.1f} KB   undef/??: {undef}   overfull: {overfull}")


def main():
    ensure_tex_on_path()
    # 1. Build ESI first so ibmdp-rsc-ESI.aux is available to main
    build_doc("ibmdp-rsc-ESI", run_bibtex=True)
    # 2. Build official RSC two-column main article
    build_doc("ibmdp-rsc-main", run_bibtex=True)
    # 3. Final pass on ESI so ESI resolves all main refs without fallback warnings
    print("\n=== Final cross-reference pass on ibmdp-rsc-ESI.tex ===", flush=True)
    run_step(
        ["pdflatex", "-interaction=nonstopmode", "-file-line-error", "ibmdp-rsc-ESI.tex"],
        "pdflatex final pass (ibmdp-rsc-ESI)",
    )
    # 4. Build standalone TOC entry sheet
    if (HERE / "toc-entry.tex").exists():
        build_doc("toc-entry", run_bibtex=False)

    # 5. Verify cross-document reference fallbacks
    print("\n=== Running check-xr-fallbacks.py ===", flush=True)
    res = subprocess.run([sys.executable, "check-xr-fallbacks.py"], cwd=HERE)
    if res.returncode != 0:
        sys.exit(res.returncode)

    print("\n=== Build complete ===")
    summarize("ibmdp-rsc-main")
    summarize("ibmdp-rsc-ESI")
    if (HERE / "toc-entry.pdf").exists():
        summarize("toc-entry")


if __name__ == "__main__":
    main()
