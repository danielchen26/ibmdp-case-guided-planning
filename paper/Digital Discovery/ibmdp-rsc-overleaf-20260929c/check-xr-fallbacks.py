#!/usr/bin/env python3
"""Verify the cross-document reference fallbacks in the RSC main text and ESI.

ibmdp-rsc-main.tex and ibmdp-rsc-ESI.tex reference each other through xr-hyper.
An imported label resolves only while the peer document's .aux is present in the
compile directory; when it is absent the reference would print "??" in the
typeset PDF with no LaTeX error. Each document therefore registers a hard-coded
number per cross-document label via \\xrfb, and \\ibmdpxr prints it as a fallback.

This script checks the two invariants that make that safe:

  1. every label reached through \\mainref/\\maineqref (from the ESI) or
     \\esiref/\\esieqref (from the main text) has a registered fallback, and
  2. every registered fallback equals the number the peer .aux currently gives.

Run it from the directory holding the two .tex files and their freshly built
.aux files, after any change that can move a number.  Exit status 0 = clean.
"""

import re
import sys
from pathlib import Path

MAIN = "ibmdp-rsc-main"
ESI = "ibmdp-rsc-ESI"

# (document whose source is scanned, macros that cross the boundary, peer .aux)
DIRECTIONS = [
    (ESI, ("mainref", "maineqref"), MAIN),
    (MAIN, ("esiref", "esieqref"), ESI),
]


def strip_comments(line):
    return re.split(r"(?<!\\)%", line, 1)[0]


def aux_labels(stem):
    """label -> the string \\ref prints for it, from a .aux file."""
    out = {}
    text = Path(f"{stem}.aux").read_text()
    for m in re.finditer(r"\\newlabel\{([^}]*)\}\{\{([^}]*)\}\{", text):
        out.setdefault(m.group(1), m.group(2))
    return out


def registered(stem):
    """label -> fallback value declared with \\xrfb in a .tex preamble."""
    out = {}
    for line in Path(f"{stem}.tex").read_text().split("\n"):
        for m in re.finditer(r"\\xrfb\{([^}]*)\}\{([^}]*)\}", strip_comments(line)):
            out[m.group(1)] = m.group(2)
    return out


def used(stem, macros):
    """label -> number of cross-document uses in a .tex body."""
    out = {}
    pattern = re.compile(r"\\(?:" + "|".join(macros) + r")\{([^}]*)\}")
    for line in Path(f"{stem}.tex").read_text().split("\n"):
        for m in pattern.finditer(strip_comments(line)):
            out[m.group(1)] = out.get(m.group(1), 0) + 1
    return out


def main():
    missing = [f"{s}{e}" for s in (MAIN, ESI) for e in (".tex", ".aux")
               if not Path(f"{s}{e}").exists()]
    if missing:
        print("FAIL: run this from the directory holding the two .tex files and "
              "their freshly built .aux files.")
        print(f"  not found here ({Path.cwd()}): {', '.join(missing)}")
        if any(m.endswith(".aux") for m in missing):
            print("  a missing .aux usually just means that document has not been "
                  "compiled yet.")
        return 2

    problems = []
    for stem, macros, peer in DIRECTIONS:
        uses = used(stem, macros)
        fallbacks = registered(stem)
        truth = aux_labels(peer)
        print(f"{stem}.tex -> {peer}.aux : "
              f"{len(uses)} labels, {sum(uses.values())} uses")

        for label, n in sorted(uses.items()):
            want = truth.get(label)
            have = fallbacks.get(label)
            if have is None:
                problems.append(f"{stem}.tex: no \\xrfb fallback for `{label}' "
                                f"({n} use(s)); it would print ?? without {peer}.aux")
            elif want is None:
                problems.append(f"{stem}.tex: `{label}' is not defined in "
                                f"{peer}.aux at all")
            elif have != want:
                problems.append(f"{stem}.tex: fallback for `{label}' is "
                                f"`{have}' but {peer}.aux says `{want}'")
            else:
                print(f"  ok  {label:<34} {have}  x{n}")

        for label in sorted(set(fallbacks) - set(uses)):
            problems.append(f"{stem}.tex: \\xrfb registers `{label}' but nothing "
                            f"references it across the file boundary")

    if problems:
        print("\nFAIL")
        for p in problems:
            print(f"  - {p}")
        return 1
    print("\nOK: every cross-document reference has a fallback, "
          "and every fallback matches the peer .aux.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
