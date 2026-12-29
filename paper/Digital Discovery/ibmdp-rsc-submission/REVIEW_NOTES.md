# Review Notes on `ibmdp-rsc-submission/` (Pre-Path-A Baseline)

This folder preserves the verbatim `20260929c` text reformatted into the official RSC two-column article template (with co-corresponding authors Tianchi Chen and Xiang Yu restored and abstract/TOC trimmed to RSC length limits).

**Do not submit this folder directly without reviewing the revisions in `../ibmdp-rsc-submission-pathA/`.**

## Known Issues Identified (Sean Wu & Jan Bíma, Nov 3, 2026 + Forensic Diagnostic)

1. **Population-level analysis (step-function & baseline framing):**
   - Compares first-batch loose-tolerance spend (\$800) against the \$5,200 full confirmatory panel ("85% below the full panel"), even though \$5,200 is only current practice when QSAR heuristics are inconclusive—not across all 220 compounds.
   - Pricing only the first step behaves as a two-level step function (\$4,000 at $\epsilon=0$ → \$800 for $\epsilon\ge 0.1$), largely driven by the two-tier cost schedule (\$400 vs. \$4,000), the hard equality match on measured $k_{\text{puu}}$, and the sharp kernel ($\lambda_{\text{eff}}=100$ for *in vitro* proxies collapsing $N_{\text{eff}}$ to $\sim 1.3$).

2. **"Preventing premature No-Go decisions" claim does not hold at matched cost:**
   - **Mixed tolerances:** Pairs the 48/59 confirmation count (measured at $\epsilon=0$, where median cost is \$4,000) with the 85% first-batch cost reduction (measured at $\epsilon\ge 0.1$).
   - **Near-blanket confirmation across bad compounds (cost uncounted):** At $\epsilon=0$, ~84% of the entire cohort receives a $k_{\text{puu}}$ recommendation—meaning $\ge 82\%$ (realistically ~84–86%) of the 132 bad compounds ($k_{\text{puu}} \le 0.5$) also receive a \$4,000 *in vivo* recommendation. On the shipped surrogate sweep (`cns220_synthetic_ibmdp_results.csv`), $\epsilon=0$ recommends $k_{\text{puu}}$ on 85.2% of good vs. 83.3% of bad compounds (QSAR-rejected: 82.4% good vs. 82.3% bad, spending \$485,600 on bad compounds).
   - **Unclassified vs. rejected split:** Of the 59 non-advanced good compounds, 27 are unclassified MID compounds that would already receive confirmatory testing under current practice; only 32 are explicit QSAR No-Gos (out of 113 QSAR-NoGo compounds: 32 good, 81 bad).
   - **Verified on real `multitier.csv` ($N=220$, exact LOO kernel matching `kernel_diagnostics.jl`):**
     - LOO belief `AUROC(L)` on the 113 QSAR-NoGo compounds is `0.456` at Stage 0 (QSAR only), `0.485` after 2 *in vitro* proxies (\$800), and `0.525` after all 3 *in vitro* assays (\$1,200).
     - Even after removing uninformative `qsar_mrt` (AUROC `0.506` overall / `0.436` in QSAR-NoGo) and log-transforming the skewed 100×–1,160× efflux ratios (which raises LOO `AUROC(L)` to `0.694` overall / `0.643` in QSAR-NoGo), a 2-stage *in vitro* → $k_{\text{puu}}$ gate still fails to beat random \$4,000 confirmation at the same total dollar spend (due to the 10–30% upfront *in vitro* cost ratio vs. moderate biological correlation).
     - Current MDP (`UncertaintyReductionMDP.jl`) enforces only a Go terminal condition ($L\ge\tau$) via transition rejection and has no explicit No-Go termination branch ($L \le \tau_{\text{NoGo}}$). Furthermore, 10/132 bad compounds (vs. 0/88 good) already satisfy $H(s_0)\le 0.1$ and $L(s_0)\ge 0.9$ at the root.

3. **Dense Results prose & confusing figure captions:**
   - Captions (especially Fig. 2 and Fig. 3) are ~200–250 words long and contain jargon/awkward phrasing (e.g., `"dearer $1,200 batch"` in Fig. 2's caption) better placed in SI Section S2.1.

## Resolution
See `../ibmdp-rsc-submission-pathA/` for the Path A revision addressing all items above.
