Dear Editors of *Digital Discovery*,

We are pleased to submit our manuscript, **"Case-Guided Sequential Assay Planning in Drug Discovery,"** for consideration as a Full Paper in *Digital Discovery*.

Early-stage drug discovery relies on sequential assay cascades balancing fast, inexpensive *in vitro* proxies against slow, expensive, decisive *in vivo* endpoints. Whereas most sequential experimental design in computational chemistry selects which *molecules (rows)* to test next within a fixed assay (e.g., active learning or Bayesian optimization), ADMET teams also face *per-compound adaptive assay (column) selection*: deciding which batch of assays to run next on a specific candidate when neither a mechanistic simulator, logged $(s, a, s')$ decision trajectories, nor a predefined causal Adverse Outcome Pathway graph exists, only a static spreadsheet of historical compound profiles.

In this work, we introduce the **Implicit Bayesian Markov Decision Process (IBMDP)**, a structure-free, case-guided planning framework that adapts nonparametric sequential feature/test planning to early-discovery ADMET assay cascades. Rather than training parametric generative surrogates or scoring static feature subsets for a separate predictor, IBMDP uses continuous similarity-reweighted historical records directly as an evolving Bayesian belief (updated via Bayes' rule as evidence arrives) and as a multi-step transition simulator inside ensemble Monte Carlo Tree Search (MCTS-DPW), combining free *in silico* QSAR priors at $t = 0$ with reliability-weighted wet-lab measurements, parallel assay batching, and operational Go-range and confidence stopping constraints ($L(s_t) \ge \tau$, $H(s_T) \le \epsilon$) to generate per-compound cost–tolerance Pareto fronts. On a controlled synthetic benchmark with a computable per-trial optimum, IBMDP's ensemble tracks the shifting optimal assay in 91% of trials (versus 35% for a deterministic value-iteration comparator sharing the similarity estimator). On a real-world central nervous system (CNS) brain-penetration cohort ($N = 220$ compounds under leave-one-out planning), IBMDP maps per-compound first-batch cost–tolerance fronts: prioritizing the decisive *in vivo* $k_{\text{puu}}$ assay on ~84% of compounds across active and inactive classes at zero residual-uncertainty tolerance ($\epsilon = 0$, bypassing redundant *in vitro* assays relative to the full confirmatory panel), and shifting median first-batch recommendations to inexpensive *in vitro* proxies once uncertainty tolerance is relaxed ($\epsilon \ge 0.1$). We report the single-tolerance boundaries transparently, including why selective good-versus-bad enrichment on this cohort is limited by proxy predictiveness and the absence of an explicit No-Go stopping branch.

We believe this manuscript is a strong fit for *Digital Discovery* because it combines methodological work in simulator-free experimental planning with an industrial pharmaceutical ADMET dataset and complete, reproducible open-source artifacts. All code, benchmark scripts, a distribution-matched synthetic surrogate of the CNS cohort, and pointers to the publicly released de-identified CNS assay matrix (`IBMDPDesigns.jl`) and public clearance dataset (`QComp`) are openly available at https://github.com/danielchen26/ibmdp-case-guided-planning (MIT License, tag `v1.0.0`, commit `c56ba63`), and will be archived with a persistent Zenodo DOI upon acceptance.

This manuscript is original, has not been published previously, and is not under consideration elsewhere. All authors have approved the manuscript and agree with its submission to *Digital Discovery*. All authors are (or were during the conduct of this work) employees of Merck & Co., Inc., Rahway, NJ, USA (MSD outside the US and Canada); no new experiments on live vertebrates, humans, or human samples were performed.

Thank you for your time and consideration.

Sincerely,

**Tianchi Chen** (Co-corresponding author)  
Decision Science, Merck & Co., Inc., Rahway, NJ, USA  
`tianchi.chen@merck.com`

**Xiang Yu** (Co-corresponding author)  
Pharmacokinetics, Dynamics, Metabolism & Bioanalytical, Merck & Co., Inc., Rahway, NJ, USA  
`xiang.yu2@merck.com`
