Dear Editors of *Digital Discovery*,

We are pleased to submit our manuscript, **"Case-Guided Sequential Assay Planning in Drug Discovery,"** for consideration as a Full Paper in *Digital Discovery*.

Early-stage drug discovery relies on sequential Go/No-Go assay cascades—balancing fast, inexpensive *in vitro* proxies against slow, expensive, decisive *in vivo* endpoints. While reinforcement learning and Bayesian experimental design offer formal frameworks for sequential decision-making, standard approaches require either a mechanistic simulator or logged $(s, a, s')$ decision trajectories, neither of which exists in typical pharmaceutical archives containing only static endpoint tables of historical compounds.

In this work, we introduce the **Implicit Bayesian Markov Decision Process (IBMDP)**, a simulator-free, case-guided planning framework that converts static historical assay databases into an implicit Bayesian belief over relevant compound analogs, updates that belief via Bayes' rule as evidence accumulates, and plans resource-efficient assay batches using ensemble Monte Carlo Tree Search (MCTS-DPW). On a real-world central nervous system (CNS) brain-penetration cohort ($N = 220$ compounds under leave-one-out planning), IBMDP exposes a clear cost–confidence Pareto frontier—dropping median first-batch spend from \$4,000 (decisive *in vivo* $k_{\text{puu}}$) to \$800 (*in vitro* proxies, 85% below the \$5,200 full panel) as uncertainty tolerance relaxes—while recommending confirmatory *in vivo* testing for 48 of 59 viable compounds that fixed QSAR rules fail to advance. On a controlled synthetic benchmark with a computable per-trial optimum, IBMDP tracks the moving optimum in 91% of trials (vs. 35% for a deterministic value-iteration comparator).

We believe this manuscript is an ideal fit for *Digital Discovery* because it combines methodological innovation in data-driven experimental design with an industrial pharmaceutical ADME decision problem and complete, reproducible open-source artifacts. All code, benchmark scripts, a distribution-matched synthetic surrogate of the CNS cohort, and pointers to the publicly released de-identified assay matrix (`multitier.csv`) and public clearance dataset (`QComp`) are openly available at https://github.com/danielchen26/ibmdp-case-guided-planning (MIT License, tag `v1.0.0`, commit `c56ba63`), and will be archived with a persistent Zenodo DOI upon acceptance.

This manuscript is original, has not been published previously, and is not under consideration elsewhere. All authors have approved the manuscript and agree with its submission to *Digital Discovery*. All authors are (or were during the conduct of this work) employees of Merck & Co., Inc., Rahway, NJ, USA (MSD outside the US and Canada); no new experiments on live vertebrates, humans, or human samples were performed.

Thank you for your time and consideration.

Sincerely,

**Tianchi Chen** (Co-corresponding author)  
Decision Science, Merck & Co., Inc., Rahway, NJ, USA  
`tianchi.chen@merck.com`

**Xiang Yu** (Co-corresponding author)  
Pharmacokinetics, Dynamics, Metabolism & Bioanalytical, Merck & Co., Inc., Rahway, NJ, USA  
`xiang.yu2@merck.com`
