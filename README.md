# paLDA: Position-aware Latent Dirichlet Allocation for Aligned Sequence Motif Discovery and Variant Surveillance

This repository accompanies a preprint describing **position-aware Latent Dirichlet Allocation (paLDA)**, a generative probabilistic model for **aligned biological sequences**. paLDA learns **latent motif profiles** that capture **position-specific residue patterns**, and provides **posterior estimates** that enable interpretable downstream analyses, including **variant emergence detection** and **residue-level attribution** in longitudinal surveillance data.

## Summary

paLDA is designed for settings where sequences are already aligned to a common coordinate system (e.g., protein multiple sequence alignments, reference-mapped viral proteins/genomes). Unlike classical topic models that ignore order, paLDA models each aligned position explicitly, enabling motif profiles to be interpreted as **position-resolved residue distributions**.

Key outcomes demonstrated in the preprint (England SARS-CoV-2 spike dataset):
- Identification of a small set of **distinct motif profiles** (final K = 3) capturing major population structure.
- **Interpretability** through per-position posterior residue probabilities.
- **Population-level distribution shift detection** over time using sequence log-evidence under a fixed historical model.
- **Residue-level attribution** of emergence episodes via Dirichlet-smoothed probability estimates and signed KL contributions.

## Algorithm Overview

### Inputs
- Aligned sequences: {s_n}_{n=1..N}, each of length P, over a residue alphabet A (including the gap symbol "-").
- Hyperparameters:
  - alpha = (alpha_1, ..., alpha_K): Dirichlet prior over dataset-level motif proportions.
  - beta_{k,p} = (beta_{k,p,a})_{a in A}: Dirichlet prior over the residue distribution for motif k at position p.

### Pre-processing (dimensionality reduction)
To focus modeling on informative variation, we apply **entropy-based filtering** over alignment columns and retain only positions above a chosen threshold. This reduces the *effective* sequence dimensionality while preserving variable (informative) sites.

### Generative model (paLDA)
paLDA is a hierarchical model:

1) Draw global motif proportions:
- phi ~ Dirichlet(alpha)

2) For each motif k = 1..K and position p = 1..P, draw a categorical residue distribution:
- theta_{k,p} ~ Dirichlet(beta_{k,p})

3) For each sequence n = 1..N:
- Draw a single motif assignment:
  - z_n ~ Categorical(phi)
- For each position p = 1..P, draw the observed residue:
  - a_{n,p} ~ Categorical(theta_{z_n,p})

A motif profile is the collection of position-specific residue distributions {theta_{k,p}}_{p=1..P}.

### Inference (collapsed Gibbs sampling)
Inference integrates out phi and {theta_{k,p}} using Dirichlet–Categorical conjugacy, and samples motif assignments z_n via collapsed Gibbs updates.

Posterior mean estimates:
- phi_hat_k: estimated motif prevalence
- theta_hat_{k,p,a}: estimated residue probability for residue a at position p under motif k

### Motif refinement and hierarchical analysis (optional)
To reduce redundancy among motifs:
- Initialize with K0 motifs
- Fit paLDA, measure motif separability (Topic Separation Index; TSI), merge weakly separated motifs, and refit
- Optionally refit paLDA within each motif to resolve substructure (hierarchical paLDA)

## Interpretable Outputs

paLDA provides posterior estimates that can be interpreted directly:
- Motif prevalence: phi_hat
- Motif signatures: theta_hat_{k,p,.} (a residue probability distribution at each aligned position)
- Motif comparisons: distributional distances (e.g., Hellinger distance) across motifs at each position

In the England motif figure (final K = 3):
- One panel per motif.
- The figure highlights positions where a motif differs from the others (based on a per-position distance threshold).
- At each highlighted position, the top residues are shown with heights proportional to their posterior probabilities.

## Posterior-driven Downstream Analyses

### 1) Variant emergence detection (population-level shift)
We detect distribution shifts by scoring sequences in future windows under a **fixed historical model**:

- Partition sequences into temporal windows {D_t}.
- For each t >= 3:
  - Fit paLDA on the historical reference window D_{t-2}.
  - Score sequences in D_{t-1} and D_t under the model from D_{t-2}.

For a sequence s = (a_1, ..., a_P), the marginal likelihood under the historical model is:
- p(s) = sum_{k=1..K} phi_hat_k * prod_{p=1..P} theta_hat_{k,p,a_p}

Define the out-of-distribution (OOD) score:
- OOD(s) = -log p(s)

Adaptive thresholding:
- Set tau_{t-2} as the 0.99 quantile of OOD(s) over sequences in D_{t-2}.
- Flag sequences in D_{t-1} and D_t as novel if OOD(s) > tau_{t-2}.

Window-level summary:
- Compute the fraction of flagged sequences per window.
- Declare an emergence episode when the flagged fraction exceeds a baseline by at least delta for m consecutive windows (m = 2 in the preprint).

### 2) Residue-level attribution (what changed)
To explain an emergence episode, we compare position-specific residue frequencies between:
- a pre-episode baseline period (pre), and
- the warning/emergence period (warn)

We estimate **Dirichlet-smoothed** residue probabilities at each position:
- p(a | p) = (c_{p,a} + alpha_smooth) / (sum_{a' in A} c_{p,a'} + alpha_smooth * |A|)

where c_{p,a} is the count of residue a at position p in the chosen sequence pool.

Signed per-residue KL contribution (as used in the manuscript):
- sKL_p(a) = p_pre(a | p) * log( p_pre(a | p) / p_warn(a | p) )

Ranking position–residue pairs by |sKL_p(a)| yields a concise list of the most episode-specific residue shifts.

## Dataset and Experimental Context (as used in the preprint)

- SARS-CoV-2 spike protein sequences sourced from the GISAID EpiCoV database.
- Curated and quality-controlled dataset assembled following the pipeline described by Vadim (see manuscript citation and acknowledgments).
- Sequences are mapped to a common reference coordinate system:
  - insertions removed
  - deletions represented with the gap symbol "-"
  - final aligned spike length: 1273 positions
- The England subset contains 29,204 sequences collected between 16 Feb 2020 and 10 Mar 2024.
- Final motif set for England: K = 3 (three interpretable motif profiles).

## How to Read the Key Figures (high level)

- Motif profile figure (England; K = 3):
  - One panel per motif.
  - Positions shown are those where the motif differs from others.
  - At each shown position, the top residues are displayed with heights proportional to posterior probability.

- Emergence detection figure (England):
  - Time series of flagged fractions under historical models (quantile-based thresholding).
  - Detected episodes correspond to sustained excursions above baseline.
  - Residue attribution plots summarize the highest-ranked residue shifts per episode.

## Repository Structure (suggested)

- paper/            LaTeX sources, figures, supplementary materials
- src/              Core model implementation (paLDA, Gibbs sampling, utilities)
- experiments/      Dataset-specific pipelines (windowing, OOD scoring, attribution)
- notebooks/        Exploratory analyses and figure generation

## Citation and Attribution
Copyright (c) 2025 Shirin Amiraslani  
All Rights Reserved.

This code is provided for academic evaluation purposes only.
You may not copy, modify, distribute, or use this software for
any commercial or research purposes without explicit written
permission from the author.

## Notes on Data Access

GISAID data access and redistribution are governed by GISAID terms. Users are responsible for complying with these terms and appropriately acknowledging contributing laboratories.
