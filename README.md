# paLDA: Position-aware Latent Dirichlet Allocation for Aligned Sequence Motif Discovery and Variant Surveillance

This repository accompanies a preprint describing **position-aware Latent Dirichlet Allocation (paLDA)**, a generative probabilistic model for **aligned biological sequences**. paLDA learns **latent motif profiles** that capture **position-specific residue patterns**, and provides **posterior estimates** that enable interpretable downstream analyses, including **variant emergence detection** and **residue-level attribution** in longitudinal surveillance data.

## Summary

paLDA is designed for settings where sequences are already aligned to a common coordinate system (e.g., protein multiple sequence alignments, reference-mapped viral genomes). Unlike classical topic models that ignore order, paLDA models each aligned position explicitly, enabling motif profiles to be interpreted as **position-resolved residue distributions**.

Key outcomes demonstrated in the preprint (England SARS-CoV-2 spike dataset):
- Identification of a small set of **distinct motif profiles** (final `K=3`) capturing major population structure.
- Clear **interpretability** through per-position posterior residue probabilities.
- **Population-level distribution shift detection** over time using sequence log-evidence under a fixed historical model.
- **Residue-level attribution** of emergence episodes via Dirichlet-smoothed probability contrasts and signed KL contributions.

## Algorithm Overview

### Inputs
- A set of aligned sequences \(\{s_n\}_{n=1}^N\), each of length \(P\), over a residue alphabet \(A\) (including a gap symbol).
- Hyperparameters:
  - \(\boldsymbol{\alpha}\): Dirichlet prior over dataset-level motif proportions.
  - \(\boldsymbol{\beta}_{k,p}\): Dirichlet prior over residue distributions for motif \(k\) at position \(p\).

### Pre-processing (dimensionality reduction)
To focus modeling on informative variation, we apply **entropy-based filtering** over alignment columns and retain only positions above a chosen threshold. This reduces the effective dimensionality while preserving variable (informative) sites.

### Generative model (paLDA)
- Draw global motif proportions:
  - \(\boldsymbol{\phi} \sim \mathrm{Dirichlet}(\boldsymbol{\alpha})\)
- For each motif \(k\) and position \(p\), draw a categorical residue distribution:
  - \(\boldsymbol{\theta}_{k,p} \sim \mathrm{Dirichlet}(\boldsymbol{\beta}_{k,p})\)
- For each sequence \(n\):
  - Draw a single motif assignment:
    - \(z_n \sim \mathrm{Categorical}(\boldsymbol{\phi})\)
  - For each position \(p\), draw the observed residue:
    - \(a_{n,p} \sim \mathrm{Categorical}(\boldsymbol{\theta}_{z_n,p})\)

This yields a motif profile as a collection of position-specific residue distributions \(\{\boldsymbol{\theta}_{k,p}\}_{p=1}^P\).

### Inference (collapsed Gibbs sampling)
We integrate out \(\boldsymbol{\phi}\) and \(\boldsymbol{\Theta}\) using Dirichlet–Categorical conjugacy and sample motif assignments \(z_n\) via collapsed Gibbs updates. Posterior mean estimates are then computed:
- \(\widehat{\phi}_k\): estimated motif prevalence
- \(\widehat{\theta}_{k,p,a}\): estimated residue probabilities per motif and position

### Motif refinement and hierarchical analysis (optional)
To reduce redundancy among motifs:
- Initialize with \(K_0\) motifs
- Fit paLDA, measure motif separability (Topic Separation Index; TSI), merge weakly separated motifs, and refit
- Optionally refit paLDA within each motif to resolve substructure (hierarchical paLDA)

## Interpretable Outputs

paLDA provides posterior estimates that can be interpreted directly:
- **Motif prevalence** via \(\widehat{\boldsymbol{\phi}}\)
- **Motif signatures** as position-specific residue probability profiles \(\widehat{\boldsymbol{\theta}}_{k,p,\cdot}\)
- **Motif comparisons** using distributional distances (e.g., Hellinger distance) across motifs at each position

In the main results figure for England (final \(K=3\)):
- Each motif panel highlights positions where that motif differs from others (using a Hellinger-distance threshold).
- For each differing position, the top residues are shown with heights proportional to posterior probabilities.

## Posterior-driven Downstream Analyses

### 1) Variant emergence detection (population-level shift)
We detect distribution shifts by scoring sequences in future windows under a **fixed historical model**:
- Partition sequences into temporal windows \(\{\mathcal{D}_t\}\)
- Train paLDA on a historical window (e.g., \(\mathcal{D}_{t-2}\))
- Score sequences in subsequent windows (e.g., \(\mathcal{D}_{t-1}\), \(\mathcal{D}_t\)) using the marginal likelihood
- Define OOD score as negative log-evidence:
  - \(\mathrm{OOD}(s) = -\log p(s)\)
- Set an adaptive novelty threshold using a high reference quantile (e.g., 0.99)
- Track the fraction of flagged sequences per window; sustained excursions indicate emergence episodes

### 2) Residue-level attribution (what changed)
To explain an emergence episode, we compare residue distributions between:
- A pre-episode baseline set of windows, and
- The warning/emergence windows

We estimate **Dirichlet-smoothed** position-wise residue probabilities and compute signed per-residue KL contributions, then rank position–residue pairs by magnitude to obtain a concise list of episode-specific drivers.

## Dataset and Experimental Context (as used in the preprint)

- Application to SARS-CoV-2 spike protein sequences from the GISAID EpiCoV database.
- Analysis emphasizes the England subset (29,204 sequences; Feb 2020–Mar 2024).
- Sequences are mapped to a reference coordinate system; insertions removed and deletions represented as gaps; final aligned length is 1,273 positions.
- Final motif set for England: **K = 3**, producing three interpretable motif profiles aligned with major population structure.
- Temporal surveillance using fixed historical models yields strong OOD excursions aligned with major VOC transitions; residue-level attribution highlights known defining spike sites during these episodes.

## How to Read the Figures (high level)

- Motif profile figure (England):
  - One panel per motif.
  - Only positions with meaningful motif differences are displayed.
  - Within each displayed position, the top residues (highest posterior probability) are shown.

- Emergence detection figure (England):
  - Time series of flagged fractions under historical models (adaptive thresholding).
  - Shaded intervals indicate detected episodes.
  - Associated bar plots summarize the highest-ranked residue shifts per episode (signed KL contributions).

## Repository Structure (suggested)

- `paper/`  
  LaTeX sources, figures, supplementary materials.
- `src/`  
  Core model implementation (paLDA, Gibbs sampling, utilities).
- `experiments/`  
  Dataset-specific pipelines (England, other countries), windowing, OOD scoring, attribution.
- `notebooks/`  
  Exploratory analyses and figure generation scripts.
- `data/` (optional; see GISAID terms)  
  This repository should not redistribute GISAID sequence data unless permitted. Prefer storing derived/aggregated artifacts and scripts.

## Citation and Attribution

If you use this code or build on this work, please cite the associated preprint.  
The curated and quality-controlled dataset and preprocessing pipeline were assembled following Vadim’s work (referenced in the manuscript and acknowledgments).  

## Notes on Data Access

GISAID data access and redistribution are governed by GISAID terms. Users are responsible for complying with these terms and appropriately acknowledging contributing laboratories.
