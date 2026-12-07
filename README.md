# paLDA: Position-aware Latent Dirichlet Allocation for Aligned Sequence Motif Discovery and Variant Surveillance

This repository accompanies a preprint describing **position-aware Latent Dirichlet Allocation (paLDA)**, a generative probabilistic model for **aligned biological sequences**. paLDA learns **latent motif profiles** that capture **position-specific residue patterns**, and provides **posterior estimates** that enable interpretable downstream analyses, including **variant emergence detection** and **residue-level attribution** in longitudinal surveillance data.

## Summary

paLDA is designed for settings where sequences are already aligned to a common coordinate system (e.g., protein multiple sequence alignments, reference-mapped viral proteins/genomes). Unlike classical topic models that ignore order, paLDA models each aligned position explicitly, enabling motif profiles to be interpreted as **position-resolved residue distributions**.

Key outcomes demonstrated in the preprint (England SARS-CoV-2 spike dataset):
- Identification of a small set of **distinct motif profiles** (final K = 3) capturing major population structure.
- **Interpretability** through per-position posterior residue probabilities.
- **Population-level distribution shift detection** over time using sequence log-evidence under a fixed historical model.
- **Residue-level attribution** of emergence episodes via Dirichlet-smoothed probability estimates and signed KL contributions.

## How it works, in four steps

Every figure below is drawn from the England results in `results/experiments/`.
Regenerate them with `python experiments/make_animations.py`.

**1. Keep only the columns that vary.** Most of the 1273 spike alignment columns
are identical in every sequence and carry no information about how the
population is changing. Filtering at 0.1 bits of Shannon entropy leaves 83.

![Entropy filter](assets/01_entropy_filter.gif)

**2. Find the residues that moved.** Comparing the residue frequencies of an
episode window against the month before it ranks position-residue pairs by a
signed Jeffreys contribution. On the England Alpha episode the top-ranked
residues are the published Alpha-defining substitutions, recovered without any
lineage labels. Residue letters in the strip are illustrative; the positions and
frequencies are real.

![Residue attribution](assets/02_attribution.gif)

**3. Score every sequence that arrived.** A model fitted on one month scores the
next month's sequences by their negative log marginal evidence. The alarm
statistic is the fraction exceeding the reference month's own 0.99 quantile.

![Per-sequence scoring](assets/03_scoring.gif)

**4. Watch the population move.** Lineage shares above, the paLDA alarm below,
with the two episodes England retains after the windowing correction shaded.

![Variant surge over time](assets/04_surge.gif)

A caveat worth reading alongside these: the evaluation in
[`paper_mystyle/`](paper_mystyle/) finds that step 4's alarm rule is
miscalibrated, and that step 2 works just as well without the model selecting
which sequences to compare.

## Running the pipeline

Two equivalent entry points run every stage described below end to end:

- **`paLDA_Pipeline.ipynb`** — notebook, figures rendered inline, all settings in a
  single Configuration cell. Use this to explore.
- **`run_full_pipeline.py`** — script, same stages, settings as command-line flags,
  every figure written to disk. Use this for batch runs and reproducibility.

### Install

The notebook and the script both need the `paLDA/` package folder to be importable.
Installing it is the most reliable way, and lets you run from any directory:

```bash
cd position-aware-lda
pip install -e .            # installs paLDA plus all dependencies
```

Or, without installing, just keep the notebook next to the `paLDA/` folder — the
setup cell walks up from the working directory to find it.

```bash
pip install -r requirements.txt    # dependencies only

jupyter lab paLDA_Pipeline.ipynb    # notebook: edit the Configuration cell, run all

# full run (monthly windows, all six stages)
python run_full_pipeline.py \
    --data ~/Downloads/RNA_Data/S.Data_Matrix_Filtered_GISAID_WORLD_Data \
    --country England \
    --out results/england

# fast smoke test on a subsample, roughly two minutes
python run_full_pipeline.py --quick --out results/quick

python run_full_pipeline.py --help   # all options
```

### Running somewhere else (Colab, a cluster, a shared machine)

You need three things present: the `paLDA/` folder, the dependencies, and the data
file `S.Data_Matrix_Filtered_GISAID_WORLD_Data` (about 6.4 MB).

Note that a fresh `git clone` will **not** give you the package: `paLDA/` has never
been committed to this repository. Zip the working copy and move that instead.

```python
# Colab, from an uploaded zip of the repository
from google.colab import files
files.upload()                      # pick position-aware-lda.zip
!unzip -q position-aware-lda.zip -d /content
%pip install -q -e /content/position-aware-lda
```

```python
# Colab, from Google Drive
from google.colab import drive
drive.mount('/content/drive')
PALDA_ROOT = '/content/drive/MyDrive/position-aware-lda'   # set in the setup cell
```

The notebook's setup cell auto-detects the package in the common cases and prints
what to do if it cannot find it.

### Stages

| Stage | What it does | Main outputs |
| --- | --- | --- |
| 1. Preprocessing | Numeric matrix to residue strings, entropy filtering | `01_positional_entropy.png`, `positional_entropy.csv` |
| 2. Discovery | Iterative Gibbs + TSI merging to select K | `02_discovery_*.png/html`, `tsi_by_round.csv`, `lda_results.pkl` |
| 3. Interpretation | Motif profile figure, per-motif residue signatures | `03_motif_profiles.png`, `motif_residue_signatures.csv` |
| 4. Sub-structure | Hierarchical refit inside the largest motif | `04_submotifs_of_motif*.png` |
| 5. Dynamics | Prevalence, positional drift, entropy, driver mutations | `dynamics/figures/*`, `motif_prevalence_by_window.csv` |
| 6. Surveillance | OOD emergence detection, signed-KL residue attribution | `06_ood_emergence_timeline.png`, `07_kl_attribution_episode*.png` |

### Notes on defaults

- `--temperature` defaults to **1.0**, not the `gibbs_sampling_lda` default of 10.0.
  A tempered sampler targets the posterior raised to 1/T rather than the posterior
  itself, so posterior means collected at T=10 are not posterior means. Pass
  `--temperature 10` to reproduce the original behaviour.
- `--kl-metric` defaults to `signed_jeffreys`. The manuscript's forward KL
  contribution, `p_pre · log(p_pre/p_warn)`, is weighted by `p_pre`, so a residue
  that is absent before an episode and dominant during it contributes almost
  nothing. Ranking by it surfaces only residues that disappear. Pass
  `--kl-metric skl` for the manuscript formula.
- `--quick` uses three-month windows, which makes the surveillance baseline span
  the Alpha wave and renders episode calls unreliable. Use it to check that the
  pipeline runs, not to read results off.
- `--k-init` set too high can leave a motif unoccupied. `compute_hamming_distance`
  indexes clusters by `np.unique(preds)`, so an empty motif makes the TSI matrix
  smaller than K and its indices stop lining up with motif labels. The script
  warns when this happens.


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

## How to Read the Key Figures

- Motif profile figure (England; K = 3):
  - One panel per motif.
  - Positions shown are those where the motif differs from others.
  - At each shown position, the top residues are displayed with heights proportional to posterior probability.

- Emergence detection figure (England):
  - Time series of flagged fractions under historical models (quantile-based thresholding).
  - Detected episodes correspond to sustained excursions above baseline.
  - Residue attribution plots summarize the highest-ranked residue shifts per episode.


## Citation and Attribution
Copyright (c) 2025 Shirin Amiraslani  
All Rights Reserved.

This repository is provided for academic evaluation purposes only.
You may not copy, modify, distribute, or use this software for
any commercial or research purposes without explicit written
permission from the author.

## Notes on Data Access

GISAID data access and redistribution are governed by GISAID terms. Users are responsible for complying with these terms and appropriately acknowledging contributing laboratories.
