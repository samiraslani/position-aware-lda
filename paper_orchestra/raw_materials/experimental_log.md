# Experimental log: label-free monitoring statistics for genomic surveillance

All numbers below are the actual outputs of the experiment scripts. **Every quantitative claim in the manuscript must match this file exactly.** Do not round in a way that changes a conclusion, and do not state a number that does not appear here.

## 1. Data and run configuration

| Item | Value |
|---|---|
| Source | Aligned SARS-CoV-2 spike protein matrix derived from GISAID |
| Total sequences | 352,239 |
| Countries in matrix | 101 |
| Collection dates | 30 December 2019 to 25 March 2024 |
| Alignment columns | 1273 |
| Metadata available | collection date, country (no lineage, no phylogeny, no submission date) |
| Entropy threshold h | 0.1 bits |
| Minimum window size | 50 sequences |
| Minimum sequences per country | 2000 |
| Window length | calendar month (period-start edges, `freq="MS"`) |
| K | 3 (and K = 1 for the ablation) |
| alpha_0, beta_0 | 0.1, 0.1 |
| Gibbs iterations / burn-in | 50 / 25 |
| Temperature T | 1.0 |
| Novelty quantile q | 0.99 |
| Ground-truth signature fraction rho | 0.8 |
| Matched false-alarm rate | 0.10 |
| Run-length requirement m | 2 windows |
| Buffer | 1 month either side |
| Bootstrap replicates | 2000 |
| Seed | 42 |

### England (the worked example)

| Item | Value |
|---|---|
| Sequences | 29,204 |
| Alignment columns retained | 83 of 1273 |
| Alphabet size A | 21 |
| Monthly windows | 45 |
| Smallest / largest window | 51 / 3894 sequences (76-fold variation) |
| Usable ground-truth events | 5 |
| Excluded lineage | Omicron BA.1 |
| Runtime | 41.9 s |

### Scope

Twenty-eight countries attempted, **21 retained**, 7 excluded for too few windows or too few usable lineage events to support an AUC. Across the 21 countries the evaluation rests on **89 lineage emergence events**.

Excluded countries and reasons:

| Country | Events | Reason |
|---|---|---|
| Austria | 4 | growth=0, quiet=11 |
| China | 6 | growth=0, quiet=11 |
| India | 2 | growth=12, quiet=15 (too few events) |
| Poland | 4 | growth=4, quiet=5 |
| Singapore | 3 | growth=0, quiet=16 |
| Turkey | 4 | growth=10, quiet=5 |
| Wales | 5 | growth=1, quiet=6 |

## 2. England ground truth (reconstructs the wave order correctly)

| Lineage | First >=1% | First >=50% | Peak prevalence | Peak date | Usable |
|---|---|---|---|---|---|
| B.1.177 (20E/EU1) | 2020-07-01 | 2020-10-01 | 0.682 | 2020-11-01 | yes |
| Alpha (B.1.1.7) | 2020-11-01 | 2021-01-01 | 0.885 | 2021-02-01 | yes |
| Delta (B.1.617.2) | 2021-04-01 | 2021-05-01 | 1.000 | 2021-11-01 | yes |
| Omicron BA.1 | 2022-01-01 | never | 0.085 | 2022-01-01 | **no** |
| Omicron BA.2 | 2022-01-01 | 2022-01-01 | 1.000 | 2022-05-01 | yes |
| Omicron BA.4/BA.5 | 2022-04-01 | 2022-06-01 | 0.944 | 2022-08-01 | yes |

**Omicron BA.1 is not scorable in these data.** In the December 2021 England window (n = 2235) the BA.1-defining residues occur at about 1%, where in reality BA.1 exceeded half of England's sequences that month. It peaks at 8.5% here and never reaches 50%, so no growth interval exists and the labelling rule excludes it. The signature definitions are correct — the Omicron residues appear exactly as published once BA.2 arrives — so this is a property of the sample, not of the method. **No claim about BA.1 detection can be supported by these data.**

Note for the figure caption: the B.1.177 prevalence curve rises again through 2021 because its discriminating residue A222V recurs in Delta sublineages. That is a property of the marker, not a second B.1.177 wave.

## 3. Main detector comparison (21 countries, 89 events)

Friedman test on per-country ranks of 14 detectors:

| k | N countries | alpha | Friedman chi2 | p | Nemenyi critical difference |
|---|---|---|---|---|---|
| 14 | 21 | 0.05 | 71.608 | 4.05e-10 | 4.33 rank units |

The global null that all detectors are equivalent is rejected, **but eleven of the fourteen detectors are not distinguishable from the top-ranked one** under Nemenyi. Only the fixed-bandwidth MMD, the novel-residue fraction and the MMD permutation test are separated from the leader. This is the main result of the comparison.

Full table, ordered by mean rank. `Delta AUC` is the paired difference against the best paLDA reading (the evidence shift at K = 3) with a Wilcoxon signed-rank p; with thirteen such comparisons the Bonferroni threshold is p < 0.0038. "Disting." is the Nemenyi verdict against the top-ranked detector, which is the comparison that controls the family-wise error rate. "Detect." is the detection rate over the 89 events and "Lead" the median lead in days, both at a matched 10% false-alarm rate; "Early" is the fraction of detections preceding the 1% crossing.

| Detector | Family | Rank | AUC | sd | Delta AUC | Wilcoxon p | Disting. | Detect. | Lead (d) | Early |
|---|---|---|---|---|---|---|---|---|---|---|
| paLDA evidence shift (K=3) | paLDA | 4.12 | 0.778 | 0.091 | — | — | no | 0.787 | -31 | 0.229 |
| Profile symmetric KL | Marginal | 4.74 | 0.749 | 0.127 | 0.029 | 0.517 | no | 0.753 | -30 | 0.373 |
| paLDA evidence shift (K=1) | paLDA | 5.17 | 0.760 | 0.097 | 0.018 | 0.040 | no | 0.787 | -31 | 0.271 |
| paLDA mean evidence (K=3) | paLDA | 6.55 | 0.732 | 0.116 | 0.046 | 0.0071 | no | 0.764 | -45 | 0.206 |
| paLDA flagged fraction (K=3) | paLDA | 7.14 | 0.723 | 0.105 | 0.055 | 0.0090 | no | 0.753 | -31 | 0.239 |
| MMD, matching kernel | Marginal | 7.43 | 0.706 | 0.115 | 0.072 | 0.0038 | no | 0.787 | -30 | 0.357 |
| paLDA flagged fraction (K=1) | paLDA | 7.60 | 0.712 | 0.102 | 0.066 | 0.0033 | no | 0.787 | -30 | 0.286 |
| Profile Hellinger | Marginal | 7.62 | 0.695 | 0.126 | 0.083 | 0.0090 | no | 0.674 | -30 | 0.367 |
| MMD, Gaussian (median heuristic) | Kernel | 7.76 | 0.700 | 0.128 | 0.078 | 0.0063 | no | **0.809** | **0** | **0.417** |
| Hamming distance | Distance | 7.98 | 0.713 | 0.101 | 0.065 | 0.0055 | no | 0.730 | -59 | 0.231 |
| HSIC vs window label | Kernel | 8.29 | 0.691 | 0.116 | 0.087 | 0.0014 | no | 0.742 | 0 | 0.409 |
| MMD, Gaussian (fixed bandwidth) | Kernel | 8.76 | 0.683 | 0.123 | 0.095 | 0.0015 | **yes** | 0.742 | -30.5 | 0.348 |
| Novel residue fraction | Distance | 8.95 | 0.633 | 0.144 | 0.145 | 0.0016 | **yes** | 0.461 | -59 | 0.171 |
| MMD permutation test | Kernel | 12.90 | 0.520 | 0.051 | 0.258 | 9.5e-07 | **yes** | 0.000 | — | — |

Bootstrap 95% intervals on the paired Delta AUC against the paLDA evidence shift (K=3): flagged fraction K=3 [0.017, 0.091]; flagged fraction K=1 [0.031, 0.101]; mean evidence [0.018, 0.072]; evidence shift K=1 [0.002, 0.036]; profile symmetric KL [-0.017, 0.079]; MMD Gaussian [0.029, 0.132]; MMD fixed bw [0.053, 0.137]; MMD matching [0.031, 0.113]; HSIC [0.041, 0.133]; Hamming [0.026, 0.102]; profile Hellinger [0.034, 0.135]; novel residue [0.071, 0.215]; MMD permutation [0.219, 0.299].

### Two conclusions to draw

**The evaluation is underpowered to rank near-equivalent detectors.** Taken individually, the paLDA evidence shift appears to beat Hamming distance (Delta AUC 0.065, p = 0.0055), HSIC (0.087, p = 0.0014) and the Gaussian MMD (0.078, p = 0.0063). **None of these survives the Nemenyi comparison**, and the reference itself was chosen after seeing the results. Report both columns so the difference between the two procedures is visible, and rely on the Nemenyi verdict.

**What can be claimed is a floor, not a ranking.** The paLDA evidence shift attains mean AUC 0.778 and the best mean rank; a profile symmetric KL that uses no model, no fitting and no latent variables attains 0.749 and is second. On this evidence paLDA is competitive with the best model-free alternative and clearly better than the weakest baselines, and nothing stronger should be asserted.

### Per-country AUC (selected detectors, 21 countries)

| Country | growth | quiet | events | paLDA shift | profile KL | paLDA flagged | MMD rbf | Hamming | MMD perm |
|---|---|---|---|---|---|---|---|---|---|
| Australia | 4 | 16 | 3 | 0.703 | 0.750 | 0.547 | 0.766 | 0.531 | 0.562 |
| Belgium | 7 | 8 | 4 | 0.875 | 0.786 | 0.821 | 0.768 | 0.857 | 0.562 |
| Brazil | 13 | 19 | 4 | 0.704 | 0.692 | 0.623 | 0.688 | 0.711 | 0.526 |
| Canada | 15 | 18 | 5 | 0.700 | 0.822 | 0.761 | 0.659 | 0.654 | 0.465 |
| Denmark | 9 | 14 | 4 | 0.817 | 0.873 | 0.774 | 0.651 | 0.865 | 0.444 |
| England | 12 | 23 | 5 | 0.790 | 0.699 | 0.808 | 0.663 | 0.714 | 0.538 |
| France | 12 | 20 | 4 | 0.825 | 0.867 | 0.750 | 0.738 | 0.642 | 0.458 |
| Germany | 11 | 15 | 4 | 0.758 | 0.855 | 0.718 | 0.842 | 0.770 | 0.567 |
| Indonesia | 5 | 9 | 3 | 0.644 | 0.422 | 0.733 | 0.511 | 0.744 | 0.556 |
| Israel | 5 | 15 | 4 | 0.640 | 0.667 | 0.540 | 0.600 | 0.540 | 0.427 |
| Italy | 12 | 19 | 5 | 0.851 | 0.873 | 0.759 | 0.794 | 0.741 | 0.542 |
| Japan | 13 | 20 | 5 | 0.842 | 0.765 | 0.838 | 0.831 | 0.762 | 0.550 |
| Mexico | 10 | 11 | 4 | 0.873 | 0.691 | 0.850 | 0.655 | 0.759 | 0.545 |
| Netherlands | 9 | 15 | 4 | 0.815 | 0.837 | 0.593 | 0.830 | 0.681 | 0.500 |
| Russia | 4 | 13 | 3 | 0.750 | 0.442 | 0.904 | 0.327 | 0.885 | 0.538 |
| Scotland | 5 | 9 | 5 | 0.822 | 0.733 | 0.778 | 0.600 | 0.789 | 0.400 |
| South Korea | 8 | 19 | 4 | 0.678 | 0.730 | 0.559 | 0.664 | 0.553 | 0.553 |
| Spain | 14 | 18 | 6 | 0.663 | 0.778 | 0.635 | 0.782 | 0.647 | 0.528 |
| Sweden | 6 | 16 | 4 | 0.969 | 0.823 | 0.786 | 0.771 | 0.781 | 0.562 |
| Switzerland | 13 | 10 | 5 | 0.731 | 0.700 | 0.662 | 0.662 | 0.631 | 0.508 |
| USA | 11 | 30 | 4 | 0.891 | 0.918 | 0.739 | 0.897 | 0.715 | 0.583 |

## 4. The summary statistic matters more than the model

Three readings of the **same** fitted models differ substantially:

| Reading | Mean rank | Mean AUC |
|---|---|---|
| Flagged fraction (what the method alarms on) | 7.14 | 0.723 |
| Mean evidence | 6.55 | 0.732 |
| Evidence shift | 4.12 | 0.778 |

Paired difference between flagged fraction and evidence shift: **0.055, 95% CI [0.017, 0.091], better in 17 of 21 countries**, Wilcoxon p = 0.0090. Thresholding at the reference window's 0.99 quantile discards the rest of the score distribution, and that loss is measurable. Replacing the flagged fraction by the evidence shift costs nothing: it is the same fit, summarised differently.

By contrast the mixture itself contributes little. With the summary held fixed, **K = 3 beats K = 1 by Delta AUC 0.018, 95% CI [0.002, 0.036], p = 0.040** — nominally positive, but neither Bonferroni-significant across the thirteen comparisons made nor separable under Nemenyi. The position-aware mixture structure, which is the model's distinguishing feature, is not doing much of the detection work on this task.

## 5. Kernel statistics: timeliness, not discrimination

The motivating hypothesis was that a characteristic kernel sees the joint distribution over sequences whereas profile baselines see only per-position marginals. **That hypothesis is not supported for discrimination.** Gaussian-kernel MMD attains mean AUC 0.700 against 0.706 for the matching-kernel MMD, which provably **is** a marginal statistic; the difference is negligible and runs the wrong way.

Timeliness, at a matched 10% false-alarm rate over 89 events:

| Detector | Events | Detected | Detection rate | Median lead (d) | Mean lead (d) | Fraction before 1% crossing |
|---|---|---|---|---|---|---|
| MMD, Gaussian (median heuristic) | 89 | 72 | 0.809 | 0 | -25.8 | 0.417 |
| MMD, matching kernel | 89 | 70 | 0.787 | -30 | -39.5 | 0.357 |
| paLDA evidence shift (K=3) | 89 | 70 | 0.787 | -31 | -44.7 | 0.229 |
| paLDA evidence shift (K=1) | 89 | 70 | 0.787 | -31 | -44.5 | 0.271 |
| paLDA flagged fraction (K=1) | 89 | 70 | 0.787 | -30 | -37.0 | 0.286 |
| HSIC vs window label | 89 | 66 | 0.742 | 0 | -21.6 | 0.409 |
| MMD, Gaussian (fixed bandwidth) | 89 | 66 | 0.742 | -30.5 | -43.0 | 0.348 |
| paLDA mean evidence (K=3) | 89 | 68 | 0.764 | -45 | -48.5 | 0.206 |
| paLDA flagged fraction (K=3) | 89 | 67 | 0.753 | -31 | -46.0 | 0.239 |
| Profile symmetric KL | 89 | 67 | 0.753 | -30 | -37.5 | 0.373 |
| Hamming distance | 89 | 65 | 0.730 | -59 | -47.4 | 0.231 |
| Profile Hellinger | 89 | 60 | 0.674 | -30 | -26.2 | 0.367 |
| Novel residue fraction | 89 | 41 | 0.461 | -59 | -61.0 | 0.171 |
| MMD permutation test | 89 | 0 | 0.000 | — | — | — |

The kernel statistics trade a little discrimination for a meaningful gain in how early they fire, which is the axis a surveillance programme cares about. **Report this as a promising direction, not a result:** the ranking difference is inside the critical difference and the timeliness comparison was not pre-registered.

**HSIC is MMD in different notation.** Over 15 window pairs the two agree at Pearson r = 0.999 and Spearman rho = 0.96, with a near-constant ratio 0.135 +/- 0.041. This confirms the analytically expected behaviour: with a rank-one kernel on a binary label, HSIC is a class-balance-weighted reparameterisation of MMD rather than an independent test. It should not be reported as a second piece of evidence.

Kernel verification: the matching-kernel MMD equals the squared L2 distance between positional profiles to **6e-8**.

## 6. Calibration: a valid test is not a useful alarm

### The configured episode rule is badly miscalibrated

England, window sizes preserved exactly:

| Null | Replicates | P(at least one episode) | Mean episodes | 95th pct episodes | Null baseline b | Observed baseline b | Mean elevated windows |
|---|---|---|---|---|---|---|---|
| Global (sequences reassigned at random) | 200 | **0.735** | 1.15 | 3.0 | 0.0357 | 0.1869 | 5.56 |
| Blocked (dates permuted within 6-month blocks) | 200 | **1.000** | 4.75 | 5.0 | 0.0878 | 0.1869 | 10.78 |

The mechanism is visible in the rule itself: the null series have mean baseline b = 0.036 against the observed 0.187, so the delta = 0.01 excess is trivially exceeded. **The statistic itself is not at fault** — the observed maximum flagged fraction, 0.984, exceeds all 200 null maxima under both nulls (p < 0.005) — but the decision rule around it is.

### The same fragility without any simulation

The original implementation built windows with month-**end** edges (`freq="1ME"`), so each window spanned [last day of month M, last day of month M+1) and held almost entirely month M+1's sequences while carrying month M's label; every reported date was about one month later than its label, and the quarterly binning used for temporal dynamics carried the same defect at three times the size. Correcting to period-start edges and rerunning the pipeline unchanged in every other respect takes England **from three declared episodes to two**.

Surviving episodes after correction:

| Episode | Start | End | Peak flagged fraction | Alert date |
|---|---|---|---|---|
| 1 (Alpha) | 2020-12 | 2021-01 | 0.654 | 2021-01-31 |
| 2 (Omicron BA.2) | 2022-01 | 2022-02 | 0.984 | 2022-02-28 |

The lost one is the B.1.177-era episode of autumn 2020. Realignment moves the self-estimated baseline from 0.1485 to 0.1869, and the August 2020 window then scores **0.19626 against a threshold of 0.19691 — 21 of its 107 sequences flagged where 22 were needed**. One sequence in 107 decides whether England has two emergence episodes or three.

### Calibration is achievable

MMD permutation test on the same nulls, England, alpha = 0.05, 30 replicates:

| Null | Realised per-window false-alarm rate | 95% CI | P(spurious episode) |
|---|---|---|---|
| Global | 0.041 | [0.000, 0.099] | **0.10** (vs 0.735 for the configured rule) |
| Blocked | 0.358 | [0.326, 0.395] | 1.00 |

The calibration failure of the configured rule is therefore a property of that particular rule, not an unavoidable feature of the problem.

### But calibration is not sufficient

On the real England series the same test at alpha = 0.05 **flags 40 of 43 windows, including 95.7% of the windows the ground truth calls quiet** (observed detection rate 0.917). This is not a failure of the test; it is evidence that the null being tested — that consecutive months are draws from one distribution — is simply false almost everywhere. A continuously evolving pathogen population changes measurably every month, and with 500 sequences per window the test has ample power to see it. The same mechanism explains the blocked null, where within-block permutation leaves real turnover between blocks and the false-alarm rate rises to 0.358: it is detecting change that is genuinely present.

What a surveillance programme needs is not whether the distribution changed but whether it changed **enough to act on**, which is a question of effect size and not of significance. This is an argument for magnitude statistics carrying a tunable operating point, with permutation used to **calibrate that threshold** rather than to supply a p-value alarm; and it explains why the permutation test is the worst-ranked detector (mean rank 12.90, AUC 0.520) despite being the only exactly valid one among the fourteen.

## 7. The alarm is not an artefact of sampling depth

Window sizes span 51 to 3894 sequences, the novelty threshold is a quantile of the reference window's own scores, and the two largest flagged fractions fall where the monthly count collapses, so a sampling artefact was the most serious threat to the whole approach. **It does not survive testing.**

England, 25 replicates per depth:

| Depth | Horizon | Windows | rho(statistic, log n target) | rho(statistic, log n ref) | rho(threshold, log n ref) | AUC |
|---|---|---|---|---|---|---|
| native | 1 | 43 | -0.227 | -0.081 | -0.062 | 0.754 |
| native | 2 | 43 | -0.082 | 0.134 | -0.062 | 0.808 |
| 100 | 1 | 34 | -0.174 | — | — | 0.681 |
| 100 | 2 | 34 | -0.263 | — | — | 0.716 |
| 200 | 1 | 30 | -0.143 | — | — | 0.619 |
| 200 | 2 | 30 | -0.398 | — | — | 0.742 |
| 400 | 1 | 20 | -0.336 | — | — | 0.575 |
| 400 | 2 | 20 | -0.460 | — | — | 0.750 |

At native depth the statistic's rank correlation with log n is -0.082 for the target window and the threshold's is -0.062, both negligible. Equalising every window to a common depth preserves the episode structure and leaves AUC at 0.72, 0.74 and 0.75 (horizon 2) for d = 100, 200, 400 against 0.81 at native depth — far from the 0.5 a pure depth artefact would produce. The residual gap is consistent with the smaller number of windows surviving equalisation.

## 8. Residue attribution works, but the model does not contribute to it

Recovery of the rising lineage's published substitutions, **60 events in 21 countries**, background pool, ranking statistic and ground truth identical across pools:

| Warning pool | P@5 | P@10 | R@20 | Average precision |
|---|---|---|---|---|
| W_all — all warning-window sequences, no model | **0.810** | **0.687** | **0.963** | **0.986** |
| W_rand — random, size-matched | 0.795 | 0.687 | 0.960 | 0.958 |
| W_flag — paLDA-flagged (the method) | 0.757 | 0.662 | 0.865 | 0.897 |

Paired comparisons over the 60 events:

| Comparison | Mean Delta P@10 | Better | Worse | Tied | Wilcoxon p |
|---|---|---|---|---|---|
| flagged - all | -0.025 | 3 | 8 | 49 | 0.0745 |
| flagged - random | -0.025 | 8 | 12 | 40 | 0.0672 |

This is the strongest single result in the paper: ranking position-residue pairs by the signed Jeffreys contribution recovers the published lineage-defining substitutions of whichever lineage was in fact rising, with **average precision 0.986 and recall@20 0.963, using no labels of any kind**.

**But the model contributes nothing to it.** Restricting the warning pool to paLDA-flagged sequences is slightly *worse* than using all of them and is indistinguishable from a size-matched random subset. The flagged pool is smaller, and that is the whole of its effect. Report the attribution step as a property of the divergence statistic applied to an episode window, not as a benefit of the latent-variable model.

### England Alpha episode, top-ranked emerging residues

Ranked by signed Jeffreys contribution (p_pre is the frequency in the background window, p_warn among the episode's sequences):

| Rank | Position | Residue | p_pre | p_warn | Score | Alpha-defining |
|---|---|---|---|---|---|---|
| 1 | 501 | Y | 0.0007 | 0.906 | 6.450 | yes (N501Y) |
| 2 | 681 | H | 0.0007 | 0.903 | 6.424 | yes (P681H) |
| 3 | 982 | A | 0.0007 | 0.901 | 6.411 | yes (S982A) |
| 4 | 1118 | H | 0.0007 | 0.899 | 6.398 | yes (D1118H) |
| 5 | 570 | D | 0.0007 | 0.899 | 6.398 | yes (A570D) |
| 6 | 716 | I | 0.0036 | 0.899 | 4.935 | yes (T716I) |
| 7 | 145 | - | 0.0095 | 0.886 | 3.981 | yes (deletion 144) |
| 8 | 69 | - | 0.0415 | 0.917 | 2.711 | yes (deletion 69) |
| 9 | 70 | - | 0.0415 | 0.916 | 2.704 | yes (deletion 70) |

Every one of the nine highest-ranked rising residues is an Alpha-defining change, with no false positive before rank 10. The largest single contribution is N501Y, rising from frequency 0.0007 in the background window to 0.906 among the episode's sequences.

**A coordinate convention to state.** Alpha's published deletion Y144 is carried at column 145 in this alignment. Where an aligner places a gap within a run of deleted positions is a convention rather than a biological coordinate, so deletion targets are matched within +/- 1 column. The tolerance is applied identically to all three pools, so it cannot favour any of them; it raises every absolute figure in the attribution table and changes no comparison.

## 9. Timeliness

**No detector reliably alarms before a lineage reaches 1% prevalence.** The best, the Gaussian MMD, has a median lead of exactly zero and is early on 41.7% of events; the paLDA flagged fraction has a median lead of -31 days and is early on 23.9%. Against HaploCoV's reported mean of roughly 70 days before WHO recognition on 11.5 million clinical genomes, **no claim of earlier detection is available from these data, and none should be made.** The two episodes England retains after the windowing correction are Alpha, whose alert could not have issued before 31 January 2021 — after the lineage was already designated — and BA.2.

## 10. Implementation and verification

The reference sampler iterates over sequences and positions in Python and cannot deliver the several thousand model fits these experiments require. A vectorised sampler and a compiled kernel were written and **verified before use**:

| Check | Result |
|---|---|
| Vectorised sampler vs reference, common seed | bit-identical, max abs difference in theta_hat = 0 |
| Compiled kernel vs reference, 3000-sequence window (different random stream) | same posterior mode; after label matching max abs difference in theta_hat = 0.0000, Spearman rho = 1.000 between score vectors, identical flagging at the 0.95 and 0.99 quantiles |
| Compiled kernel speed-up | approximately 120x |
| Preprocessing vs established England entropy filter | same 83 of 1273 columns, max per-position entropy difference 4.4e-16 |
| Matching-kernel MMD vs squared L2 profile distance | agreement to 6e-8 |
| Unbiased MMD under the null | centred at zero |

## 11. Recommendations the Discussion should make

1. **Replace the episode rule.** Set the operating point from a permutation null on the *magnitude* statistic rather than from a self-estimated baseline plus delta, and report the realised false-alarm rate; this brings the spurious-episode rate from 73.5% to 10%. Do not substitute a p-value alarm.
2. **Report the evidence shift, not the flagged fraction.** The same fit, a strictly better summary, no additional cost.
3. **Justify K > 1 on a task where it matters, or drop it.** The mixture buys 0.018 AUC here, which survives neither multiplicity correction nor the Nemenyi comparison. Sub-lineage resolution is a more plausible setting than whole-population detection.
4. **Present attribution as a property of the divergence.** Drop the flagged-only pool, or keep it as a cost saving and report the precision it costs.
5. **Reconsider the name.** "paLDA" implies the per-sequence topic proportions of latent Dirichlet allocation, which the model does not have: it assigns one profile per sequence and is a mixture of unigrams in the sense of Blei et al. (2003), Section 4.2.

## 12. Limitations to state plainly

- The ground truth is retrospective and derived from published signatures rather than deposited Pango assignments, so it measures when a lineage's defining residues became common **in this sample**, not when a public-health agency designated it.
- The dataset is a subsample of GISAID with collection dates but **no submission dates**, so a genuine real-time replay — separating when a sequence was collected from when it became available — is not possible with these files. This remains the single experiment that would most strengthen any surveillance claim.
- Omicron BA.1 is not scorable here at all.
- Windows are monthly and no other length was tried.
- Kernel statistics are capped at 500 sequences per window, which bounds their power. Whether the joint structure is already visible in the marginals or 500 sequences is too few to estimate it was not separated; larger caps would separate the two explanations.
- The conventions rho = 0.8, the one-window buffer, and the attribution thresholds were fixed before results were seen and applied identically to every detector and pool, but they were not varied, so their influence is unquantified.
- 21 countries is enough to separate weak detectors from strong ones and not enough to rank the strong ones against each other. That is the explicit message of the critical-difference figure rather than a caveat to it.
