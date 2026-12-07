# Label-free monitoring statistics for genomic surveillance: an evaluation of position-aware mixture models, kernel two-sample tests and simpler baselines

Target venue: *Bioinformatics* (OUP), Original Paper, subject section "Sequence analysis".

## Problem statement

A genomic surveillance programme that sequences a respiratory pathogen continuously faces a recurring operational question: given the sequences that arrived this month, has the circulating population moved away from what the recent past predicts, and if so, which residues moved? The second half matters, because the analyst's next step depends on where the change sits (antigenic site, primer-binding region, or nothing at all).

Most SARS-CoV-2 infrastructure answers a neighbouring but different question: which named lineage does a sequence belong to (Pango nomenclature, the pangolin assignment tool, Nextstrain). That is definitional rather than anticipatory: a lineage must be recognised and named before sequences can be assigned to it. Unsupervised detectors exist (HaploCoV on clinical genomes; mixture models and ICA on wastewater), but they share a shape: each calls mutations against a reference first, then models the *frequency trajectory of a mutation or group of mutations*. Sequence-composition models (profile HMMs, MEME, topic models of sequence collections) retain the sequence but stop at description and never issue an alert.

What is missing between these two literatures is a monitoring statistic defined directly on an arriving aligned sequence, calibrated against the recent past, that both supports a population-level alert and identifies the residues responsible for that specific alert.

paLDA (position-aware latent Dirichlet allocation) is a proposal of exactly that form. **This paper is an evaluation of it, not a proposal of it.** The model itself is prior art in two literatures; the contribution is a quantitative evaluation that did not previously exist, and the headline findings are largely negative.

## The method under evaluation

paLDA is a Bayesian finite mixture of position-specific residue profiles fitted to aligned spike sequences. Each sequence is assigned to exactly one of K latent profiles, and each profile holds an independent residue distribution at every retained alignment column. A model is fitted on one month of sequences and used to score the following months by negative log marginal evidence; the alarm is the fraction of scores exceeding the reference month's own 0.99 quantile; residues driving an alarm are found by contrasting flagged sequences against the preceding background.

Three claims were untested before this work: that the evidence score is a good monitoring statistic, that the alarm is calibrated, and that the latent model contributes to the residue attribution.

## The three questions and their answers

1. **Is the evidence score a good monitoring statistic?** Compared against thirteen alternatives on 21 countries with a retrospective ground truth from published lineage-defining substitutions. Answer: competitive but not distinguishably best, and the particular summary the method alarms on (the flagged fraction) is worse than reading the same fitted model as a mean evidence shift.

2. **Is the alarm calibrated?** Answer: no. Under permutation nulls in which no lineage is emerging, the configured episode rule declares an emergence in 73.5% of series. A kernel two-sample test with a permutation p-value holds its nominal rate on the same nulls, and correcting an unrelated one-month windowing error changes England's episode count from three to two on a margin of one sequence in 107.

3. **Does the model contribute to the residue attribution?** Answer: no. Attribution uses empirical frequencies only; the model enters solely by selecting which sequences enter the comparison, and against a size-matched random subset that selection provides no benefit.

## What survives, and the framing the paper must keep

What survives is narrower than the original proposal and still worth reporting: a label-free monitoring statistic competitive with the best model-free alternative, robust to a 76-fold variation in sampling depth, whose residue attribution recovers published lineage-defining substitutions with average precision 0.99 — though that last result is a property of the divergence statistic rather than of the model. Two defects are reported because a surveillance team would otherwise adopt them unexamined: a miscalibrated alarm rule and an inert selection step.

The paper's register is an honest evaluation that reports negative results as the useful part. **Do not write it as a method paper that proposes paLDA.** Do not claim earlier detection, state-of-the-art performance, or that the mixture structure is doing the work.

## Model and notation (use exactly this notation)

Data: aligned SARS-CoV-2 spike sequences as numeric residue codes at 1273 alignment columns, with a collection date and a country. No lineage assignment, no phylogeny, no submission date.

**Entropy filter.** With f_p(a) the empirical frequency of residue a at column p within one country, H(p) = -sum_a f_p(a) log2 f_p(a); the retained column set is P = {p : H(p) >= h} with h = 0.1 bits. Sequences restricted to P over the observed alphabet A, |A| = A, give s_n in A^P. Sequences are partitioned into calendar-month windows D_1, D_2, ... with n_t = |D_t|, discarding windows with n_t < 50.

**Generative model.** phi ~ Dir(beta_0 1_K); theta_{k,p,.} ~ Dir(alpha_0 1_A); z_n ~ Cat(phi); s_{n,p} | z_n ~ Cat(theta_{z_n,p,.}), independently over k = 1..K, p = 1..P, n. Throughout alpha_0 = beta_0 = 0.1.

Note for the Methods section: each sequence is generated by exactly one latent profile; there is no per-sequence mixing over profiles, so **despite the name this is not an admixture model**. The single-assignment form is deliberate: a spike sequence is inherited from one parental lineage, and the restriction buys an exactly tractable per-sequence marginal likelihood.

**Collapsed Gibbs sampler.** With N_k^{-n} and N_{k,p,a}^{-n} the counts excluding sequence n,

Pr(z_n = k | z_{-n}, s) proportional to (beta_0 + N_k^{-n}) * prod_{p=1..P} (alpha_0 + N^{-n}_{k,p,s_{n,p}}) / (A alpha_0 + N_k^{-n}).

The denominator is A alpha_0 + N_k^{-n} because every sequence in profile k contributes exactly one residue to every position, so sum_a N_{k,p,a} = N_k for all p; the conditional is exact, not an approximation. Sampling is from q_T(k) proportional to exp(l_n(k)/T) with T = 1 throughout (the chain targets the posterior). Posterior summaries after burn-in B over retained sweeps S: theta_hat_{k,p,a} = mean over sweeps of (alpha_0 + N_{k,p,a})/(A alpha_0 + N_k); phi_hat_k = N_hat_k / sum_j N_hat_j.

Caveat to state: the posterior of a finite mixture is invariant to the K! relabellings, so these summaries are meaningful only if the chain stays in one labelling; no relabelling step is applied, and the verification section reports that two independent chains reach the same mode on these data.

**Monitoring statistics.** For each reference window r the model is refit on D_r alone (the reference is rolling, not frozen). Marginal log evidence l(s) = logsumexp_k [log phi_hat_k + sum_p log theta_hat_{k,p,s_p}], and OOD(s) = -l(s). The novelty threshold tau_r is the q = 0.99 quantile of the reference window's own scores under its own model. Three summaries at horizon h in {1,2}:

- Flagged fraction F = (1/n_{r+h}) sum_{s in D_{r+h}} 1[OOD^{(r)}(s) > tau_r]  — **the method's own statistic**
- Mean evidence M = (1/n_{r+h}) sum_{s in D_{r+h}} OOD^{(r)}(s)
- Evidence shift Delta = M - (1/n_r) sum_{s in D_r} OOD^{(r)}(s)

Each is computed at K = 3 and K = 1, so comparing Delta at the two values of K isolates the mixture's contribution with the summary held fixed. The point of including M and Delta is to separate "the evidence score is uninformative" from "the flagged fraction throws the evidence away".

**Kernel two-sample statistics.** phi(s) in {0,1}^{PA} is the one-hot embedding, so normalised Hamming distance d_H(x,y) = 1 - <phi(x),phi(y)>/P. Squared MMD between reference and target window distributions, estimated by the standard unbiased U-statistic. Two kernels: Gaussian k(x,y) = exp(-gamma d_H(x,y)^2), which is characteristic; and the matching kernel k(x,y) = 1 - d_H(x,y), which is linear in phi, so its MMD equals exactly the squared L2 distance between the two positional profiles — a marginal statistic in kernel notation, verified numerically to 6e-8, included deliberately as an anchor. The gap between it and the Gaussian MMD is the part of the signal living in the joint distribution rather than the marginals.

Gaussian bandwidth by the median heuristic on pooled distances. Two variants: `mmd_rbf` re-estimates the bandwidth per window pair (standard practice); `mmd_rbf_fixed` uses one bandwidth per country from a pooled sample, making the statistic commensurable along the series.

HSIC between the sequence and a binary reference/target label, HSIC = (N-1)^{-2} tr(KHLH) with H the centring matrix. Because the label kernel is rank one, this is a reparameterisation of MMD weighted by class balance rather than an independent test; it is included to verify that empirically rather than assert it.

Kernel statistics cost O(n^2) and window sizes span 51 to 3894, so both windows are subsampled to at most 500 sequences; this bounds cost and, more importantly, keeps the estimator's variance from tracking sequencing effort.

**Calibrated alarm.** Under the null that two windows are draws from one distribution the labels are exchangeable, so permuting them gives a p-value valid at any sample size with no baseline to estimate: p_hat = (1 + #{b : MMD^2_(b) >= MMD^2_obs}) / (1 + B) with B = 199. The pooled Gram matrix is built once, so each permutation costs only block sums. Detector `mmd_perm` reports -log10 p_hat.

**Model-free baselines.** With pi_r(a|p), pi_t(a|p) Dirichlet-smoothed (alpha_s = 0.5) positional profiles: profile symmetric KL; profile Hellinger; novel residue fraction (fraction of target sequences carrying a (position, residue) pair unseen in the reference); Hamming (fraction above the reference's own 0.99 quantile of mean Hamming distance to at most 200 reference sequences).

**Alarm rules.** The *configured rule* is the one the pipeline implements: baseline b = median of the first W = 6 target windows, window elevated when F_t > b + delta with delta = 0.01, an episode being a maximal run of at least m = 2 consecutive elevated windows. Because a run of m windows cannot be recognised until the last closes, the earliest an alert can issue is the end of the m-th elevated window, and every lead time is measured from that date. Note that b is re-estimated from each series' own first windows, so the rule has no fixed operating point. The *permutation rule* flags window t when p_hat_t <= alpha, with the same m = 2 run requirement; its operating point is fixed by alpha.

**Residue attribution.** With background pool B and warning pool W, Dirichlet-smoothed (alpha_s = 0.5) per-position frequencies p_pre and p_warn, and L(p,a) = log(p_pre/p_warn), rank (position, residue) pairs by the signed Jeffreys contribution sJ(p,a) = sign(p_pre - p_warn) (p_pre - p_warn) L(p,a); a pair is *emerging* when p_warn > p_pre, equivalently sJ < 0. The symmetric form is necessary rather than cosmetic: the forward contribution p_pre L(p,a) carries the factor p_pre, so a residue absent before an episode and dominant during it contributes almost nothing, and ranking by that quantity is structurally blind to exactly the residues of interest.

Neither sJ nor the smoothed frequencies involve theta_hat or phi_hat: attribution uses empirical frequencies alone. The model's only contribution is the choice of warning pool, so it is tested directly by comparing three pools with the background, the statistic and the ground truth held fixed: W_flag (episode-window sequences with OOD > tau), W_all (all episode-window sequences), W_rand (a uniformly drawn subset of W_all with |W_rand| = |W_flag|). The size-matched random pool is the control that decides the question: the flagged pool is small and enriched for unusual sequences, so without it any advantage could come from the pool being small rather than from the model having chosen it.

**Retrospective ground truth.** Because the matrix carries no lineage assignment, detection cannot be scored without an external definition of "a new lineage was spreading at time t". Let T_L be the published lineage-defining spike changes of lineage L as (position, residue) pairs, deletions encoded as the gap symbol. A raw, unfiltered sequence is assigned to L when it carries at least rho = 0.8 of them, and pi_L(t) is the resulting prevalence in window t. Signatures are applied to all 1273 columns, so the ground truth does not depend on the entropy filter the models see, and they are never shown to any detector. With t_L^(c) = min{t : pi_L(t) >= c}, the growth interval is G_L = [t_L^(0.01), t_L^(0.50)], and L is *usable* in a country only when both crossings exist. Windows are labelled +1 (growth) inside any G_L; -1 (buffer, excluded) within one month either side; 0 (quiet) otherwise. The buffer ensures a detector is not penalised for firing one window early or late when the question is discrimination rather than timing.

**Evaluation.** Discrimination is the Mann-Whitney AUC separating growth from quiet windows, mid-ranks for ties, percentile interval from resampling the two classes independently. Timeliness is at a *matched* operating point: the threshold is the (1-alpha) quantile of the statistic on quiet windows only, alpha = 0.10, so no detector gets a looser setting than another; the m = 2 run rule is applied and lead time Lambda_L = t_L^(0.01) - a_L in days, positive meaning early.

Detectors see identical windows, so they are compared as paired observations across countries. Reporting a Wilcoxon test against one chosen reference neither controls the family-wise error rate nor removes the arbitrariness of the reference, so the standard Demsar (2006) procedure is used: a Friedman test on per-country ranks for the global null, followed, only if rejected, by the Nemenyi post-hoc test with critical difference CD = q_alpha sqrt(k(k+1)/(6N)). Ranks are also robust to AUC not being commensurable across countries. Pairwise paired comparisons against a named reference are reported alongside, with Bonferroni correction stated explicitly.

## Key related work the literature review must cover and cite

The literature agent should find and cite these; group them as indicated. Do not invent references, and do not cite anything whose claims cannot be checked.

- **Mixtures of position-specific profiles (the model is prior art).** Pritchard, Stephens and Donnelly (2000), *Inference of population structure using multilocus genotype data*, Genetics — their no-admixture model, with alleles replaced by residues and loci by alignment columns, **is** the model fitted here; the two differences (a Dirichlet prior on mixing weights, haploid sequences) are minor and both anticipated in that paper. Blei, Ng and Jordan (2003) — the mixture of unigrams is the one-topic-per-document restriction of LDA, used there as the baseline LDA improves on (see their Section 4.2). Yin and Wang (2014) for short texts; Holmes, Harris and Quince (2012) for Dirichlet-multinomial mixtures of microbial community composition. Griffiths and Steyvers (2004) for the collapsed Gibbs sampler and for the two cautions this paper follows (label switching; recovered component count need not be biologically meaningful).
- **Profiles and motifs, different tasks, not competitors.** Bailey and Elkan (1994) MEME; Eddy (1998) profile HMMs. Both assume the signal is local and must be located; here coordinates are fixed and known and the question is temporal.
- **Topic models of nucleotide and viral sequence variation.** Wang and Mount (2024), NAR Genomics and Bioinformatics — LDA on nucleotide sequences; a precedent for likelihood-based novelty scoring and KL-based attribution, but their model is an admixture, their position is the document, and their analysis is static. Singh et al. (2022), Scientific Reports — dynamic topic model over monthly slices of 75,084 GISAID genomes recovering six mutational signatures; the closest temporal precedent, so monthly topic-prevalence tracking is **not** claimed as a contribution here. Their input is called mutations rather than the residue string, and their analysis is retrospective by their own account.
- **Turning change into an alert.** Chiara et al. (2023) HaploCoV, Communications Biology — the strongest comparator: prioritised 98.51% of VOC/VOI/VUM Pango lineages on roughly 11.5 million genomes, haplogroups designated a mean of about 70 days before WHO recognition (48 days for B.1.1.7). State plainly that its scoring system and threshold were selected on the same full dataset used for evaluation, so the lead times are not prospective, and that lineage labels enter at calibration. Lefebvre et al. (2025, PLOS Computational Biology) and ICA-Var (2025) on wastewater, which is pooled, so a per-sequence novelty score has no direct analogue; compare descriptively only.
- **Kernel two-sample tests and change detection.** Gretton et al. (2012) MMD; Gretton et al. (2005) HSIC; Harchaoui et al. (2008) and Li et al. (2015) for kernel change-point analysis. The relevance is specific: every model-free baseline here and in the surrounding literature compares two windows through per-position marginals, and a lineage assembled from residues already circulating can move the joint distribution a long way while barely moving any marginal; a characteristic kernel can in principle see that, and a permutation p-value for MMD is valid by construction.
- **Nomenclature and surveillance infrastructure.** Rambaut et al. (2020) Pango; O'Toole et al. (2021) pangolin; Hadfield et al. (2018) Nextstrain; Hodcroft et al. (2021) for B.1.177 spread in Europe.
- **Statistical comparison protocol.** Demsar (2006), Journal of Machine Learning Research.

## Positioning paragraph the Introduction should land

The unsupervised detectors reduce a genome to a set of called mutations before modelling, so the object monitored is a mutation frequency rather than a sequence. The sequence models retain the sequence but stop at description. paLDA sits between them; this paper asks whether that position buys anything, and finds that most of what it delivers is delivered as well by a profile divergence that uses no model at all.
