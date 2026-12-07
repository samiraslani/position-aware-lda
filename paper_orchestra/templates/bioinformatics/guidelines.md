# Bioinformatics (Oxford University Press) Paper Writing Guidelines

Below are the instructions for writing an **Original Paper** for the journal *Bioinformatics* in LaTeX.

## General Setup
* **Document Class:** `\documentclass[webpdf,contemporary,large,namedate]{oup-authoring-template}`. Do not change the class or its options.
* **Files:** `oup-authoring-template.cls` and `oup-abbrvnat.bst` must stay in the same folder as `template.tex`.
* **Do not load** `natbib`, `geometry`, `times`, `fancyhdr` or `hyperref` yourself. The class already loads natbib and sets the page layout.
* **Allowed extra packages:** `amsmath`, `amssymb`, `graphicx`, `booktabs`, `multirow`, `url` (already loaded). Avoid others.
* **Layout:** two-column page. Single-column floats use `figure` / `table`; full-width floats use `figure*` / `table*`.

## Peer Review and Authorship
* *Bioinformatics* uses **single-anonymised** review: author names and affiliations are visible. Do **not** anonymise.
* Keep the `\author`, `\address` and `\corresp` placeholders exactly as given. The authors will fill them in.
* Choose one subject section for `\subtitle{...}`: Genome analysis, Sequence analysis, Phylogenetics, Structural bioinformatics, Gene expression, Genetic and population analysis, Systems biology, Data and text mining, Databases and ontologies, Bioimage informatics.

## Paper Length
* **Original Paper:** at most **7 pages** in the journal template, about **5,000 words excluding figures and tables**.
* References count toward the 7 pages, so keep the bibliography focused (about 25–40 references).
* Material that does not fit belongs in Supplementary information. Refer to it as "Supplementary Section S1", "Supplementary Table S1", etc.
* In practice that is about 6 figures plus tables in total. Prefer single-column figures; use `figure*` only for multi-panel figures that need the width.

## Abstract
* The abstract must be **structured** with exactly these bold headings, in this order: **Motivation**, **Results**, **Availability and implementation**, **Contact**, **Supplementary information**.
* At most about **150 words** in total, excluding the Contact and Supplementary information lines.
* No citations, no equations, no undefined abbreviations.
* Keep the `\abstract{...}` command and its heading layout from `template.tex`. Only replace the placeholder sentences.
* **Availability and implementation** should state that the code is freely available and give the repository placeholder. Do not invent URLs.

## Section Structure
* Sections are numbered automatically. Use the order in `template.tex`: Introduction, Related Work, Methods, Results, Discussion, Conclusion.
* Use `\subsection` and `\subsubsection` freely inside Methods and Results. Avoid `\paragraph` runs longer than a few lines.
* The Methods section must give enough detail to reproduce the analysis: data, preprocessing, model, statistics, parameter values and evaluation protocol.
* **Back matter** (Acknowledgements, Funding, Conflict of interest, Data availability) is pre-filled by the authors. **Do not edit, remove or move it.**
* A data availability statement is mandatory and is already present.
* Use of AI tools must be disclosed; this is done in Acknowledgements. Do not remove it.

## Citations and References
* Citation style is **author–year** (natbib with `round`). Use `\citet{key}` for "Author et al. (Year) showed..." and `\citep{key}` for "(Author et al., Year)". Use `\citep{a,b}` for several works.
* Never use numeric citation commands, `[1]`, or footnotes for references.
* Only cite keys that exist in `references.bib`. Never invent a reference.
* Datasets are cited in the reference list (DataCite style, with a "[dataset]" tag) where possible.
* The bibliography commands at the end of `template.tex` (`\bibliographystyle{oup-abbrvnat}` and `\bibliography{references}`) must stay unchanged.

## Figures
* Figures are in the `figures/` folder. Include them with `\includegraphics[width=\linewidth]{file.pdf}` inside `figure`, or `[width=\textwidth]` inside `figure*`.
* Use only the figure files listed as available, with their exact file names. Do not create new figure files.
* Captions should be self-contained: a short bold-free first sentence stating what is shown, then panel descriptions "(a) ... (b) ...". Do not write "Figure 1" inside the caption text.
* Every figure and table must be referred to in the text (`Fig.~\ref{...}`, `Table~\ref{...}`), in numerical order.
* Place figures with `[t]` or `[!t]`.

## Tables
* Use `booktabs` (`\toprule`, `\midrule`, `\bottomrule`). No vertical rules.
* Put the caption **above** the table. Use `\small` or `\footnotesize` inside wide tables, or `table*` for full width.
* Report numbers with the precision given in the experimental log. Do not round in ways that change a conclusion.

## Mathematics
* Number displayed equations that are referred to later (`equation`, `align`). Use `\label` / `\eqref`.
* Define every symbol at first use. Keep notation consistent with the idea document.

## Style
* British or American spelling, but consistent throughout.
* Write in a measured scientific register. State limitations plainly. Do not overclaim: every quantitative claim must match the experimental log exactly.
* Spell out abbreviations at first use in the abstract and again in the main text.
