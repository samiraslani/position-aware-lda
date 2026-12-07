# PaperOrchestra input folder

Everything [PaperOrchestra](https://github.com/google-research/paper-orchestra)
needs to draft the paLDA evaluation paper for *Bioinformatics* (OUP).

```
paper_orchestra/
├── raw_materials/
│   ├── idea_dense.md          framing, model, notation, related work to cite
│   ├── experimental_log.md    every number, as markdown tables
│   └── figures/
│       ├── info.json          file name + caption for each figure
│       └── fig*.pdf           the six figures, copied from ../results/figures/
└── templates/bioinformatics/
    ├── template.tex           OUP class, Bioinformatics Original Paper
    ├── guidelines.md          venue rules the agents follow
    ├── references.bib         placeholder, overwritten by the literature agent
    ├── oup-authoring-template.cls
    └── oup-abbrvnat.bst
```

## Run

From the root of a PaperOrchestra checkout, with its conda env active and a
`.env` holding `GEMINI_API_KEY` (and ideally `SEMANTIC_SCHOLAR_API_KEY`):

```bash
PALDA=~/Documents/GitHub/position-aware-lda/paper_orchestra

python paper_writing_cli.py \
  --raw_materials_dir   $PALDA/raw_materials \
  --latex_template_dir  $PALDA/templates/bioinformatics \
  --output_dir          $PALDA/out \
  --idea_filename       idea_dense.md \
  --use_plotting        false \
  --research_cutoff     2026-12
```

`--use_plotting false` is deliberate: the six figures already exist and are
listed in `figures/info.json`, so the plotting agent is not needed. The
pipeline copies `raw_materials/` into the output folder, so the originals here
are not modified.

Output lands in `out/`: `final_paper.pdf`, the editable source in
`latex_writeup/`, the plan in `outline.json`, and the found references in
`literature_agent_output/`.

## Before using the result

- Check every number in the draft against `raw_materials/experimental_log.md`.
- Open every citation the literature agent found; it searches the web and can
  misattribute a claim.
- `template.tex` has `[AUTHORS: ...]` placeholders for author names,
  affiliations, funding and the repository URL. Fill them in; the journal uses
  single-anonymised review, so real names are expected.
- *Bioinformatics* caps an Original Paper at 7 pages (~5,000 words). Expect to
  cut, and move material to Supplementary information.
- The journal requires AI use to be disclosed. A disclosure sentence is already
  in the Acknowledgements of `template.tex` — keep it.
- The draft paper in `../paper/` is the human-written version. This folder is a
  separate experiment, not a replacement for it.
