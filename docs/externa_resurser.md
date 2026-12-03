# External Resources from deepmind.google — Review 2026-11-22

Review of deepmind.google and subpages (Science, Gemini for Science,
Google Labs Science, Antigravity, AlphaGenome Atlas, FAQ/Learning). Assessed against what
OtoSwitch actually needs, not against what sounds impressive.

---

## Use now

### 1. The Nature paper on AlphaGenome — highest priority
Avsec et al., 2026, <https://www.nature.com/articles/s41586-025-10014-0>

Our NO-GO rests on the cochlea tracks being `imputed_exploratory`. We read that label from the
API metadata — we do not yet know what DeepMind **officially** means by it, or how it
differs from `imputed_supported` and `observed`.

That is the single most important gap in our own report. If the definition is in the paper, the
AP1 result moves from "the model performed poorly in a category we do not understand" to
"the model performed as its own documented confidence tier predicts." That is the difference
between an observation and a result.

### 2. science-skills (Apache 2.0) — directly usable for Plan B and AP3
<https://github.com/google-deepmind/science-skills>

40 skills, several of which cover exactly what we will do next:

| skill | relevance for us |
|---|---|
| `jaspar_database` | TF motifs. The core of AP3: SOX2 activation, GFI1 repressor sites |
| `unibind_database` | experimentally validated TF binding sites |
| `encode_ccres_database` | candidate cis-regulatory elements |
| `ucsc_conservation_and_tfbs` | conservation — cross-species comparison fish/mouse/human |
| `ensembl_database`, `ncbi_sequence_fetch` | replaces parts of our own `fetch_regions.py` |
| `literature_search_*`, `pubmed_database` | AP1's remaining blocker: class 2 enhancer coordinates from PNAS 2024 |

Apache 2.0 and CC-BY, and the scripts are standalone `uv run` CLIs — they **do not require**
Antigravity. Each data source has its own terms in `SKILL_LICENSES.md`.

Unconfirmed: whether Claude Code reads the skills directories directly. The format looks standard,
but I have not verified it.

### 3. AlphaGenome Motif resource
<https://deepmind.google.com/science/alphagenome/learning>

AlphaGenome-derived motifs: seqlets (25–30 bp), patterns via TF-MoDISco, non-redundant
motif clusters annotated against JASPAR/ENCODE, and motif instances with coordinates and direction
(activating/repressive).

Relevant for AP3 in two ways: as ready-made motif syntax to design against, and as a way to see
which motifs the model actually learned. **Human only.**

### 4. Community forum
<https://www.alphagenomecommunity.com/>

The right place to ask whether `imputed_exploratory` predictions in tissues outside the
training data are intended to carry cell-type resolution. We have a quantitative answer to that
question for cochlea — that is both worth sharing and worth having reviewed by those who built the model.

---

## Apply — free, short window

### Google Antigravity, highest tier free
<https://forms.gle/WvmBbPvRbpKG1BPn9> — 10,000 researchers are offered the highest usage tier
and Gemini 4 Argon free of charge, with a Science plugin providing access to 30+
life-science databases and 1 PB AlphaGenome Atlas.

Costs nothing to apply. However: our work runs in a functioning repo with tests and CI,
and it should not be moved because a platform is free. The value lies in the quota and
database access, not in switching tools.

### Co-Scientist Workbench — Early Access
<https://labs.google/science> — three tools: Literature Insights, Hypothesis Generation
(multi-agent tournament that ranks hypotheses and flags critical flaws), and Computational
Discovery.

Sober assessment: Hypothesis Generation produces and ranks hypotheses. That is not our
bottleneck. We already have more hypotheses than we can validate, and what AP1 showed is that
validation is the hard part. **Literature Insights**, by contrast, is directly useful — the original
project idea of a "failure-mode database" is in practice what that tool does.

---

## Does not help us

| resource | why not |
|---|---|
| AlphaGenome Atlas | all 9 billion human SNVs, but **human only** and variant-centered. We need cell-type-specific tracks in mouse |
| AlphaFold / AlphaProteo | protein structure and design. Our bottleneck is regulatory DNA, not protein |
| AlphaMissense | missense variants in coding DNA. Our enhancers are non-coding |
| AlphaEvolve, WeatherNext, Genie, Gemini Robotics | wrong domain |

---

## To follow up in NOTICE.md

The Atlas page's terms text mentions *"Permissive Use Downloadable Artifacts for Commercial and
Non-Commercial Use"* — i.e., an exception from the non-commercial prohibition for certain
downloadable artifacts. Our `NOTICE.md` describes the terms as generally
non-commercial.

That could matter if the project is ever to be commercialized. **Must be read in the
primary source** (<https://deepmind.google.com/science/alphagenome/output-terms>) before
`NOTICE.md` is changed. Until then, the stricter interpretation applies.
