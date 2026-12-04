# Terms for Data, Models, and Results

The code in this repository is licensed under MIT (see LICENSE). The following applies **in addition** to that and governs how
the results may be used.

## Project stance: private use

This project is conducted as **private, non-commercial research**. Nothing is published, shared, or
distributed. The repo is private and shall remain so until decided otherwise.

This makes compliance simpler, not harder:

| condition | applies to us now? |
|---|---|
| Non-commercial | **Yes.** Private research is exactly what the terms permit |
| May not train ML models on Output | **Yes.** CREsted is trained solely on measured ATAC |
| Not for clinical purposes | **Yes.** Always |
| Key is personal, may not be shared | **Yes.** .env + gitignore + CI guard |
| Conspicuous notice upon publication | **No, not yet.** Applies only if we publish |
| May not mislead about origin | Yes, though irrelevant while nothing is distributed |

The notice requirement below remains in `results/README.md` because it is easy to forget the day something
*is* shared — then the text is already there.

One consequence worth being aware of: the terms' only path to commercial benefit goes via
*"a scientific publication, open source release or to support journalism"*. As long as everything is
private, no such path is open. That is a deliberate choice now, and can be revisited later.

> **Mandatory notice upon publication.** AlphaGenome Output Terms of Use, section 3, requires
> "conspicuous notice" when Output or Derivatives are published or distributed. Exact
> wording from the terms:
>
> *"By using this information, you agree to AlphaGenome Output Terms of Use found at
> http://deepmind.google.com/science/alphagenome/output-terms"*
>
> This applies to everything in `results/` derived from AG2 calls, and every figure or number
> based on them.

## AlphaGenome Output Terms of Use

Read in the primary source (PDF, version dated 9 October 2026) 2026-11-22:
<https://deepmind.google.com/science/alphagenome/output-terms>

**"Output Derivatives"** is broadly defined: *"any visual representations, computational
predictions, descriptions, modifications, copies, or adaptations that are substantially derived
from Output."* Our result files, metrics, and figures are therefore Derivatives, not just raw
API responses.

### 1. Non-commercial — with an explicit exception for publication

*"We make Output available free of charge, for non-commercial use only."*

Prohibited is use *"On behalf of a commercial organization or in connection with any
commercial activities, including research on behalf of commercial organizations"*.

However, the condition continues: **"in each case aside from indirectly via a scientific publication,
open source release or to support journalism."** Publishing results openly is therefore
explicitly permitted, even if commercial actors subsequently benefit from them indirectly.

For OtoSwitch: academic publication and open source are permitted. A company built on
AG2 output is not.

### 2. Prohibition on training models — broader than we initially wrote

An earlier version of this file claimed the prohibition applied to models predicting
variant effects "in a similar manner to AlphaGenome." **That was wrong, and wrong in the permissive
direction.** The actual wording prohibits using Output or Derivatives:

*"To train machine learning models or related technology, except that you may use Output and
Output Derivatives to train models that function in a similar manner to AlphaGenome provided
the model weights and parameters for those models are used in accordance with and governed by
the AlphaGenome Model Parameters Terms of Use."*

Therefore: **all** training of machine learning models on AG2 output is prohibited. The exception
applies only to models that function like AlphaGenome, and only if their weights in turn are governed
by the Model Parameters Terms.

Consequence for Plan B: **CREsted is trained solely on measured ATAC-seq.** The rule was already in
`METHODOLOGY.md` for scientific reasons — training on the model's own output would be circular — but it
is also a licensing requirement, and a stricter one than we thought.

### 3. Not for clinical purposes

*"AlphaGenome, Output and Derivatives are for theoretical modelling only. These are not
intended, validated, or approved for clinical use."*

Everything here is hypotheses for the wet lab. Not medical advice.

### 4. Miscellaneous

Prohibited to mislead about origin or relationship to Google, and to spread *"misleading
claims of expertise or capability made particularly in sensitive areas (e.g., health)"*.
API keys are personal and may never be published or shared (hence `.env` + gitignore).

### Unresolved

The Atlas page refers to *"Permissive Use Downloadable Artifacts for Commercial and
Non-Commercial Use"* in the AlphaGenome Services Additional Terms of Service. **That wording
does not appear in the Output Terms**, and we have not read the Services terms in the primary source. Until then,
the stricter interpretation above applies.

## Data

Raw data is downloaded from NCBI GEO and is not versioned here — only checksums and provenance in
`data/raw/*/MANIFEST.json`.

| dataset | source |
|---|---|
| GSE150010 | NCBI GEO — enhancer decommissioning, mouse cochlea |
| GSE157398 | NCBI GEO — mouse cochlea multiomics |

## Medical disclaimer

Nothing in this repository is medical advice or a basis for treatment decisions.
