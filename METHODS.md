# Comparing skin RNA nomination workflows

## Inputs and study design

A data-first workflow and two literature workflows each received ten slots in each of three conditions. The literature workflows used 24 abstracts per condition, differing in retrieval and prompts. Their frozen acceptance decisions, rejections and empty slots are inputs. No model calls are made. The data-first workflow used the discovery assay, which also supplied the first success criterion. This advantage limits comparisons. Original rules were fixed internally before the second assay check.

| Condition | Discovery pairs | Validation pairs |
|---|---|---|
| Acne | [12](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53795) | [18](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108110) |
| Alopecia areata | [25](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE68801) | [15](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE148346) |
| Vitiligo | [10](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65127) | [22](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE311770) |

The [pair roster](inputs/pairs.json) fixes the two accession columns per donor in lesion and nonlesion order. This rerun validates uniqueness and presence against each of the six matrices. It relies on the frozen specimen classifications. The acne series share a submitter, so donor overlap remains possible. The alopecia cohorts differ in severity. The vitiligo comparison uses 44 of 105 biopsies in the [validation study](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2026.1829996/full).

## Measurement and comparison

Use submitted log₂ array measurements. [mapping.tsv](inputs/mapping.tsv) is the frozen protein-coding crosswalk derived from [HGNC](https://www.genenames.org/) and [GPL570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570). It prioritizes a uniquely assigned ordinary _at probe, then _s_at and the lowest numeric identifier, excluding _x_at and ambiguous symbols. For GSE311770 use the corresponding Ensembl gene identifier without a version suffix. Normalize RSEM expected counts by the sum of all rows per sample before taking log₂(CPM + 1). Match library names with the deposited accession crosswalk.

For every donor take lesion minus nonlesion. Rank the 16,239 genes within each discovery assay by absolute paired median, with ties broken by gene symbol. Take ten. For all workflows, require an absolute median of at least 0.35 and at least 70% agreement in sign. Ties remain in the denominator. Require both stages to confirm the proposed direction. Count a checker reversal confirmed in validation separately. No replacements are allowed.

Report the complete slot funnel. Missing validation measurements are counted across accepted nominations regardless of an earlier failure. Validation alone and exclusion of acne are descriptive checks. The three conditions are the units of comparison. Genes share donors and pathways. No independent-trial or clinical-effect interpretation of the 90 slots is supported.

See [input digests](inputs.json), [implementation](study.py) and [results by condition](docs/evidence.json).

## Slot ledger

The results include the first disposition and an independent missing-validation flag for every offered slot. For measurements, medians and agreement fractions are recorded to ten decimal places after applying the rules at full precision. The original sign-test diagnostics are outside this release. In alopecia areata, LYG2, ICAM1 and MX1 matched the proposed direction at validation alone. Acne ICAM1 is a separate nomination.

The frozen selections exclude late acne papules, use baseline samples for the alopecia validation and exclude incomplete pairs and ambiguous repeated codes in GSE311770. The roster is an input, so a complete reconstruction of these selection decisions requires reviewing the GEO metadata separately.
