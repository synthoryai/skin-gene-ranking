# Which skin RNA nominations held up in a second dataset?

Only the data-first method ranked genes on the same assay used for the first test. It yielded more two-stage hits, but unequal access limits the comparison to three conditions.

[Interactive article](https://synthoryai.github.io/skin-gene-ranking/) · [Methods and decisions](METHODS.md) · [Full verification runs](https://github.com/synthoryai/skin-gene-ranking/actions/workflows/verify.yml) · [CSV](docs/estimates.csv) · [JSON](docs/evidence.json)

## Study

For each condition, each workflow had ten slots. Data-first ranked 16,239 genes by absolute paired median on the discovery assay used by the first checker. Synthory and Luna each used 24 abstracts per condition with different retrieval methods and prompts. The second check used separate expression datasets.

Across acne, alopecia areata and vitiligo, data-first, Synthory and Luna accepted 30, 18 and six nominations per 30 offered slots. Respectively 29, three and two passed discovery. Then 20, three and two passed both stages. Excluding acne left 10, one and one per 20 slots. The 90 offered slots represent three condition comparisons. Genes can share donors and pathways.

Data-first ranked genes with the assay used for the first check. The literature workflows had different retrieval and prompting. There were three condition comparisons. Genes share donors and biology. Acne donor overlap remains unresolved. A general ranking advantage cannot be estimated here.

## Reproduce

**Processed-data benchmark reproduction** · 90 offered slots · three conditions · six datasets

The public run reconstructs the assay ranking and both expression checks. It starts from frozen gene mapping, eligibility and literature decisions. Abstract retrieval and model calls are outside the verifier.

Inputs include six GEO matrices, frozen assay mapping, pairs and literature nominations. [Manifest](inputs.json) · [Reference answers](expected.json) · [Study implementation](study.py)

Use 64-bit CPython 3.13.5. The example below uses Windows PowerShell.

```powershell
git clone https://github.com/synthoryai/skin-gene-ranking.git
cd skin-gene-ranking
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --only-binary=:all: -r requirements.txt
.\.venv\Scripts\python.exe reproduce.py
```

On Linux or macOS, use the same clone and directory, followed by

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install --only-binary=:all: -r requirements.txt
.venv/bin/python reproduce.py
```

In an activated 3.13 environment the full command is `python reproduce.py`. Input transfer is 73.3 MB from public sources, plus the Python environment. Allow up to 2 GB of working disk space and 4 GB of available RAM as planning estimates. Runtime depends on download speed. Allow several minutes. No token or model API is required.

The command checks the inputs and calculates new results before reading out agreement. It compares keys, order, counts, categories and decisions exactly and uses absolute tolerance 0 and relative tolerance 0 for floating-point estimates. It exits with a failure on drift. Field counts include metadata. They do not measure confidence in a biological conclusion.

Open `work/report/index.html` for your calculation and its CSV, JSON and verification receipt. Prior successful outputs are moved out of the current report on rerun. Downloaded files in `work/cache` are checked again before use. To run from empty storage use a new clone. The [published figure](https://synthoryai.github.io/skin-gene-ranking/) reads only the reviewed reference data at build time.

## Test and inspect

Run `python -m unittest -v` for offline regression tests and `python build_page.py` to rebuild the published page. Check `git diff --exit-code -- docs`. GitHub Actions performs the full calculation on a fresh runner and stores only aggregate outputs. Open a successful run to download its reproduction artifact and see the exact source revision.

## Interpretation

Counting agreement with the validation rule alone produced 21, five and two. In alopecia areata this includes LYG2 for data-first and ICAM1 and MX1 for Synthory. The original stage summary counts first failures. Among accepted nominations, validation measurements were unavailable under the frozen mapping and measurement rules for zero data-first, four Synthory and two Luna candidates. No slot first failed because of a missing validation measurement.

Equalize access to discovery data and compare ranking methods on more independent conditions. Retain a separate literature-only use case.

Synthory conducted a secondary analysis with internal AI review. The numerical check does not validate the upstream research process or establish a clinical decision rule. Original investigators and data providers retain credit for the studies linked below. Follow each provider’s terms for access and reuse.

- [GSE53795 · Acne · discovery](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53795)
- [GSE108110 · Acne · validation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108110)
- [Acne lesions and adjacent skin · discovery study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4143215/)
- [Early acne papules · validation study](https://doi.org/10.1111/bjd.16680)
- [GSE68801 · Alopecia areata · discovery](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE68801)
- [GSE148346 · Alopecia areata · validation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE148346)
- [Alopecia areata registry · clinical subtypes](https://doi.org/10.1016/j.ebiom.2016.03.036)
- [Alopecia areata trial · baseline biopsies](https://doi.org/10.1016/j.jaci.2021.10.036)
- [GSE65127 · Vitiligo · discovery](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65127)
- [GSE311770 · Vitiligo · validation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE311770)
- [Vitiligo skin · discovery study and melanocyte markers](https://doi.org/10.1038/jid.2015.335)
- [Vitiligo biopsies · validation study](https://doi.org/10.3389/fimmu.2026.1829996)
- [HGNC · gene nomenclature and identifiers](https://www.genenames.org/)
- [GPL570 · probe annotation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570)
