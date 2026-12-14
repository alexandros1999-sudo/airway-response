# How consistent is the airway response to dexamethasone?

**Paired RNA-seq analysis in Python** · 4 human airway smooth muscle cell lines · 8 samples

A large average change can depend on a single cell line. This analysis screens for genes that move in the same direction in every line, then repeats the entire screen four times, leaving out a different line each time.

![923 genes passed the initial screen and 623 remained after all four omissions. FKBP5 and CRISPLD2 increased in every line.](results/response.svg)

**623 of 923 candidates (67.5%) survived all four omissions.** Expression increased for 322 and decreased for 301. These are descriptive candidates for follow-up. Four pairs cannot establish generalisability, and this screen does not estimate statistical significance or control false discovery rates.

## A case worth inspecting

ENSG00000254806 decreased in all four lines. The individual log₂ changes were −5.70, −1.14, −1.80 and −0.04. The mean of −2.17 looks compelling. Leave out N052611 and refit the normalisation, and the mean becomes −0.994. The gene misses the cutoff by just 0.006. Its exclusion illustrates both sensitivity to one line and the arbitrary nature of a hard boundary.

The two labelled examples in the figure, FKBP5 (+4.03) and CRISPLD2 (+2.57), passed every rerun. CRISPLD2 was highlighted in the original study. Observing it again in the same data is a useful check, with no independent replication implied.

## Reproduce the results

Use Python 3.12 in the project directory. The first run fetches two public CSVs if missing, verifies SHA-256 hashes and caches them in `data/`. The download bundle includes the verified cache for offline analysis once dependencies are installed.

```bash
python -m venv .venv
# Windows PowerShell
.venv\Scripts\Activate.ps1
# macOS or Linux users should use this instead of the Windows command
# source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest -v
python analysis.py
python analysis.py --threshold 1.5 --out strict
```

See [the walkthrough](WALKTHROUGH.md) for a worked calculation and an exercise.

## Method

1. Match columns to metadata using SRR identifiers. Check for missing pairs, duplicate conditions, non-finite values and empty samples. Compare detected genes and count sums in [sample QC](results/sample_qc.csv). This is count-level QC. Read quality and alignment cannot be evaluated from these files.
2. For each gene positive in all samples, calculate its geometric mean. Divide each sample's values by those references and use the median ratio as its size factor. Centre the factors to geometric mean one. This assumes most genes are broadly stable or that changes balance out.
3. Keep genes with a scaled count of at least 10 in at least half the samples. This retains 15,266 of 38,694 genes. Divide by size factors and calculate log₂(normalised count + 1). Adding one keeps zeros finite and attenuates changes at low abundance.
4. Subtract each line's control value from its treated value. Require all four differences to have the same nonzero sign and the absolute mean to be at least 1. A one-unit shift approximates a twofold change at high counts.
5. Omit one pair at a time. Recompute size factors, the expression filter and the screen for the remaining six samples. Require the original direction and all four passes. Of the 300 lost candidates, 33 failed the abundance filter in at least one rerun. The reruns overlap and are not independent experiments.

## Sensitivity to analysis choices

| Absolute mean cutoff | Median ratio screen | Total count screen | Shared genes | Median ratio screen after all omissions |
|---|---:|---:|---:|---:|
| 1.0 | 923 | 940 | 842 | 623 |
| 1.5 | 370 | 368 | 340 | 249 |

Changing the scaling method at the default cutoff changes the total by only 17, but 81 genes leave the list and 98 enter. Comparing gene IDs reveals a difference that the totals hide. The alternative divides by centred sample totals, which can be sensitive to a few highly expressed genes.

## Files and interpretation

- [Shortlist](results/shortlist.csv) contains the stable candidates ranked by absolute mean change. The four N columns give within-line changes. Only the two illustrated genes have manually checked symbols.
- `results/all_genes.csv` is generated locally for all retained genes. Blank omission values mean the expression filter failed. `total_selected` uses the alternative scaling. `omission_passes` counts successful reruns in the original direction.
- [Summary](results/summary.csv) records the threshold and counts. [analysis.py](analysis.py) contains the analysis, [plot.py](plot.py) draws the figure and [test_analysis.py](test_analysis.py) tests the assumptions with small constructed datasets.

For formal differential expression, obtain suitable counts and fit a paired count model with cell line and treatment terms, then adjust for multiple testing. Independent donor samples would be needed to assess reproducibility beyond these lines.

## Data and attribution

- Himes et al. (2014), [RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene](https://doi.org/10.1371/journal.pone.0099625). [GEO GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) includes 16 samples. This analysis uses only untreated and dexamethasone-only samples.
- [BioConnector workshop data at the pinned revision](https://github.com/bioconnector/workshops/tree/68ff3e4868b0e5673a1c4399828a3e0adc72f8e4/data) supplies the length-scaled gene counts and metadata. No raw sequencing reads were processed here.
- Gene identifiers for [FKBP5](https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000096060) and [CRISPLD2](https://www.ncbi.nlm.nih.gov/gene/83716).
