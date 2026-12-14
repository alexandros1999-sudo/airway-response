# Walk through one gene

Start with the question a colleague might ask. Would the conclusion change if one cell line had been unavailable?

## 1. Trace a pair

Open `results/sample_qc.csv`. The two rows labelled N61311 belong together. SRR1039508 is the control and SRR1039509 is the treated sample. Pairing lets each line act as its own baseline. Eight samples give four paired differences.

Find ENSG00000103196 (CRISPLD2) in the count matrix. The first two values are 789 and 5,636. Their size factors are approximately 1.015 and 0.897. A smaller factor increases the adjusted count.

Run this in a Python console in the project directory.

```python
from math import log2
import pandas as pd

qc = pd.read_csv("results/sample_qc.csv", index_col="id")
control = 789 / qc.loc["SRR1039508", "size_factor"]
treated = 5636 / qc.loc["SRR1039509", "size_factor"]
print(round(log2(treated + 1) - log2(control + 1), 3))
```

Expect **3.014**. The treated value plus one is about eight times the control value plus one. This describes relative RNA abundance. It cannot establish protein abundance or patient benefit.

## 2. Check the other three lines

Read the CRISPLD2 row in the shortlist. The four changes are approximately 2.47, 2.88, 1.89 and 3.01. Their mean is 2.57. All four are positive. The smallest leave-one-out mean is about 2.42, so it comfortably clears the default threshold.

Read the functions in this order in analysis.py.

- `pair_samples` builds the treatment pairs by ID. Reordering file columns should leave the answers unchanged.
- `effects` adjusts for sample scale and subtracts matched log values.
- `screen` applies the abundance, direction and magnitude rules.
- `audit` repeats those steps and compares results. It recalculates normalisation because the omitted samples contributed to the original reference.

## 3. Try a change before reading the answer

Predict which of the two highlighted genes will still pass the full screen at a cutoff of 3. Then run this from your terminal.

```bash
python analysis.py --threshold 3 --out experiment
```

FKBP5 passes and CRISPLD2 drops out. One CRISPLD2 line exceeds 3, but the rule uses the mean across lines. Check whether FKBP5 still passes all four omissions and explain how a single line can be below 3 while the gene passes.

## 4. Explain the limitations

Why avoid describing 623 genes as significant? No null hypothesis was tested. Concordance and effect size are screening rules. Reusing three of four pairs in each rerun tests sensitivity to omission. It cannot tell us how often these findings will recur in a new cohort.

For a practical extension, inspect the genes that change membership when using total count scaling. Compare their distance from the cutoff with that of the shared genes. Write down the result before deciding which findings to highlight.
