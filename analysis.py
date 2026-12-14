"""Audit paired dexamethasone responses in the GSE52778 teaching subset."""
import argparse
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd

REVISION = "68ff3e4868b0e5673a1c4399828a3e0adc72f8e4"
BASE = f"https://raw.githubusercontent.com/bioconnector/workshops/{REVISION}/data/"
DIGESTS = {
    "airway_scaledcounts.csv": "4d34df15affa22fa5d5539874e148378ea18db1c9d731d175ef1b9f73cbc2927",
    "airway_metadata.csv": "05bd7e78a0ca5b2a2f60ec715296381ca19f31a8c5a51e70c9f60583fa9fcf97",
}
MARKERS = {"ENSG00000096060": "FKBP5", "ENSG00000103196": "CRISPLD2"}


def load_data(folder):
    folder.mkdir(parents=True, exist_ok=True)
    for name, expected in DIGESTS.items():
        path = folder / name
        if path.exists():
            data = path.read_bytes()
        else:
            with urlopen(BASE + name, timeout=45) as response:
                data = response.read()
        if sha256(data).hexdigest() != expected:
            raise ValueError(f"Checksum failed for {path}. Check the cached file.")
        if not path.exists():
            path.write_bytes(data)
    counts = pd.read_csv(folder / "airway_scaledcounts.csv", index_col="ensgene")
    meta = pd.read_csv(folder / "airway_metadata.csv", index_col="id")
    return counts, meta


def pair_samples(counts, meta):
    if not counts.index.is_unique or counts.index.hasnans:
        raise ValueError("Missing or duplicated gene ID")
    if not meta.index.is_unique or not counts.columns.is_unique or set(counts) != set(meta.index):
        raise ValueError("Sample IDs must match one to one")
    if not np.isfinite(counts.values).all() or (counts < 0).any().any() or (counts.sum() == 0).any():
        raise ValueError("Invalid counts or empty sample")
    if meta[["celltype", "dex"]].isna().any().any() or meta.duplicated(["celltype", "dex"]).any():
        raise ValueError("Missing labels or duplicated condition within a line")
    pairs = meta.reset_index().pivot(index="celltype", columns="dex", values="id")
    if set(pairs) != {"control", "treated"} or pairs.isna().any().any() or len(pairs) < 2:
        raise ValueError("Each line needs one treated and one control sample")
    return pairs


def effects(counts, pairs, method="median"):
    # Use all positive genes for the geometric-mean reference before filtering.
    if method == "median":
        positive = counts.loc[(counts > 0).all(axis=1)]
        if positive.empty:
            raise ValueError("No genes positive in every sample")
        reference = np.exp(np.log(positive).mean(axis=1))
        factors = positive.div(reference, axis=0).median()
    elif method == "total":
        factors = counts.sum()
    else:
        raise ValueError("Unknown normalisation method")
    factors = factors / np.exp(np.log(factors).mean())
    log_expr = np.log2(counts.div(factors) + 1)
    changes = {line: log_expr[row.treated] - log_expr[row.control]
               for line, row in pairs.iterrows()}
    return pd.DataFrame(changes), factors


def screen(counts, pairs, threshold=1.0, method="median"):
    delta, factors = effects(counts, pairs, method)
    # Require expression in at least half of the samples in this particular run.
    keep = (counts >= 10).sum(axis=1) >= len(pairs)
    delta = delta.loc[keep]
    mean = delta.mean(axis=1)
    same = (delta > 0).all(axis=1) | (delta < 0).all(axis=1)
    table = delta.assign(mean_log2_change=mean, concordant=same,
                         selected=same & (mean.abs() >= threshold))
    return table, factors


def audit(counts, meta, threshold=1.0):
    pairs = pair_samples(counts, meta)
    table, factors = screen(counts, pairs, threshold)
    alt, _ = screen(counts, pairs, threshold, "total")
    table["total_mean"] = alt.mean_log2_change
    table["total_selected"] = alt.selected
    # Refit size factors and repeat filtering after each omission.
    passes = []
    for line in pairs.index:
        subset = pairs.drop(line)
        reduced, _ = screen(counts[subset.values.ravel()], subset, threshold)
        table[f"omit_{line}"] = reduced.mean_log2_change
        agree = reduced.mean_log2_change * table.mean_log2_change > 0
        passes.append(reduced.selected.reindex(table.index, fill_value=False) & agree)
    table["omission_passes"] = pd.concat(passes, axis=1).sum(axis=1)
    table["stable"] = table.selected & (table.omission_passes == len(pairs))
    table.insert(0, "symbol", table.index.map(MARKERS).fillna(""))
    qc = meta.assign(count_sum=counts.sum(), detected=(counts > 0).sum(), size_factor=factors)
    return table.sort_values("mean_log2_change", key=abs, ascending=False), qc, pairs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threshold", type=float, default=1.0, help="Minimum absolute mean log2 change")
    parser.add_argument("--out", type=Path, default=Path("results"))
    args = parser.parse_args()
    if not np.isfinite(args.threshold) or args.threshold <= 0:
        parser.error("Threshold must be finite and positive")
    counts, meta = load_data(Path("data"))
    table, qc, pairs = audit(counts, meta, args.threshold)
    args.out.mkdir(exist_ok=True, parents=True)
    for name, frame in [("sample_qc", qc), ("all_genes", table), ("shortlist", table[table.stable])]:
        frame.to_csv(args.out / f"{name}.csv", float_format="%.8g")
    summary = pd.Series(dict(threshold=args.threshold, input_genes=len(counts), tested_rows=len(table),
                             selected=table.selected.sum(), stable=table.stable.sum(),
                             stable_up=(table.stable & (table.mean_log2_change > 0)).sum(),
                             stable_down=(table.stable & (table.mean_log2_change < 0)).sum(),
                             total_selected=table.total_selected.sum(),
                             shared=(table.selected & table.total_selected).sum()))
    summary.to_csv(args.out / "summary.csv", header=["value"], index_label="metric")
    print(summary.to_string())
    print(table.loc[list(MARKERS), [*pairs.index, "mean_log2_change", "stable"]].to_string())
    from plot import plot
    plot(table, pairs, args.threshold, args.out)


if __name__ == "__main__":
    main()
