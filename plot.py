"""Draw a compact summary from the computed results."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def plot(table, pairs, threshold, out):
    ink, teal, orange, grey = "#142f47", "#00796b", "#b64a1d", "#506578"
    plt.rcParams.update({"text.color": ink, "axes.labelcolor": grey, "xtick.color": grey,
                         "ytick.color": ink, "svg.fonttype": "none", "svg.hashsalt": "airway"})
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.6), gridspec_kw={"width_ratios": [1, 1.2]})
    fig.subplots_adjust(left=.09, right=.97, bottom=.24, top=.68, wspace=.45)
    fig.text(.04, .9, "Dexamethasone response in airway smooth muscle", size=19, weight="bold")
    fig.text(.04, .83, f"GSE52778   /   Four paired cell lines   /   Absolute mean log₂ change ≥ {threshold:g}", color=grey, size=11)
    a.set_title("How many genes pass?", loc="left", pad=15, weight="bold")
    values = [table.selected.sum(), table.stable.sum()]
    a.barh([1, 0], values, color=[ink, teal], height=.45)
    a.set_yticks([1, 0], ["Full set", "All reruns¹"])
    a.set_xlim(0, max(max(values), 1)*1.32)
    a.set_ylim(-.5, 1.5)
    a.set_xticks([])
    for y, value in zip([1, 0], values):
        a.annotate(f"{value:,}", (value, y), xytext=(6, -5), textcoords="offset points", weight="bold", size=13)
    b.set_title("Two genes across the four lines", loc="left", pad=15, weight="bold")
    markers = table[table.symbol != ""].sort_values("symbol")
    for y, (_, row) in enumerate(markers.iterrows()):
        x = row[pairs.index].astype(float)
        b.hlines(y, x.min(), x.max(), color="#bcced6", lw=2)
        b.scatter(x, y + np.linspace(-.09, .09, len(x)), color=orange, s=48, zorder=3)
        b.scatter(row.mean_log2_change, y, marker="D", color=ink, s=65, zorder=4)
    b.set_yticks(range(len(markers)), markers.symbol)
    b.set_ylim(-.5, 1.5)
    b.set_xlim(0, 5)
    b.set_axisbelow(True)
    b.grid(axis="x", color="#e0e8ee")
    b.set_xlabel("Treated minus control (log₂ scale)", labelpad=8)
    for ax in (a, b):
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6)
    fig.text(.04, .055, "¹ Passes the full screen and all four leave-one-line-out screens.", size=9, color=grey)
    fig.text(.59, .055, "●   Individual line", color=orange, size=10)
    fig.text(.78, .055, "◆   Four-line mean", size=10)
    fig.savefig(out / "response.svg", metadata={"Date": None})
    fig.savefig(out / "response.png", dpi=130)
    plt.close(fig)
