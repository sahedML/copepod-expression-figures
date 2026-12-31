from pathlib import Path
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.patches import Patch

P = Path(__file__).resolve().parent
csv_path = P / "1. phosphorus_candidate_regulation_summary_recreated.csv"
if not csv_path.exists():
    raise FileNotFoundError(f"Missing input: {csv_path}")
d = pd.read_csv(csv_path)
required = {"contrast", "phosphorus_category", "Upregulated",
            "Downregulated"}
if not required.issubset(d.columns):
    raise ValueError(f"Missing columns: {sorted(required - set(d.columns))}")
up_col = "Upregulated"
down_col = "Downregulated"
for col in [up_col, down_col]:
    d[col] = pd.to_numeric(d[col], errors="raise")
    if d[col].isna().any() or (d[col] < 0).any():
        raise ValueError(f"Invalid counts in {col}")
if d.duplicated(["contrast", "phosphorus_category"]).any():
    raise ValueError("Duplicate comparison/category rows")

preferred = ["Moderate_P_vs_Control", "High_P_vs_Control", "High_P_vs_Moderate_P"]
comparisons = [c for c in preferred if c in set(d["contrast"])]
comparisons += [c for c in d["contrast"].unique() if c not in comparisons]
labels = {
    "Moderate_P_vs_Control": "Moderate P vs Control",
    "High_P_vs_Control": "High P vs Control",
    "High_P_vs_Moderate_P": "High P vs Moderate P",
}
categories = list(dict.fromkeys(d["phosphorus_category"]))
plt.rcParams["font.family"] = "Arial"
blue, orange = "#0072B2", "#D55E00"
fig, axes = plt.subplots(1, len(comparisons), figsize=(19.5, 8.4), sharey=True)
axes = np.atleast_1d(axes)
fig.subplots_adjust(left=.29, right=.985, bottom=.16, top=.74, wspace=.24)
max_count = max(1, float(d[[up_col, down_col]].to_numpy().max()))
lim = max_count * 1.30

for ax, comparison in zip(axes, comparisons):
    t = (d[d["contrast"].eq(comparison)]
         .set_index("phosphorus_category")
         .reindex(categories).fillna(0))
    y = np.arange(len(categories))
    downs = t[down_col].to_numpy()
    ups = t[up_col].to_numpy()
    ax.barh(y, -downs, height=.67, color=blue)
    ax.barh(y, ups, height=.67, color=orange)
    ax.axvline(0, color="#444444", linewidth=.9)
    ax.set_title(labels.get(comparison, comparison.replace("_", " ")),
                 fontsize=14, fontweight="bold", pad=14)
    ax.set_xlim(-lim, lim)
    ax.set_yticks(y, categories, fontsize=10, fontweight="bold")
    ax.invert_yaxis()
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{abs(x):.0f}"))
    ax.tick_params(axis="x", labelsize=10)
    ax.grid(axis="x", alpha=.15)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_visible(False)
    for i, (down, up) in enumerate(zip(downs, ups)):
        if down:
            ax.text(-down - max_count*.035, i, str(int(down)), ha="right",
                    va="center", fontsize=9, fontweight="bold")
        if up:
            ax.text(up + max_count*.035, i, str(int(up)), ha="left",
                    va="center", fontsize=9, fontweight="bold")

fig.suptitle("Eurytemora affinis | Phosphorus-associated regulation",
             fontsize=20, fontweight="bold", x=.50, y=.975, ha="center")
fig.legend(handles=[Patch(facecolor=blue, label="Downregulated"),
                    Patch(facecolor=orange, label="Upregulated")],
           loc="center", bbox_to_anchor=(.50, .86), ncol=2,
           frameon=False, fontsize=13)
axes[len(axes)//2].set_xlabel("Number of Transcripts",
                              fontsize=15, fontweight="bold", labelpad=25)
output = P / "Eurytemora_phosphorus_regulation_diverging_bars_final.png"
fig.savefig(output, dpi=int(os.environ.get("PLOT_DPI", "1200")),
            bbox_inches="tight", pad_inches=.12)
plt.close(fig)
print("Saved:", output)
