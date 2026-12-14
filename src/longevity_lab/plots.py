"""Static figures for the DrugAge experiment (matplotlib, no display needed)."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_auc_score, roc_curve

SURFACE = "#ffffff"
INK = "#191919"
SECONDARY = "#666666"
GRID = "#e7e7e7"
BASELINE = "#c2c2c2"
SERIES = ("#257de0", "#f47230")  # validated categorical slots 1-2


def _style(ax) -> None:
    ax.set_facecolor(SURFACE)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(BASELINE)
    ax.tick_params(colors=SECONDARY, labelsize=8)
    ax.grid(color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def plot_roc(curves: dict, path: Path) -> None:
    """curves: {label: (y_true, prob)}. One curve per series, direct-labeled."""
    fig, ax = plt.subplots(figsize=(4.6, 4.2), dpi=160)
    _style(ax)
    ax.plot([0, 1], [0, 1], color=SECONDARY, linewidth=1, linestyle=(0, (3, 3)))
    for (label, (y, prob)), color in zip(curves.items(), SERIES):
        fpr, tpr, _ = roc_curve(y, prob)
        auc = roc_auc_score(y, prob)
        ax.plot(fpr, tpr, color=color, linewidth=2, label=f"{label}  AUC {auc:.3f}")
        # legend, not in-plot labels: the two curves nearly coincide
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal")
    ax.set_xlabel("False positive rate", fontsize=9, color=SECONDARY)
    ax.set_ylabel("True positive rate", fontsize=9, color=SECONDARY)
    ax.set_title("DrugAge out-of-fold ROC", fontsize=10, color=INK, loc="left")
    ax.legend(frameon=False, fontsize=8, loc="lower right", labelcolor=INK)
    fig.tight_layout()
    fig.savefig(path, facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)


def plot_importance(series, path: Path, top: int = 15) -> None:
    """Top descriptors/bits as a single-series horizontal bar chart."""
    top_series = series.head(top).iloc[::-1]
    fig, ax = plt.subplots(figsize=(5.2, 4.2), dpi=160)
    _style(ax)
    ax.barh(top_series.index, top_series.values, color=SERIES[0], height=0.65)
    for i, value in enumerate(top_series.values):
        ax.text(value, i, f" {value:.3f}", va="center", fontsize=7, color=SECONDARY)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("Random-forest importance", fontsize=9, color=SECONDARY)
    ax.set_title("What the model leans on", fontsize=10, color=INK, loc="left")
    ax.tick_params(axis="y", labelsize=8)
    fig.tight_layout()
    fig.savefig(path, facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)
