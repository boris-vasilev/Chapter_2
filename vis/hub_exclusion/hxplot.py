"""Plot helpers shared by the hub-exclusion figures (overlap and heritability)."""

import importlib.util
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from ov_common import PCT, VCOLOR, VKEYS, VLABEL  # also sets sys.path
from common import GROUP_COLORS, GROUPS, color_ticklabels, shade_groups

_p = Path(__file__).resolve().parents[1] / "04_jaccard_heatmaps.py"
_s = importlib.util.spec_from_file_location("jacc", _p)
jacc = importlib.util.module_from_spec(_s)
_s.loader.exec_module(jacc)

XPOS = {v: i for i, v in enumerate(VKEYS)}      # thresholds at even spacing
GREY = "#dcdbd6"


def threshold_axis(ax, label=True):
    ax.set_xticks(range(len(VKEYS)))
    ax.set_xticklabels([str(PCT[v]) for v in VKEYS])
    ax.set_xlim(-0.35, len(VKEYS) - 0.65)
    if label:
        ax.set_xlabel("% of regulators excluded")


def variant_handles(marker="o"):
    return [Line2D([], [], ls="", marker=marker, color=VCOLOR[v], ms=4,
                   label=VLABEL[v]) for v in VKEYS]


# ---- overlap heatmap (overlap.pdf A) ---------------------------------------

def _heatmap(ax, m, order, diseases, vmin, vmax, cmap, ylabels, outline):
    n = len(order)
    cm = plt.get_cmap(cmap).copy()
    cm.set_bad(GREY)
    shown = m.copy()
    np.fill_diagonal(shown, np.nan)
    im = ax.imshow(np.ma.masked_invalid(shown), cmap=cm, vmin=vmin, vmax=vmax,
                   interpolation="nearest", aspect="auto")
    # diagonal: neutral, not "missing"
    ax.imshow(np.where(np.eye(n, dtype=bool), 1.0, np.nan),
              cmap=ListedColormap(["#f1f1ef"]), vmin=0, vmax=1, aspect="auto")
    ax.set_xticks([])
    ax.set_yticks(range(n))
    if ylabels:
        ax.set_yticklabels([diseases.loc[s, "abbrev"] for s in order], fontsize=5.5)
        color_ticklabels(ax.get_yticklabels(), order, diseases)
    else:
        ax.set_yticklabels([])
    ax.tick_params(length=0, pad=1)
    for sp in ax.spines.values():
        sp.set_visible(False)
    codes = np.array([[GROUPS.index(diseases.loc[s, "group"]) for s in order]])
    strip = ListedColormap([GROUP_COLORS[g] for g in GROUPS])
    ax.imshow(codes, cmap=strip, vmin=0, vmax=1, aspect="auto",
              extent=(-0.5, n - 0.5, -0.85, -0.6))
    ax.imshow(codes.T, cmap=strip, vmin=0, vmax=1, aspect="auto",
              extent=(-0.85, -0.6, n - 0.5, -0.5))
    ax.set_xlim(-0.9, n - 0.5)
    ax.set_ylim(n - 0.5, -0.9)
    for i, j in outline:
        ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec="#0b0b0b",
                               lw=0.5, zorder=5))
    return im


# ---- forest column (heritability.pdf A) ------------------------------------

DODGE = {v: (i - 1.5) * 0.18 for i, v in enumerate(VKEYS)}


def forest(ax, h, order, value, se, sig, xlabel, diseases, ylabels=True,
           sig_label=True, zero=0.0):
    """Trait rows (top to bottom = order), one dodged point per variant with a
    95 % CI. Filled = ``sig``; diamond = target set that lost >= 1 seeding
    anchor. Non-fitted cells: grey square at the left edge of the slot."""
    n = len(order)
    ypos = {s: n - 1 - i for i, s in enumerate(order)}
    shade_groups(ax, order[::-1], diseases, label=False)
    ax.axvline(zero, color="#9a9994", lw=0.5, zorder=1)
    for v in VKEYS:
        d = h[h.variant == v]
        for _, r in d.iterrows():
            if r.study not in ypos:
                continue
            y = ypos[r.study] - DODGE[v]
            if not np.isfinite(r[value]):
                ax.scatter(0.015, y, s=6, marker="s", color=GREY, lw=0, zorder=2,
                           transform=ax.get_yaxis_transform(), clip_on=False)
                continue
            c = VCOLOR[v]
            if np.isfinite(r[se]):
                ax.plot([r[value] - 1.96 * r[se], r[value] + 1.96 * r[se]], [y, y],
                        color=c, lw=0.6, zorder=2, solid_capstyle="butt")
            filled = bool(r[sig]) if sig else False
            ax.scatter(r[value], y, s=9, marker="D" if r.get("lost_anchor", False) else "o",
                       facecolor=c if filled else "white", edgecolor=c, lw=0.6, zorder=3)
    ax.set_ylim(-0.5, n - 0.5)
    ax.set_yticks(range(n))
    if ylabels:
        ax.set_yticklabels([diseases.loc[s, "display_name"] for s in order[::-1]])
        color_ticklabels(ax.get_yticklabels(), order[::-1], diseases)
    else:
        ax.set_yticklabels([])
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel(xlabel)
