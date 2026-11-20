"""Shared paths, style and helpers for the poster panels.

Every panel script imports this module. It fixes:
  - inputs: deg0 design only (no >=75-DEG filter), read from pipeline outputs
    or from the vis/ collector tables built on them;
  - style: Arial, text #676767, >= 24 pt at final size (checked on save),
    IMD blue / control orange / null grey / navy reference lines;
  - size: 255 mm wide (full column), panel heights below;
  - output: out/<panel>.pdf + out/<panel>.svg with text kept as text,
    plotted values in out/data/<panel>.csv;
  - a Numbers log: every number on or under a figure, with its source,
    printed by the panel and collected by make_all.py into NUMBERS.md.
"""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.text import Text

# ---------------------------------------------------------------- inputs
ROOT = Path(__file__).resolve().parents[2]
DEG0 = "deg0_cells50_ot1_p0.05_z2.0_lfc0.5_h40.8_k1-1_w10000_snp1000"
LDSC = ROOT / "results" / "ldsc" / DEG0
PERM = ROOT / "results" / "ldsc_permutation" / f"{DEG0}_bins4-5_knn20_seed42"
HL = ROOT / "figures" / "deg0" / "data" / "heritability" / "heritability_long.csv"
HX = ROOT / "figures" / "hub_exclusion" / "data"
DIS = ROOT / "vis" / "diseases.csv"
EXPR = ROOT / "data" / "screen_expression.tsv"
OUT = Path(__file__).resolve().parent / "out"


def rel(path):
    """Path relative to the repo root, for NUMBERS.md."""
    return str(Path(path).resolve().relative_to(ROOT))


# ---------------------------------------------------------------- style
MM = 1 / 25.4
WIDTH_MM = 255
HEIGHT_MM = {"A": 165, "B": 190, "C": 190, "D": 140, "D2": 110, "G": 150,
             "F": 140}  # F: chapter use only (out/chapter/), not in the poster build
MIN_PT = 24

TEXT = "#676767"
NAVY = "#2E2D62"
GREY = "#9B9B9B"
IMD = "#1E5DF8"
CONTROL = "#FF9D1B"
TEAL = "#00A788"  # knockdowns in the panel A schematic
GROUP_COLOR = {"IMD": IMD, "control": CONTROL}
GROUP_LABEL = {"IMD": "Immune-mediated", "control": "Non-IMD control"}

CONDS = ["Rest", "Stim8hr", "Stim48hr"]
COND_LABEL = {"Rest": "Rest", "Stim8hr": "8 h", "Stim48hr": "48 h"}
COND_MARKER = {"Rest": "o", "Stim8hr": "s", "Stim48hr": "^"}

mpl.rcParams.update({
    "font.family": "Arial",
    "font.size": MIN_PT,
    "axes.titlesize": MIN_PT, "axes.labelsize": MIN_PT,
    "xtick.labelsize": MIN_PT, "ytick.labelsize": MIN_PT,
    "legend.fontsize": MIN_PT, "legend.title_fontsize": MIN_PT,
    "text.color": TEXT, "axes.labelcolor": TEXT, "axes.edgecolor": TEXT,
    "xtick.color": TEXT, "ytick.color": TEXT,
    "axes.linewidth": 1.5, "xtick.major.width": 1.5, "ytick.major.width": 1.5,
    "xtick.major.size": 7, "ytick.major.size": 7, "lines.linewidth": 2.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "axes.unicode_minus": True,
    "svg.fonttype": "none",  # text stays <text> in SVG
    "pdf.fonttype": 42,      # TrueType text in PDF (editable)
    "savefig.transparent": False, "figure.facecolor": "white",
})


def figure(panel):
    return plt.figure(figsize=(WIDTH_MM * MM, HEIGHT_MM[panel] * MM))


def diseases():
    """Trait table indexed by study id: abbrev, display_name, group (IMD/control)."""
    d = pd.read_csv(DIS).set_index("study")
    d["group"] = d["group"].map({"IMD": "IMD", "non-IMD": "control"})
    return d[["abbrev", "display_name", "group"]]


def trait_order(d):
    """IMDs then controls, each in diseases.csv order."""
    return list(d[d.group == "IMD"].index) + list(d[d.group == "control"].index)


def check_text(fig):
    """Fail if any visible text is under MIN_PT (template caption minimum)."""
    small = [(t.get_text(), t.get_fontsize()) for t in fig.findobj(Text)
             if t.get_visible() and t.get_text().strip() and t.get_fontsize() < MIN_PT - 1e-6]
    assert not small, f"text below {MIN_PT} pt: {small[:5]}"


def save(fig, name, plotted=None):
    """Write out/<name>.pdf and .svg (and the plotted values as CSV)."""
    check_text(fig)
    (OUT / name).parent.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg"):
        fig.savefig(OUT / f"{name}.{ext}")
    if plotted is not None:
        (OUT / "data" / name).parent.mkdir(parents=True, exist_ok=True)
        plotted.to_csv(OUT / "data" / f"{name}.csv", index=False)
    plt.close(fig)
    print(f"  wrote out/{name}.pdf, out/{name}.svg"
          + (f", out/data/{name}.csv ({len(plotted)} rows)" if plotted is not None else ""))


class Numbers:
    """Log of every number on or under a panel, with its provenance."""

    def __init__(self, panel):
        self.panel, self.rows = panel, []

    def add(self, quantity, value, source, columns, method):
        self.rows.append(dict(panel=self.panel, quantity=quantity, value=value,
                              source=source, columns=columns, method=method))
        print(f"  [{self.panel}] {quantity}: {value}")
        return value


def fmt_pct(x, nd=0):
    return f"{100 * x:.{nd}f}%"
