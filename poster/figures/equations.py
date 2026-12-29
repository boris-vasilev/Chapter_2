"""S-LDSC equation block for poster Section 1 (vector, Arial mathtext, #676767).

Writes out/equations.svg (glyphs as paths, embedded in the pptx as SVG),
out/equations.png (600 dpi fallback for viewers without SVG) and
out/equations.pdf. Drawn at final size: 36 pt base, so sub/superscripts
(70%) are about 25 pt. Width and height (mm) are printed for make_poster.py.

    cd poster/figures && uv run python equations.py
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import poster_style as ps  # noqa: E402

PT = 36
LINES = [r"$E[\chi^2_j] = N\,\sum_c\,\tau_c\,\ell(j,c) + N a + 1$",
         r"$E_C = \dfrac{h^2_g(C)\;/\;h^2_g}{M_C\;/\;M}$",
         r"$\tau^*_C = \tau_C \cdot M \cdot \mathrm{sd}_C\;/\;h^2_g$"]


def main():
    plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
                         "mathtext.bf": "Arial:bold", "mathtext.sf": "Arial", "mathtext.cal": "Arial", "mathtext.fallback": "stixsans",
                         "svg.fonttype": "path", "text.color": ps.TEXT})
    fig = plt.figure(figsize=(ps.WIDTH_MM * ps.MM, 100 * ps.MM))
    for y, s in zip([0.96, 0.66, 0.19], LINES):
        fig.text(0.0, y, s, fontsize=PT, va="top", ha="left")
    for ext in ("svg", "pdf", "png"):
        fig.savefig(ps.OUT / f"equations.{ext}", dpi=600, bbox_inches="tight", pad_inches=0.02, transparent=True)
    plt.close(fig)
    from PIL import Image
    w, h = Image.open(ps.OUT / "equations.png").size
    print(f"  wrote out/equations.{{svg,pdf,png}}: {w / 600 * 25.4:.1f} x {h / 600 * 25.4:.1f} mm")


if __name__ == "__main__":
    main()
