"""Build poster/poster_v2.pptx from the MRC BSU A0 template (poster/template.potx).

    cd poster/figures && uv run python make_all.py && uv run python equations.py
    cd .. && uv run python make_poster.py

Keeps the template's master, layouts, logos (on the layout), title box and the
seven section boxes (header strips at their template height); deletes
guidance-only shapes; edits text by run so the template's formatting is kept.
Each section = header strip + body box. The body box holds the lead text
(first paragraphs, in the box's own text frame) followed by "groups" placed as
separate shapes: a figure (600-dpi PNG of the panel PDF, 255 mm wide, aspect
kept) with its 24 pt italic caption, an equation image (SVG with PNG fallback),
or extra text boxes cloned from the template's caption shape.

Layout: within each column the free space is split into equal gaps - one gap
between the lead text and each group, between groups, and below the last one -
and section boxes are resized to match, so the column keeps its template
extent and gutters. Text heights are estimated with Arial metrics; if a column
does not fit, it is reported and nothing is shrunk.

Draft text not yet approved ends in " [draft]". v1 (poster_v1.pptx) was built
by the previous version of this script (git history).
"""

import copy
import io
import subprocess
import zipfile
from pathlib import Path

import pandas as pd
from lxml import etree
from PIL import Image, ImageFont
from pptx import Presentation
from pptx.opc.constants import RELATIONSHIP_TYPE as RT
from pptx.opc.package import Part
from pptx.opc.packuri import PackURI
from pptx.util import Emu, Mm

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
TEMPLATE, OUT = HERE / "template.potx", HERE / "poster_v2.pptx"
FIGOUT = HERE / "figures" / "out"
PNG = FIGOUT / "png"
FONTS = Path("/System/Library/Fonts/Supplemental")
A = "{http://schemas.openxmlformats.org/drawingml/2006/main}"
P = "{http://schemas.openxmlformats.org/presentationml/2006/main}"
R_NS = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
SVG_NS = "http://schemas.microsoft.com/office/drawing/2016/SVG/main"
D = " [draft]"

GUIDANCE = [17, 18, 54, 65] + list(range(68, 82))   # caption note, layout schemes, palette, funder note
CAPTION_SHAPE = 17                                   # cloned for every extra text box, then deleted
COLUMNS = [[14, 16], [4, 6], [8, 10, 12]]            # header shape ids, top to bottom
INSET, FIG_W, ATTACH = 9.5, 255, 2.0                 # mm: box inset, figure width, gap inside a group
LINE = 1.2                                           # line height / font size (Arial, conservative)
SPC_BEF = 12.8                                       # pt between body paragraphs (template)
MIN_GAP = 5.0                                        # mm; smaller column gaps are reported as overflow


# ------------------------------------------------------------ content
def fig(panel):
    return ("fig", panel)


def text(paras, pt=32, italic=False):
    """paras: list of paragraphs; a paragraph is a list of (text, style), style in '', 'b', 'sub', 'sup'."""
    return ("text", paras, pt, italic)


def cap(s):
    return text([[(s, "")]], 24, True)


def trait_key():
    """Abbreviation key for the traits shown in panel B (vis/diseases.csv order)."""
    shown = set(pd.read_csv(FIGOUT / "data" / "panel_B.csv").abbrev)
    d = pd.read_csv(ROOT / "vis" / "diseases.csv")
    return "; ".join(f"{r.abbrev}, {r.display_name}" for r in d.itertuples() if r.abbrev in shown) + "."


TITLE = ["TITLE PLACEHOLDER", "Name 1, Name 2, …", ("Affiliation", ", address")]
SYMBOLS = [("χ", ""), ("2", "sup"), ("j", "sub"), (": GWAS statistic of SNP j; ℓ(j,c): LD score of SNP j with "
           "annotation c; M: number of SNPs; sd", ""), ("C", "sub"), (": SD of annotation C across SNPs; h", ""),
           ("2", "sup"), ("g", "sub"), (": SNP heritability.", "")]

# header id -> (body id, header, lead paragraphs, groups)
SECTIONS = {
    14: (13, "Introduction",
         [[("Colocalisation links a few GWAS loci per immune-mediated disease (IMD) to genes expressed in CD4+ "
            "T cells. Can a genome-wide CRISPRi Perturb-seq screen in primary CD4+ T cells [Zhu et al. — reference "
            "to add] extend these anchor genes, through their regulators and targets, to more of the disease "
            "heritability?" + D, "")],
          [("Most knockdowns change a handful of genes; a few change thousands (hubs; panel A, right). If hubs "
            "reach colocalised genes by chance, network expansion may pick up shared rather than disease-specific "
            "signal." + D, "")]],
         [[fig("panel_A"),
           cap("A hub knockdown changes so many genes that it reaches colocalised genes by chance, not by design; "
               "right, share of knockdowns changing at least k genes, with the top 10, 5 and 1% marked (n = 6,838 "
               "/ 7,112 / 7,156 knockdowns at Rest / 8 h / 48 h)." + D)]]),
    16: (15, "Enriched, not specific",
         [[("Heritability: enriched, but not specific", "b")]],
         [[("img", "equations")],
          [text([[("Enrichment is marginal: it counts heritability shared with any overlapping annotation. τ* is "
                   "conditional on the baseline-LD annotations and the other gene sets fitted jointly." + D, "")]]),
           text([SYMBOLS], 24, True),
           text([[("S-LDSC: Finucane et al. 2015 Nat Genet; τ*: Gazal et al. 2017 Nat Genet.", "")]], 24, True)],
          [fig("panel_B"),
           cap("Regulator sets of immune-mediated diseases are usually enriched for heritability (26 of 36) but only "
               "2 of 36 have a τ* with FDR < 0.05 (12 immune-mediated and 4 of 6 control traits; bars, 95% CI; "
               "filled, FDR < 0.05)." + D),
           text([[(trait_key(), "")]], 24, True)]]),
    4: (3, "Beating random genes",
        [[("Colocalised genes beat matched random genes; their expansions mostly don't", "b")],
         [("Null: ", "b"), ("each colocalised gene is replaced by a random gene matched on baseline expression and "
                           "on its numbers of regulators and targets, then expanded with the same rules (200 draws)."
                           + D, "")]],
        [[fig("panel_C"),
          cap("Colocalised anchor genes are more enriched than all 200 sets of property-matched random anchors, but "
              "8 of 10 regulator and target sets lie inside the null's 95% range (n = 2 traits, 5 runs, 200 draws "
              "each)." + D)],
         [text([[("Colocalisation picks out heritability-rich genes; the network around them mostly adds no more "
                  "than matched random genes reach." + D, "")]])]]),
    6: (5, "Shared regulators",
        [[("Random matched anchors reach the same regulators", "b")],
         [("Recovery: ", "b"), ("share of a disease's regulators that are also regulators of its matched random "
                               "genes." + D, "")]],
        [[fig("panel_D"),
          cap("Random property-matched anchors reach about 40% of the same upstream regulators (median 38%–46% over "
              "immune-mediated traits; n = 12 immune-mediated and 6 control traits, 200 draws each)." + D)],
         [text([[("Which regulators an expansion reaches depends largely on the network, not on which genes it "
                  "starts from." + D, "")]])]]),
    8: (7, "Hubs drive the overlap",
        [[("Hubs carry the overlap between traits", "b")],
         [("Hubs: ", "b"), ("top 1, 5 or 10% of knockdowns by number of genes changed. ", ""),
          ("Control: ", "b"), ("removing the same number of random knockdowns." + D, "")]],
        [[fig("panel_G"),
          cap("Removing the top 10% of hubs cuts median regulator overlap between immune-mediated traits from 0.27 / "
              "0.40 / 0.35 to 0.05 / 0.11 / 0.08 while random removal leaves it at 0.28 / 0.40 / 0.35, and τ* falls "
              "too, though possibly because sets shrink (no random-removal refit; n = 61 IMD pairs, 50 random "
              "removals)." + D)]]),
    10: (9, "Discussion",
         [[("What we learned", "b")],
          [("Colocalised genes carry disease heritability. Expanding them through total Perturb-seq effects mostly "
            "reaches regulators shared across diseases, which carry heritability but little disease-specific "
            "signal." + D, "")],
          [("Open problems → Chapter 3", "b")],
          [("Total effects let hubs dominate → direct or conditional effects." + D, "")],
          [("Binary annotations → continuous effect sizes." + D, "")],
          [("Few colocalised genes per disease → more coloc sources; borrow strength across IMDs and correlated "
            "quantitative traits." + D, "")]],
         []),
    12: (11, "Acknowledgements", [[("[Acknowledgements to add]", "")]], []),
}


# ------------------------------------------------------------ measuring
_FONT = {}


def font(bold, italic):
    k = (bold, italic)
    if k not in _FONT:
        name = "Arial Bold Italic" if bold and italic else "Arial Bold" if bold else \
            "Arial Italic" if italic else "Arial"
        _FONT[k] = ImageFont.truetype(str(FONTS / f"{name}.ttf"), 1000)
    return _FONT[k]


def text_height(paras, pt, width_mm, italic=False, spc_bef=0.0):
    """Wrapped height (greedy word wrap, Arial metrics; sub/superscripts measured full size)."""
    em = pt * 25.4 / 72
    h = 0.0
    for i, runs in enumerate(paras):
        lines, cur = 1, 0.0
        for t, style in runs:
            f = font(style == "b", italic)
            for k, w in enumerate(t.split(" ")):
                wl = f.getlength(w) / 1000 * em
                sp = f.getlength(" ") / 1000 * em if (k or t.startswith(" ")) and cur else 0
                if cur and cur + sp + wl > width_mm:
                    lines, cur = lines + 1, wl
                else:
                    cur += sp + wl
        h += lines * pt * LINE * 25.4 / 72 + (spc_bef * 25.4 / 72 if i else 0)
    return h


def png(panel):
    PNG.mkdir(parents=True, exist_ok=True)
    out = PNG / f"{panel}.png"
    subprocess.run(["pdftoppm", "-r", "600", "-png", "-singlefile", str(FIGOUT / f"{panel}.pdf"),
                    str(out.with_suffix(""))], check=True)
    return out


def item_size(item, inner_w):
    """(width, height) in mm of one group item."""
    if item[0] == "fig":
        w, h = Image.open(png(item[1])).size
        return FIG_W, FIG_W * h / w
    if item[0] == "img":
        w, h = Image.open(FIGOUT / f"{item[1]}.png").size
        return w / 600 * 25.4, h / 600 * 25.4                  # natural size: keeps the drawn point sizes
    _, paras, pt, italic = item
    return inner_w + 5.08, text_height(paras, pt, inner_w, italic) + 2.54


def group_height(group, inner_w):
    return sum(item_size(it, inner_w)[1] for it in group) + ATTACH * (len(group) - 1)


# ------------------------------------------------------------ XML helpers
def runs_of(shape):
    return shape._element.findall(f".//{A}r")


def add_runs(p, runs, rpr):
    for t, style in runs:
        r = etree.SubElement(p, f"{A}r")
        rp = copy.deepcopy(rpr)
        rp.set("b", "1" if style == "b" else "0")
        if style in ("sub", "sup"):
            rp.set("baseline", "-25000" if style == "sub" else "30000")
        r.append(rp)
        etree.SubElement(r, f"{A}t").text = t


def set_body(shape, paras):
    """Replace a body box's paragraphs, reusing the template's pPr (first / later) and plain rPr."""
    body = shape._element.find(f"{P}txBody")
    ps_ = body.findall(f"{A}p")
    ppr_first, ppr_next = ps_[0].find(f"{A}pPr"), ps_[1].find(f"{A}pPr")
    rpr = [r for r in ps_[0].findall(f"{A}r") if r.find(f"{A}rPr").get("b") == "0"][0].find(f"{A}rPr")
    for p in ps_:
        body.remove(p)
    for i, runs in enumerate(paras):
        p = etree.SubElement(body, f"{A}p")
        p.append(copy.deepcopy(ppr_first if i == 0 else ppr_next))
        add_runs(p, runs, rpr)
        end = copy.deepcopy(rpr)
        end.tag = f"{A}endParaRPr"
        p.append(end)


def text_box(slide, cap_xml, shape_id, item, x, y, w, h):
    """Clone the template caption shape; set size/italic on its rPr; one paragraph per entry."""
    _, paras, pt, italic = item
    el = copy.deepcopy(cap_xml)
    for lst in el.findall(f".//{A}extLst"):                     # cloned creationId must stay unique
        lst.getparent().remove(lst)
    nv = el.find(f".//{P}cNvPr")
    nv.set("id", str(shape_id))
    nv.set("name", f"Text {shape_id}")
    el.find(f".//{A}xfrm/{A}off").set("x", str(Mm(x)))
    el.find(f".//{A}xfrm/{A}off").set("y", str(Mm(y)))
    el.find(f".//{A}xfrm/{A}ext").set("cx", str(Mm(w)))
    el.find(f".//{A}xfrm/{A}ext").set("cy", str(Mm(h)))
    body = el.find(f"{P}txBody")
    p0 = body.find(f"{A}p")
    ppr = p0.find(f"{A}pPr")
    rpr = copy.deepcopy(p0.find(f"{A}r/{A}rPr"))
    rpr.set("sz", str(pt * 100))
    rpr.set("i", "1" if italic else "0")
    body.remove(p0)
    for runs in paras:
        p = etree.SubElement(body, f"{A}p")
        p.append(copy.deepcopy(ppr))
        add_runs(p, runs, rpr)
    slide.shapes._spTree.append(el)


def add_svg(slide, pic, svg_path):
    """Attach an SVG to a picture whose PNG is the fallback (PowerPoint's asvg:svgBlip extension)."""
    part = Part(PackURI(f"/ppt/media/{svg_path.stem}.svg"), "image/svg+xml", slide.part.package,
                svg_path.read_bytes())
    rid = slide.part.relate_to(part, RT.IMAGE)
    blip = pic._element.find(f".//{A}blip")
    ext = etree.SubElement(etree.SubElement(blip, f"{A}extLst"), f"{A}ext",
                           uri="{96DAC541-7B7A-43D3-8B79-37D633B846F1}")
    etree.SubElement(ext, f"{{{SVG_NS}}}svgBlip", nsmap={"asvg": SVG_NS}).set(f"{R_NS}embed", rid)


def load_template():
    """The .potx as an in-memory .pptx (main content type switched; nothing else changed)."""
    buf = io.BytesIO()
    with zipfile.ZipFile(TEMPLATE) as zin, zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zout:
        for i in zin.infolist():
            d = zin.read(i.filename)
            if i.filename == "[Content_Types].xml":
                d = d.replace(b"presentationml.template.main+xml", b"presentationml.presentation.main+xml")
            zout.writestr(i, d)
    buf.seek(0)
    return Presentation(buf)


# ------------------------------------------------------------ build
def main():
    prs = load_template()
    slide = prs.slides[0]
    shapes = {s.shape_id: s for s in slide.shapes}
    cap_xml = copy.deepcopy(shapes[CAPTION_SHAPE]._element)
    for sid in GUIDANCE:
        el = shapes[sid]._element
        el.getparent().remove(el)
    next_id = max(shapes) + 1

    t = runs_of(shapes[67])
    t[0].find(f"{A}t").text, t[1].find(f"{A}t").text = TITLE[0], TITLE[1]
    t[2].find(f"{A}t").text, t[3].find(f"{A}t").text = TITLE[2]

    mm = lambda e: Emu(e).mm  # noqa: E731
    report, problems = [], []
    for col in COLUMNS:
        hdrs = [shapes[h] for h in col]
        boxes = [shapes[SECTIONS[h][0]] for h in col]
        top, bottom = mm(hdrs[0].top), mm(boxes[-1].top) + mm(boxes[-1].height)
        gutters = [mm(hdrs[i + 1].top) - (mm(boxes[i].top) + mm(boxes[i].height)) for i in range(len(col) - 1)]
        hb = [mm(b.top) - mm(h.top) for h, b in zip(hdrs, boxes)]      # header top -> body top (template)
        inner_w = mm(boxes[0].width) - 2 * INSET
        need, slots = [], []
        for h, off in zip(col, hb):
            _, head, lead, groups = SECTIONS[h]
            if text_height([[(head, "b")]], 54, inner_w) > 54 * LINE * 25.4 / 72 + 0.1:
                problems.append(f"header '{head}' wraps to more than one line at 54 pt")
            lead_h = text_height(lead, 32, inner_w, spc_bef=SPC_BEF)
            need.append(off + 2 * INSET + lead_h + sum(group_height(g, inner_w) for g in groups))
            slots.append(len(groups) + 1)            # a gap before each group and one below the last
        gap = (bottom - top - sum(gutters) - sum(need)) / sum(slots)
        overflow = gap < MIN_GAP
        if overflow:   # laid out at the minimum gap so the overflow is visible below the column; nothing shrunk
            problems.append(f"column {COLUMNS.index(col) + 1}: content needs {(MIN_GAP - gap) * sum(slots):.0f} mm "
                            f"more than the column has (at {MIN_GAP:.0f} mm gaps); it runs past the column bottom")
            gap = MIN_GAP
        y_hdr = top
        for i, (h, off) in enumerate(zip(col, hb)):
            body_id, head, lead, groups = SECTIONS[h]
            hdr, box = shapes[h], shapes[body_id]
            runs_of(hdr)[0].find(f"{A}t").text = head
            hdr.top = Mm(y_hdr)
            box.top = Mm(y_hdr + off)
            set_body(box, lead)
            y = y_hdr + off + INSET + text_height(lead, 32, inner_w, spc_bef=SPC_BEF)
            for g in groups:
                y += gap
                for k, it in enumerate(g):
                    w, h_ = item_size(it, inner_w)
                    if it[0] == "fig":
                        pic = slide.shapes.add_picture(str(png(it[1])), Mm(mm(box.left) + (mm(box.width) - w) / 2),
                                                       Mm(y), width=Mm(w))
                        pic.name = f"{it[1]} (600 dpi)"
                    elif it[0] == "img":
                        pic = slide.shapes.add_picture(str(FIGOUT / f"{it[1]}.png"), Mm(mm(box.left) + INSET),
                                                       Mm(y), width=Mm(w))
                        pic.name = f"{it[1]} (SVG, PNG fallback)"
                        add_svg(slide, pic, FIGOUT / f"{it[1]}.svg")
                    else:
                        text_box(slide, cap_xml, next_id, it, mm(box.left) + INSET - 2.54, y, w, h_)
                        next_id += 1
                    y += h_ + (ATTACH if k < len(g) - 1 else 0)
            body_bottom = y + gap + INSET
            box.height = Mm(body_bottom - mm(box.top))
            report.append(dict(column=COLUMNS.index(col) + 1, section=head, gap=gap, n_gaps=len(groups) + 1,
                               free=gap * (len(groups) + 1), height=body_bottom - y_hdr))
            y_hdr = body_bottom + (gutters[i] if i < len(gutters) else 0)
        assert overflow or abs(y_hdr - bottom) < 0.5, (col, y_hdr, bottom)

    prs.save(OUT)
    print(f"wrote {OUT.name}")
    print(f"{'col':<4}{'section':<26}{'gap mm':>8}{'gaps':>6}{'free mm':>9}{'section mm':>12}")
    for r in report:
        print(f"{r['column']:<4}{r['section']:<26}{r['gap']:>8.1f}{r['n_gaps']:>6}{r['free']:>9.1f}"
              f"{r['height']:>12.1f}")
    for p in problems:
        print("PROBLEM:", p)


if __name__ == "__main__":
    main()
