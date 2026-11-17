"""Build poster/poster_v1.pptx from the MRC BSU A0 template (poster/template.potx).

    cd poster && uv run python make_poster.py

Keeps the template's master, layouts, logos (on the layout), title box and the
seven section boxes; deletes guidance-only shapes; edits text by run so the
template's formatting is kept; places 600-dpi PNGs of the panel PDFs
(255 mm wide, aspect kept) and 24 pt italic captions cloned from the
template's caption shape. Text heights are estimated with Arial metrics; a
section whose content does not fit is reported, never shrunk.

Draft text not yet approved ends in " [draft]".
"""

import copy
import io
import subprocess
import zipfile
from pathlib import Path

from lxml import etree
from PIL import ImageFont
from pptx import Presentation
from pptx.util import Emu, Mm

HERE = Path(__file__).resolve().parent
TEMPLATE, OUT = HERE / "template.potx", HERE / "poster_v1.pptx"
PDF, PNG = HERE / "figures" / "out", HERE / "figures" / "out" / "png"
FONTS = Path("/System/Library/Fonts/Supplemental")
A = "{http://schemas.openxmlformats.org/drawingml/2006/main}"
D = " [draft]"

GUIDANCE = [17, 18, 54, 65] + list(range(68, 82))   # caption note, layout schemes, palette, funder note
CAPTION_SHAPE = 17                                   # cloned for every caption, then deleted
INSET, FIG_W, GAP = 9.5, 255, 6                      # mm: box text inset, figure width, text-figure gap
LINE = 1.2                                           # line height / font size (Arial, single spacing, conservative)
SPC_BEF = 12.8                                       # pt between body paragraphs (template)

TITLE = ["TITLE PLACEHOLDER", "Name 1, Name 2, …", ("Affiliation", ", address")]

# (header id, body id, header text, [(paragraph runs)], panel, caption)
# a paragraph is a list of (text, bold) runs
SECTIONS = [
    (14, 13, "Introduction",
     [[("Colocalisation links a few GWAS loci per immune-mediated disease (IMD) to genes expressed in CD4+ "
        "T cells. Can a genome-wide CRISPRi Perturb-seq screen in primary CD4+ T cells [Zhu et al. — reference "
        "to add] extend these anchor genes, through their regulators and targets, to more of the disease "
        "heritability?" + D, False)]],
     "panel_A",
     "A hub knockdown changes so many genes that it reaches colocalised genes by chance, not by design; right, "
     "share of knockdowns changing at least k genes, with the top 10, 5 and 1% marked (n = 6,838 / 7,112 / "
     "7,156 knockdowns at Rest / 8 h / 48 h)." + D),
    (16, 15, "Heritability: enriched, but not specific",
     [[("Enrichment: ", True), ("share of heritability in a gene set ÷ its share of SNPs." + D, False)],
      [("τ*: ", True), ("heritability the set explains beyond baseline annotations and the other sets fitted "
                        "with it." + D, False)]],
     "panel_B",
     "Regulator sets of immune-mediated diseases are usually enriched for heritability (26 of 36) but only 2 of "
     "36 have a τ* with FDR < 0.05 (12 immune-mediated and 4 of 6 control traits; bars, 95% CI; filled, "
     "FDR < 0.05)." + D),
    (4, 3, "Colocalised genes beat matched random genes; their expansions mostly don't", [],
     "panel_C",
     "Colocalised anchor genes are more enriched than all 200 sets of property-matched random anchors, but 8 of "
     "10 regulator and target sets lie inside the null's 95% range (n = 2 traits, 5 runs, 200 draws each)." + D),
    (6, 5, "Random matched anchors reach the same regulators", [],
     "panel_D",
     "Random property-matched anchors reach about 40% of the same upstream regulators (median 38%–46% over "
     "immune-mediated traits; n = 12 immune-mediated and 6 control traits, 200 draws each)." + D),
    (8, 7, "Hubs carry the overlap between traits", [],
     "panel_G",
     "Removing the top 10% of hubs cuts median regulator overlap between immune-mediated traits from 0.27 / 0.40 "
     "/ 0.35 to 0.05 / 0.11 / 0.08 while random removal leaves it at 0.28 / 0.40 / 0.35, and τ* falls too, "
     "though possibly because sets shrink (no random-removal refit; n = 61 IMD pairs, 50 random removals)." + D),
    (10, 9, "Discussion",
     [[("What we learned", True)],
      [("Colocalised genes carry disease heritability. Expanding them through total Perturb-seq effects mostly "
        "reaches regulators shared across diseases, which carry heritability but little disease-specific "
        "signal." + D, False)],
      [("Open problems → Chapter 3", True)],
      [("Total effects let hubs dominate → direct or conditional effects." + D, False)],
      [("Binary annotations → continuous effect sizes." + D, False)],
      [("Few colocalised genes per disease → more coloc sources; borrow strength across IMDs and correlated "
        "quantitative traits." + D, False)]],
     None, None),
    (12, 11, "Acknowledgements", [[("[Acknowledgements to add]", False)]], None, None),
]


# ------------------------------------------------------------ text metrics
def text_height_mm(paras, pt, width_mm, italic=False, spc_bef=SPC_BEF):
    """Height of wrapped paragraphs (greedy word wrap with Arial metrics)."""
    em = pt * 25.4 / 72
    h = 0.0
    for i, runs in enumerate(paras):
        words = [(w, b) for t, b in runs for w in t.split()]
        lines, cur = 1, 0.0
        for w, b in words:
            f = ImageFont.truetype(str(FONTS / ("Arial Italic.ttf" if italic else
                                                "Arial Bold.ttf" if b else "Arial.ttf")), 1000)
            wl = f.getlength(w) / 1000 * em
            sp = f.getlength(" ") / 1000 * em if cur else 0
            if cur and cur + sp + wl > width_mm:
                lines, cur = lines + 1, wl
            else:
                cur += sp + wl
        h += lines * pt * LINE * 25.4 / 72 + (spc_bef * 25.4 / 72 if i else 0)
    return h


# ------------------------------------------------------------ XML helpers
def runs_of(shape):
    return shape._element.findall(f".//{A}r")


def set_paragraphs(shape, paras):
    """Replace a body box's paragraphs, reusing the template's pPr/rPr (first and later paragraphs)."""
    body = shape._element.find(f".//{A}txBody") if shape._element.find(f".//{A}txBody") is not None \
        else shape._element.find(".//{http://schemas.openxmlformats.org/presentationml/2006/main}txBody")
    ps_ = body.findall(f"{A}p")
    ppr_first, ppr_next = ps_[0].find(f"{A}pPr"), ps_[1].find(f"{A}pPr")
    rpr = [r for r in ps_[0].findall(f"{A}r") if r.find(f"{A}rPr").get("b") == "0"][0].find(f"{A}rPr")
    for p in ps_:
        body.remove(p)
    for i, runs in enumerate(paras or [[]]):
        p = etree.SubElement(body, f"{A}p")
        p.append(copy.deepcopy(ppr_first if i == 0 else ppr_next))
        for text, bold in runs:
            r = etree.SubElement(p, f"{A}r")
            rp = copy.deepcopy(rpr)
            rp.set("b", "1" if bold else "0")
            r.append(rp)
            etree.SubElement(r, f"{A}t").text = text
        end = copy.deepcopy(rpr)
        end.tag = f"{A}endParaRPr"
        p.append(end)


def png(panel):
    PNG.mkdir(parents=True, exist_ok=True)
    out = PNG / f"{panel}.png"
    subprocess.run(["pdftoppm", "-r", "600", "-png", "-singlefile", str(PDF / f"{panel}.pdf"),
                    str(out.with_suffix(""))], check=True)
    return out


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

    report = []
    for hid, bid, head, paras, panel, caption in SECTIONS:
        hdr, box = shapes[hid], shapes[bid]
        runs_of(hdr)[0].find(f"{A}t").text = head
        inner_w = Emu(box.width).mm - 2 * INSET
        need = text_height_mm([[(head, True)]], 54, inner_w) + 2 * INSET
        grow = max(0.0, need - Emu(hdr.height).mm)
        if grow:                                    # header wraps: grow the strip, shift the body down
            hdr.height = Mm(Emu(hdr.height).mm + grow)
            box.top, box.height = Mm(Emu(box.top).mm + grow), Mm(Emu(box.height).mm - grow)
        set_paragraphs(box, paras)
        y = Emu(box.top).mm + INSET + (text_height_mm(paras, 32, inner_w) + GAP if paras else 0)
        bottom = Emu(box.top).mm + Emu(box.height).mm - INSET
        fig_h = cap_h = 0.0
        if panel:
            pic = slide.shapes.add_picture(str(png(panel)), Mm(Emu(box.left).mm + (Emu(box.width).mm - FIG_W) / 2),
                                           Mm(y), width=Mm(FIG_W))
            pic.name = f"{panel} (600 dpi)"
            fig_h = Emu(pic.height).mm
            cap = copy.deepcopy(cap_xml)
            cap.find(".//{http://schemas.openxmlformats.org/presentationml/2006/main}cNvPr").set("id", str(next_id))
            cap.find(".//{http://schemas.openxmlformats.org/presentationml/2006/main}cNvPr").set("name", f"Caption {panel}")
            next_id += 1
            cap_h = text_height_mm([[(caption, False)]], 24, inner_w, italic=True) + 2.5
            for lst in cap.findall(f".//{A}extLst"):       # drop the cloned creationId (must stay unique)
                lst.getparent().remove(lst)
            off, ext = cap.find(f".//{A}xfrm/{A}off"), cap.find(f".//{A}xfrm/{A}ext")
            off.set("x", str(Mm(Emu(box.left).mm + INSET - 2.54)))
            off.set("y", str(Mm(y + fig_h + 2)))
            ext.set("cx", str(Mm(inner_w + 5.08)))
            ext.set("cy", str(Mm(cap_h)))
            cap.find(f".//{A}r/{A}t").text = caption
            slide.shapes._spTree.append(cap)
            y += fig_h + 2 + cap_h
        free = bottom - y
        report.append(dict(section=head, header_grown_mm=round(grow, 1), figure_mm=round(fig_h, 1),
                           caption_mm=round(cap_h, 1), free_mm=round(free, 1)))
    prs.save(OUT)
    print(f"wrote {OUT.name}")
    print(f"{'section':<76}{'header+':>8}{'figure':>8}{'caption':>8}{'free':>8}")
    for r in report:
        flag = "  <-- OVERFLOW" if r["free_mm"] < 0 else ""
        print(f"{r['section'][:75]:<76}{r['header_grown_mm']:>8}{r['figure_mm']:>8}{r['caption_mm']:>8}"
              f"{r['free_mm']:>8}{flag}")


if __name__ == "__main__":
    main()
