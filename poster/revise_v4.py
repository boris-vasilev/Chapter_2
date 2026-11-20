"""Supervisor-meeting revisions: hand-edited poster_v3.pptx -> poster_v4.pptx.

poster_v3.pptx was edited by hand in PowerPoint (layout, headers, text, an
EMF panel A), so it is the base: nothing is rebuilt from the template.

  - Terminology: coloc gene(s) (first use "colocalised (coloc) genes"), broad
    knockdown(s), knockdown, regulators.
  - Title, Introduction, section leads, takeaways, captions and Discussion
    replaced (text the user has not approved ends in " [draft]").
  - Panel A replaced by the new A1 / A2 / A3 figure (same width as before);
    panels C, D, D2 replaced by the relabelled figures (same position and size).
  - Introduction and "Specific to colocs?" (whose content changed size) are
    re-stacked with equal gaps inside their unchanged section boxes, as in
    make_poster.py; every other section keeps the hand-made positions and is
    only checked. Overflow is reported in mm; nothing is shrunk.

Paragraphs are rebuilt from the box's own paragraph properties and from run
properties sampled in the same box, so the hand-edited formatting is kept.

    cd poster && uv run python revise_v4.py
"""

import copy

from lxml import etree
from PIL import Image
from pptx import Presentation
from pptx.util import Emu, Mm

from make_poster import A, ATTACH, D, INSET, MIN_GAP, SPC_BEF, png, text_height

SRC, OUT = "poster_v3.pptx", "poster_v4.pptx"
mm = lambda e: Emu(e).mm  # noqa: E731

# shape ids in poster_v3.pptx
TITLE, INTRO, B_BOX, C_HDR, C_BOX, D_BOX, DISC = 67, 13, 15, 4, 3, 5, 9
A_PIC, A_CAP, C_CAP, C_LINE, D_CAP, G_CAP = 23, 82, 18, 89, 19, 20
PICS = {"panel_C": 88, "panel_D": 90, "panel_D2": 93}

TEXT = {
    A_CAP: ("A knockdown that changes thousands of genes regulates coloc genes of many diseases at once: real "
            "regulation, but not specific to any one disease. Right: share of knockdowns changing at least k genes; "
            "top 10, 5 and 1% marked (n = 6,838 / 7,112 / 7,156 knockdowns, Rest / 8 h / 48 h)." + D),
    C_CAP: ("Coloc genes are more enriched than all 200 sets of property-matched random genes, but 8 of 10 regulator "
            "and target sets lie inside the middle 95% of null draws (n = 2 traits, 5 runs, 200 draws each)."),
    C_LINE: ("Coloc genes beat every random set, but their regulators and targets mostly do not (8 of 10): their "
             "enrichment matches that of generic T-cell-expressed genes with similar expression and network "
             "position." + D),
    D_CAP: ("Random property-matched genes reach about 40% of the same regulators (median 38%-46% over "
            "immune-mediated traits; n = 12 immune-mediated and 6 control traits, 200 draws each)."),
    G_CAP: ("Removing the top 10% of broad knockdowns cuts IMD–IMD overlap from 0.27–0.40 to 0.05–0.11; removing as "
            "many random knockdowns does not. τ* also falls, possibly partly because sets shrink (no random-removal "
            "refit; n = 61 IMD pairs, 50 random removals)." + D),
}


# ------------------------------------------------------------ text helpers
def rpr(shape, para, run):
    """Run properties of an existing run (para / run index) in this shape."""
    return copy.deepcopy(shape.text_frame.paragraphs[para].runs[run]._r.find(f"{A}rPr"))


def rebuild(shape, paras):
    """paras: list of (pPr source paragraph index, [(text, rPr element)]). Replaces all paragraphs."""
    body = shape._element.find(".//{http://schemas.openxmlformats.org/presentationml/2006/main}txBody")
    old = body.findall(f"{A}p")
    pprs = [copy.deepcopy(p.find(f"{A}pPr")) for p in old]
    end = copy.deepcopy(old[0].find(f"{A}endParaRPr"))
    for p in old:
        body.remove(p)
    for src, runs in paras:
        p = etree.SubElement(body, f"{A}p")
        if pprs[src] is not None:
            p.append(copy.deepcopy(pprs[src]))
        for t, rp in runs:
            r = etree.SubElement(p, f"{A}r")
            r.append(copy.deepcopy(rp))
            etree.SubElement(r, f"{A}t").text = t
        if end is not None:
            p.append(copy.deepcopy(end))


def one_run(shape, text, keep=0):
    """Single paragraph, single run, formatted like run `keep` of paragraph 0."""
    rebuild(shape, [(0, [(text, rpr(shape, 0, keep))])])


def bold(r, on=True):
    r = copy.deepcopy(r)
    r.set("b", "1" if on else "0")
    return r


# ------------------------------------------------------------ pictures
def replace_picture(slide, old, panel, width=None):
    """New PNG at the old picture's left/top and width (aspect from the PNG), same z-order."""
    f = png(panel)
    w, h = Image.open(f).size
    width = width or old.width
    new = slide.shapes.add_picture(str(f), old.left, old.top, width, int(width * h / w))
    new.name = f"{panel} (600 dpi)"
    old._element.addprevious(new._element)
    old._element.getparent().remove(old._element)
    return new


# ------------------------------------------------------------ layout
def lead_height(box):
    tf = box.text_frame
    paras = [[(r.text, "b" if r.font.bold else "") for r in p.runs] for p in tf.paragraphs]
    paras = [p for p in paras if "".join(t for t, _ in p).strip()]
    return text_height(paras, 32, mm(box.width) - 2 * INSET, spc_bef=SPC_BEF)


def est(shape, pt, italic=False):
    """Estimated height of a (changed) free text box: Arial metrics + 0.1 in insets."""
    paras = [[(r.text, "b" if r.font.bold else "") for r in p.runs] for p in shape.text_frame.paragraphs]
    return text_height(paras, pt, mm(shape.width) - 5.08, italic) + 2.54


def restack(name, box, groups, heights):
    """Equal gaps (lead | group | ... | bottom) inside the unchanged box; report free space or overflow."""
    top, bottom = mm(box.top), mm(box.top) + mm(box.height)
    start = top + INSET + lead_height(box)
    need = sum(heights[s.shape_id] for g in groups for s in g) + ATTACH * sum(len(g) - 1 for g in groups)
    slots = len(groups) + 1
    gap = (bottom - INSET - start - need) / slots
    if gap < MIN_GAP:
        print(f"  OVERFLOW {name}: needs {(MIN_GAP - gap) * slots:.0f} mm more at {MIN_GAP:.0f} mm gaps "
              f"({-gap * slots:.0f} mm with no gaps); laid out at {MIN_GAP:.0f} mm, runs past the box bottom")
        gap = MIN_GAP
    else:
        print(f"  {name}: fits; gap {gap:.1f} mm x {slots} = {gap * slots:.1f} mm free")
    y = start
    for g in groups:
        y += gap
        for k, s in enumerate(g):
            s.top = Mm(y)
            y += heights[s.shape_id] + (ATTACH if k < len(g) - 1 else 0)


def check(name, box, items, heights):
    """Hand-placed section: report overlaps and space left below the last item."""
    top, bottom = mm(box.top), mm(box.top) + mm(box.height)
    y = top + INSET + lead_height(box)
    msgs = []
    for s in sorted(items, key=lambda s: s.top):
        if mm(s.top) < y - 0.5:
            msgs.append(f"{s.name} overlaps the item above by {y - mm(s.top):.1f} mm")
        y = mm(s.top) + heights[s.shape_id]
    room = bottom - INSET - y
    msgs.append(f"{room:.1f} mm free below the last item" if room >= 0 else f"OVERFLOW by {-room:.1f} mm")
    print(f"  {name}: " + "; ".join(msgs))


# ------------------------------------------------------------ main
def main():
    prs = Presentation(SRC)
    slide = prs.slides[0]
    sh = {s.shape_id: s for s in slide.shapes}

    # title (first paragraph only; authors and affiliation untouched)
    t = sh[TITLE]
    body_p = t.text_frame.paragraphs
    n_par = len(body_p)
    r0 = rpr(t, 0, 0)
    for r in list(body_p[0]._p.findall(f"{A}r")):
        body_p[0]._p.remove(r)
    nr = etree.Element(f"{A}r")
    nr.append(r0)
    etree.SubElement(nr, f"{A}t").text = ("Perturb-seq regulators of coloc genes carry shared, not disease-specific, "
                                          "heritability" + D)
    ppr = body_p[0]._p.find(f"{A}pPr")
    (ppr.addnext(nr) if ppr is not None else body_p[0]._p.insert(0, nr))
    assert n_par == len(t.text_frame.paragraphs)

    # Introduction
    s = sh[INTRO]
    plain, b = rpr(s, 0, 0), rpr(s, 0, 2)
    rebuild(s, [
        (0, [("Colocalisation of CD4+ T-cell eQTLs with GWAS nominated 232 colocalised (coloc) genes across 18 traits "
              "(12 immune-mediated diseases, IMDs, and 6 controls). We extend each coloc gene through a genome-wide "
              "CRISPRi Perturb-seq screen in CD4+ T cells to its regulators (knockdowns that change its expression) "
              "and targets (genes that change when it is knocked down).", plain)]),
        (1, [("Do these regulators and targets carry heritability, and is it specific to each disease?", b)]),
        (1, [("Most knockdowns change a handful of genes; a few change thousands (broad knockdowns, right).",
              plain)])])

    # section leads
    s = sh[B_BOX]
    one_run(s, "Regulators add little heritability beyond coloc genes and baseline annotations." + D)
    s = sh[C_HDR]
    one_run(s, "Specific to colocs?")
    s = sh[C_BOX]
    b, plain = rpr(s, 1, 0), rpr(s, 1, 1)
    rebuild(s, [(0, [("Does starting from coloc genes matter, or would similar T-cell-expressed genes give the "
                      "same signal?", b)]),
                (1, [("Null: ", b), ("each coloc gene is replaced by a random gene matched on baseline expression "
                                     "and on its numbers of regulators and targets, then expanded with the same "
                                     "rules (200 draws).", plain)])])
    s = sh[D_BOX]
    b, recov = rpr(s, 0, 0), [(r.text, copy.deepcopy(r._r.find(f"{A}rPr"))) for r in s.text_frame.paragraphs[1].runs]
    rebuild(s, [(0, [("Random matched genes reach many of the same regulators." + D, b)]), (1, recov)])

    # captions and takeaways
    for sid, txt in TEXT.items():
        one_run(sh[sid], txt)

    # Discussion
    s = sh[DISC]
    head, bld, plain = rpr(s, 0, 0), rpr(s, 3, 0), rpr(s, 3, 1)
    bld, plain = bold(bld), bold(plain, False)
    rebuild(s, [
        (0, [("What we learned", head)]),
        (1, [("Coloc genes carry disease heritability. Their regulators are enriched for IMD heritability but add "
              "little beyond coloc genes and baseline annotations, and converge on regulators shared across diseases, "
              "more so among IMDs." + D, plain)]),
        (0, [("Open problems", head)]),
        (3, [("Broad knockdowns dominate the overlap between traits.", bld),
             (" Direct rather than total effects could show where disease-specific signal merges into shared immune "
              "regulation." + D, plain)]),
        (3, [("Binary gene sets ignore effect size and direction", bld),
             (", which could carry more disease-specific signal." + D, plain)]),
        (3, [("Few coloc genes per disease limit power.", bld),
             (" More colocalisation sources and joint models across IMDs and related quantitative traits could "
              "help." + D, plain)])])

    # pictures
    old_a = sh[A_PIC]
    a = replace_picture(slide, old_a, "panel_A", width=Mm(255))      # full size: 24 pt text stays 24 pt
    a.left = Mm(mm(sh[INTRO].left) + (mm(sh[INTRO].width) - 255) / 2)
    new = {panel: replace_picture(slide, sh[sid], panel).shape_id for panel, sid in PICS.items()}
    sh = {s.shape_id: s for s in slide.shapes}
    a_id = a.shape_id

    # heights: pictures as placed; changed text boxes estimated; others as stored by PowerPoint
    H = {k: mm(v.height) for k, v in sh.items()}
    for sid in list(TEXT):
        H[sid] = est(sh[sid], 24 if sid != C_LINE else 32, italic=sid != C_LINE)
        sh[sid].height = Mm(H[sid])

    print("Layout (mm):")
    restack("Introduction", sh[INTRO], [[sh[a_id], sh[A_CAP]]], H)
    restack("Specific to colocs?", sh[C_BOX], [[sh[new["panel_C"]], sh[C_CAP]], [sh[C_LINE]]], H)
    check("Heritability explained by regulators", sh[B_BOX], [sh[24], sh[2], sh[84], sh[86], sh[17]], H)
    check("Shared regulators", sh[D_BOX], [sh[new["panel_D"]], sh[D_CAP], sh[91], sh[new["panel_D2"]], sh[94]], H)
    check("Broad knockdowns drive the overlap", sh[7], [sh[92], sh[G_CAP]], H)
    disc = sh[DISC]
    paras = [[(r.text, "b" if r.font.bold else "") for r in p.runs] for p in disc.text_frame.paragraphs]
    need = text_height(paras, 32, mm(disc.width) - 2 * INSET, spc_bef=SPC_BEF) + 2 * INSET
    print(f"  Discussion: text {need:.1f} mm in a {mm(disc.height):.1f} mm box "
          f"({mm(disc.height) - need:.1f} mm free)")
    prs.save(OUT)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
