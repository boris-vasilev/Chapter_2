"""Apply post-v2 changes to the hand-edited poster_v2.pptx -> poster_v3.pptx.

  1. Panel A: new figure (dashed edges, "broad-effect knockdown", edge legend)
     swapped in at the same position and size; caption text replaced.
  2. Panel D2 added to Section 3 (below).

poster_v2.pptx was edited by hand in PowerPoint after make_poster.py built it
(title, authors, Introduction, Discussion, References, approved text), so it
is not rebuilt from the template: this script opens it, leaves every other
section alone, and in Section 3 ("Shared regulators") stacks

    lead text | panel D + caption | D line | panel D2 + caption | D2 line

with equal gaps inside the section box (same rule as make_poster.py). New text
boxes are clones of the existing D caption (24 pt italic) and D line (32 pt),
so their formatting is the hand-edited one. If the section does not fit at
5 mm gaps it is laid out at 5 mm and the overflow is reported; nothing shrinks.

    cd poster && uv run python edit_poster.py
"""

import copy

from PIL import Image
from pptx import Presentation
from pptx.util import Emu, Mm

from make_poster import A, ATTACH, D, INSET, MIN_GAP, SPC_BEF, png, text_height

SRC, OUT = "poster_v2.pptx", "poster_v3.pptx"
A_CAP = 82                                     # panel A caption shape (approved text, no [draft])
A_TEXT = ("A knockdown that changes thousands of genes is a regulator of almost any gene set, so its link to "
          "colocalised genes says little about any single disease; right, share of knockdowns changing at least k "
          "genes, with the top 10, 5 and 1% marked (n = 6,838 / 7,112 / 7,156 knockdowns at Rest / 8 h / 48 h).")
BOX, D_PIC, D_CAP, D_LINE = 5, 90, 19, 91     # Section 3 body box and its existing items (shape ids)
D2_CAP = ("Immune-mediated traits share more regulators with each other than their matched random genes do (no draw "
          "reaches the observed overlap), whereas overlap involving control traits is mostly reproduced (grey, "
          "median and 2.5–97.5% of 200 draws, pairing trait i's draw k with trait j's draw k+1; n = 61 IMD–IMD, "
          "72 IMD–control and 15 control–control pairs)." + D)
D2_LINE = "Beyond what matched random genes reach, immune-mediated diseases still share regulators." + D

mm = lambda e: Emu(e).mm  # noqa: E731


def clone_text(slide, src, new_id, text):
    """Copy a text shape (formatting kept), set its single run's text."""
    el = copy.deepcopy(src._element)
    for lst in el.findall(f".//{A}extLst"):
        lst.getparent().remove(lst)
    nv = el.find(".//{http://schemas.openxmlformats.org/presentationml/2006/main}cNvPr")
    nv.set("id", str(new_id))
    nv.set("name", f"Text {new_id}")
    runs = el.findall(f".//{A}r")
    runs[0].find(f"{A}t").text = text
    for r in runs[1:]:
        r.getparent().remove(r)
    slide.shapes._spTree.append(el)
    return {s.shape_id: s for s in slide.shapes}[new_id]


def lead_paras(box):
    return [[(r.text, "b" if r.font.bold else "") for r in p.runs] for p in box.text_frame.paragraphs]


def update_A(slide, sh):
    """Replace panel A's picture in place (same position, size, z-order) and its caption text."""
    old = next(s for s in slide.shapes if s.name == "panel_A (600 dpi)")
    w, h = Image.open(png("panel_A")).size
    assert abs(mm(old.height) - mm(old.width) * h / w) < 0.5, "panel A aspect changed"
    new = slide.shapes.add_picture(str(png("panel_A")), old.left, old.top, old.width, old.height)
    new.name = old.name
    old._element.addprevious(new._element)          # take the old picture's place in the z-order
    old._element.getparent().remove(old._element)
    runs = sh[A_CAP]._element.findall(f".//{A}r")
    runs[0].find(f"{A}t").text = A_TEXT
    for r in runs[1:]:
        r.getparent().remove(r)
    print("panel A: picture and caption replaced")


def main():
    prs = Presentation(SRC)
    slide = prs.slides[0]
    sh = {s.shape_id: s for s in slide.shapes}
    update_A(slide, sh)
    sh = {s.shape_id: s for s in slide.shapes}
    box = sh[BOX]
    inner_w = mm(box.width) - 2 * INSET
    nid = max(sh) + 1

    pic = slide.shapes.add_picture(str(png("panel_D2")), sh[D_PIC].left, 0, width=Mm(255))
    pic.name = "panel_D2 (600 dpi)"
    w, h = Image.open(png("panel_D2")).size
    cap = clone_text(slide, sh[D_CAP], nid, D2_CAP)
    line = clone_text(slide, sh[D_LINE], nid + 1, D2_LINE)
    # estimated heights for the new text (Arial metrics + insets, as in make_poster.py); existing: their own
    cap.height = Mm(text_height([[(D2_CAP, "")]], 24, inner_w, italic=True) + 2.54)
    line.height = Mm(text_height([[(D2_LINE, "")]], 32, inner_w) + 2.54)
    pic.height = Mm(255 * h / w)

    groups = [[sh[D_PIC], sh[D_CAP]], [sh[D_LINE]], [pic, cap], [line]]
    top, bottom = mm(box.top), mm(box.top) + mm(box.height)
    start = top + INSET + text_height(lead_paras(box), 32, inner_w, spc_bef=SPC_BEF)
    need = sum(mm(s.height) for g in groups for s in g) + ATTACH * sum(len(g) - 1 for g in groups)
    slots = len(groups) + 1
    gap = (bottom - INSET - start - need) / slots
    print(f"Section 3: box {top:.1f}-{bottom:.1f} mm, content {need:.1f} mm + lead, {slots} gaps")
    if gap < MIN_GAP:
        print(f"PROBLEM: Section 3 needs {(MIN_GAP - gap) * slots:.0f} mm more than its box has at {MIN_GAP:.0f} mm "
              f"gaps ({-gap * slots:.0f} mm more even with no gaps); laid out at {MIN_GAP:.0f} mm, it runs past "
              f"the column bottom. Nothing was shrunk.")
        gap = MIN_GAP
    else:
        print(f"fits: gap {gap:.1f} mm x {slots} = {gap * slots:.1f} mm free")
    y = start
    for g in groups:
        y += gap
        for k, s in enumerate(g):
            s.top = Mm(y)
            y += mm(s.height) + (ATTACH if k < len(g) - 1 else 0)
    print(f"last item ends at {y:.1f} mm; box bottom {bottom:.1f} mm; page {mm(prs.slide_height):.1f} mm")
    prs.save(OUT)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
