"""Build the revised GENETICS manuscript (clean DOCX) from manuscript/src_rev/*.md.

* Text sources are pandoc Markdown with LaTeX mathematics; pandoc converts the mathematics to native,
  editable Word equations (OMML).
* {{token}} placeholders are filled from results/key_numbers_rev.json (scripts/key_numbers_rev.py);
  unresolved tokens abort the build.
* Citations [@key; @key2] and narrative @key are rendered in GENETICS name-year style; the reference
  list contains exactly the cited works (supplementary/citations/*.json).
* Tables (editable) follow the references; figure legends with alt text follow the tables.
* Post-processing: Times New Roman 12 pt, double spacing, continuous line numbers, page numbers.

usage: python scripts/build_revision.py [--out manuscript/Revised_Manuscript_clean.docx]
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt, RGBColor

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from kincp.utils import PKG_ROOT, RESULTS_DIR, TAB_DIR  # noqa: E402
from build_references import CITED, fmt  # noqa: E402

MS = PKG_ROOT / "manuscript"
SRC = MS / "src_rev"
CIT = PKG_ROOT / "supplementary" / "citations"
TOKEN = re.compile(r"\{\{([A-Za-z0-9_]+)\}\}")

NEW_CITED = {
    "perez2014": "Pérez and de los Campos 2014", "delos2013": "de los Campos *et al.* 2013",
    "sorensen2002": "Sorensen and Gianola 2002", "jarquin2014": "Jarquín *et al.* 2014",
    "burgueno2012": "Burgueño *et al.* 2012", "lopezcruz2015": "Lopez-Cruz *et al.* 2015",
    "rousseeuw1987": "Rousseeuw 1987",
}


def intext_forms() -> dict:
    out = {}
    for k, v in {**CITED, **NEW_CITED}.items():
        m = re.match(r"^(.*?)\s*\(?(\d{4})\)?$", v)
        out[k] = (m.group(1).strip(), m.group(2))
    return out


def render_citations(text: str, forms: dict, used: list) -> str:
    def bracket(m):
        parts = [p.strip() for p in m.group(1).split(";")]
        if not any(p.startswith("@") for p in parts):
            return m.group(0)
        out = []
        for p in parts:
            if p.startswith("@"):
                k = p[1:]
                if k not in forms:
                    raise KeyError(f"unknown citation key {k}")
                used.append(k)
                a, y = forms[k]
                out.append(f"{a} {y}")
            else:
                out.append(p)
        return "(" + "; ".join(out) + ")"

    text = re.sub(r"\[([^\[\]]*@[A-Za-z0-9_]+[^\[\]]*)\]", bracket, text)

    def narrative(m):
        k = m.group(1)
        if k not in forms:
            return m.group(0)
        used.append(k)
        a, y = forms[k]
        return f"{a} ({y})"

    return re.sub(r"(?<![\w.])@([A-Za-z0-9_]+)", narrative, text)


def reference_list(used: list) -> str:
    v = json.load(open(CIT / "verified_refs.json"))
    v.update(json.load(open(CIT / "manual_refs.json")))
    v["vovk2005"]["journal"] = "Springer, Cham (2nd edition)"
    entries = []
    for k in sorted(set(used)):
        r = v[k]
        key = r["authors"][0].lower().replace("é", "e").replace("í", "i").replace("ü", "u")
        entries.append((key, r["year"], fmt(r)))
    entries.sort()
    return "\n\n".join(e[2] for e in entries)


def fill(text: str, nums: dict) -> str:
    missing = sorted({m for m in TOKEN.findall(text) if m not in nums})
    if missing:
        raise KeyError(f"unresolved tokens: {missing}")
    return TOKEN.sub(lambda m: str(nums[m.group(1)]), text)


def md_table(df: pd.DataFrame) -> str:
    def cell(v):
        if isinstance(v, float):
            v = f"{v:.3f}"
        return str(v).replace("|", "\\|")
    head = "| " + " | ".join(cell(c) for c in df.columns) + " |"
    sep = "|" + "|".join(["---"] * len(df.columns)) + "|"
    rows = ["| " + " | ".join(cell(x) for x in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join([head, sep] + rows)


def tables_section() -> str:
    spec = json.load(open(SRC / "tables.json"))
    out = ["# Tables"]
    for t in spec:
        df = pd.read_csv(TAB_DIR / t["file"])
        out.append(f"::: {{custom-style=\"TableCaption\"}}\n**{t['label']}** {t['caption']}\n:::")
        out.append(md_table(df))
        if t.get("note"):
            out.append(f"::: {{custom-style=\"TableNote\"}}\n{t['note']}\n:::")
        out.append("```{=openxml}\n<w:p><w:r><w:br w:type=\"page\"/></w:r></w:p>\n```")
    return "\n\n".join(out)


def embed_copy(name: str) -> Path:
    """200-dpi copy of a figure for embedding in the review manuscript (full-resolution files are uploaded separately)."""
    from PIL import Image
    src = PKG_ROOT / "figures" / f"{name}.png"
    dst_dir = MS / "revision_figures" / "embedded_200dpi"
    dst_dir.mkdir(parents=True, exist_ok=True)
    dst = dst_dir / f"{name}.png"
    im = Image.open(src).convert("RGB")
    scale = 200 / 600
    im = im.resize((round(im.width * scale), round(im.height * scale)), Image.LANCZOS)
    im.save(dst, dpi=(200, 200), optimize=True)
    return dst


PAGE_BREAK = "```{=openxml}\n<w:p><w:r><w:br w:type=\"page\"/></w:r></w:p>\n```"


def figures_section() -> str:
    """Figures with their legends, one per page, after the tables (as in the original submission)."""
    spec = json.load(open(SRC / "figures.json"))
    out = ["# Figures and legends"]
    for i, f in enumerate(spec):
        if i:
            out.append(PAGE_BREAK)
        out.append(f"![]({embed_copy(f['file'])}){{width=6.5in}}")
        out.append(f"**{f['label']}** {f['legend']}")
        out.append(f"*Alt text:* {f['alt']}")
    return "\n\n".join(out)


def reference_docx(path: Path):
    """pandoc's default reference.docx restyled for GENETICS (TNR 12, double spacing)."""
    subprocess.run(["pandoc", "-o", str(path), "--print-default-data-file", "reference.docx"], check=True)
    d = Document(path)
    for st in d.styles:
        try:
            f = st.font
        except AttributeError:
            continue
        if f is None:
            continue
        f.name = "Times New Roman"
        rpr = st.element.get_or_add_rPr()
        rf = rpr.find(qn("w:rFonts"))
        if rf is None:
            rf = OxmlElement("w:rFonts")
            rpr.append(rf)
        for a in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
            rf.set(qn(a), "Times New Roman")
        for a in ("w:asciiTheme", "w:hAnsiTheme", "w:cstheme", "w:eastAsiaTheme"):
            if rf.get(qn(a)) is not None:
                del rf.attrib[qn(a)]
        if st.name.startswith("Heading") or st.name in ("Title",):
            f.color.rgb = RGBColor(0, 0, 0)
    sizes = {"Normal": 12, "Body Text": 12, "First Paragraph": 12, "Compact": 12, "Title": 16,
             "Heading 1": 14, "Heading 2": 12, "Heading 3": 12}
    by_name = {s.name: s for s in d.styles}
    for name, sz in sizes.items():
        if name in by_name:
            st = by_name[name]
            st.font.size = Pt(sz)
            pf = st.paragraph_format
            pf.line_spacing_rule = WD_LINE_SPACING.DOUBLE
            pf.space_before = Pt(0)
            pf.space_after = Pt(0)
            if name.startswith("Heading"):
                st.font.bold = True
                st.font.italic = name == "Heading 3"
                pf.space_before = Pt(12)
            if name == "Title":
                st.font.bold = True
                pf.alignment = WD_ALIGN_PARAGRAPH.CENTER
    d.save(path)


def line_numbering(section):
    ln = OxmlElement("w:lnNumType")
    ln.set(qn("w:countBy"), "1")
    ln.set(qn("w:restart"), "continuous")
    ln.set(qn("w:distance"), "360")
    sp = section._sectPr
    anchor = None
    for tag in ("w:pgNumType", "w:cols", "w:formProt", "w:vAlign", "w:noEndnote", "w:titlePg",
                "w:textDirection", "w:bidi", "w:rtlGutter", "w:docGrid"):
        anchor = sp.find(qn(tag))
        if anchor is not None:
            break
    if anchor is not None:
        anchor.addprevious(ln)
    else:
        sp.append(ln)


def page_numbers(section):
    p = section.footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    suppress_line_numbers(p)
    r = p.add_run()
    for kind, txt in (("begin", None), (None, "PAGE"), ("end", None)):
        if kind:
            el = OxmlElement("w:fldChar")
            el.set(qn("w:fldCharType"), kind)
        else:
            el = OxmlElement("w:instrText")
            el.set(qn("xml:space"), "preserve")
            el.text = txt
        r._r.append(el)


def suppress_line_numbers(par):
    ppr = par._p.get_or_add_pPr()
    el = OxmlElement("w:suppressLineNumbers")
    ppr.insert(0, el)


def postprocess(path: Path):
    d = Document(path)
    sec = d.sections[0]
    from docx.shared import Inches
    sec.left_margin = sec.right_margin = Inches(1)
    sec.top_margin = sec.bottom_margin = Inches(1)
    line_numbering(sec)
    page_numbers(sec)
    for p in d.paragraphs:
        sname = p.style.name if p.style is not None else ""
        if sname in ("Authors", "Affiliation"):
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        if sname in ("TableCaption", "TableNote"):
            p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.DOUBLE
    for t in d.tables:
        t.style = d.styles["Table"] if "Table" in [s.name for s in d.styles] else t.style
        tblPr = t._tbl.tblPr
        borders = OxmlElement("w:tblBorders")
        for edge in ("top", "bottom", "insideH"):
            el = OxmlElement(f"w:{edge}")
            el.set(qn("w:val"), "single")
            el.set(qn("w:sz"), "4")
            el.set(qn("w:color"), "808080")
            borders.append(el)
        tblPr.append(borders)
        for row in t.rows:
            for c in row.cells:
                for p in c.paragraphs:
                    p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
                    p.paragraph_format.space_after = Pt(0)
                    p.paragraph_format.space_before = Pt(0)
                    suppress_line_numbers(p)
                    for r in p.runs:
                        r.font.size = Pt(8)
                        r.font.name = "Times New Roman"
    d.save(path)


def assemble(nums: dict) -> str:
    parts = [(SRC / f).read_text() for f in
             ("01_front.md", "02_intro.md", "03_methods.md", "04_results.md", "05_discussion.md", "06_end.md")]
    text = "\n\n".join(parts)
    text = fill(text, nums)
    used: list = []
    text = render_citations(text, intext_forms(), used)
    text += "\n\n# Literature cited\n\n::: {custom-style=\"Bibliography\"}\n" + reference_list(used) + "\n:::\n"
    text += "\n```{=openxml}\n<w:p><w:r><w:br w:type=\"page\"/></w:r></w:p>\n```\n\n"
    text += render_citations(fill(tables_section(), nums), intext_forms(), used)
    text += "\n\n" + render_citations(fill(figures_section(), nums), intext_forms(), used)
    json.dump(dict(cited=sorted(set(used))), open(CIT / "citation_audit_revision.json", "w"), indent=1)
    return text


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(MS / "Revised_Manuscript_clean.docx"))
    a = ap.parse_args()
    nums = json.load(open(RESULTS_DIR / "key_numbers_rev.json"))
    md = assemble(nums)
    (MS / "Revised_Manuscript.md").write_text(md)
    with tempfile.TemporaryDirectory() as td:
        ref = Path(td) / "reference.docx"
        reference_docx(ref)
        subprocess.run(["pandoc", str(MS / "Revised_Manuscript.md"), "-f", "markdown+tex_math_dollars+pipe_tables",
                        "-t", "docx", "--reference-doc", str(ref), "-o", a.out], check=True)
    postprocess(Path(a.out))
    print("wrote", a.out)


if __name__ == "__main__":
    main()
