"""Revision documents built from the clean revised manuscript.

1. Marked manuscript: a copy of the clean DOCX in which every paragraph that is new or substantially
   revised relative to the submitted manuscript (best difflib similarity < 0.85 to any submitted
   paragraph) is highlighted in yellow. Tables are not highlighted.
2. Line-number map: the clean DOCX is rendered to PDF with LibreOffice; the line numbers printed in
   the margin are read back with pdftotext and every [[L:phrase]] anchor of the response letter is
   resolved to the line on which the phrase starts.
3. Response to reviewers and cover letter (DOCX), with {{tokens}} from results/key_numbers_rev.json.

usage: python scripts/build_letters.py
"""
from __future__ import annotations

import datetime as _dt
import difflib
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

from docx import Document
from docx.enum.text import WD_COLOR_INDEX
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from kincp.utils import PKG_ROOT, RESULTS_DIR  # noqa: E402
import build_revision as br  # noqa: E402

MS = PKG_ROOT / "manuscript"
SRC = MS / "src_rev"
CLEAN = MS / "Revised_Manuscript_clean.docx"
MARKED = MS / "Revised_Manuscript_marked.docx"
OLD_MD = MS / "Final_Manuscript.md"
ANCHOR = re.compile(r"\[\[L:([^\]]+)\]\]")


def norm(s: str) -> str:
    s = s.replace("–", "-").replace("—", "-").replace("−", "-").replace(" ", " ")
    s = re.sub(r"[*_`$\\{}]", "", s)
    return re.sub(r"\s+", " ", s).strip().lower()


def old_paragraphs() -> list[str]:
    t = OLD_MD.read_text()
    paras = [norm(p) for p in re.split(r"\n\s*\n|\n\* |\n\d+\. ", t)]
    return [p for p in paras if len(p) > 20]


def mark(clean: Path, out: Path, threshold: float = 0.85) -> dict:
    old = old_paragraphs()
    words_old = [set(p.split()) for p in old]
    d = Document(clean)
    n_new = n_all = 0
    stop = False
    for p in d.paragraphs:
        txt = norm(p.text)
        if p.style is not None and p.style.name == "Heading 1" and txt in ("tables", "literature cited"):
            stop = txt == "tables"
        if stop or len(txt) < 20 or (p.style is not None and p.style.name == "Bibliography"):
            continue
        n_all += 1
        w = set(txt.split())
        cand = sorted(range(len(old)), key=lambda i: -len(w & words_old[i]))[:8]
        best = max((difflib.SequenceMatcher(None, txt, old[i], autojunk=False).ratio() for i in cand), default=0)
        if best < threshold:
            n_new += 1
            for r in p.runs:
                r.font.highlight_color = WD_COLOR_INDEX.YELLOW
    # explanatory note at the top
    first = d.paragraphs[0]
    note = first.insert_paragraph_before(
        "Marked version. Text that is new or substantially revised in response to the editor and reviewers is "
        "highlighted in yellow. Deleted material (the selection analysis, the research-question lists and the "
        "redundant tables and figures) is described in the response letter. Line numbers in the response refer "
        "to the clean version.")
    for r in note.runs:
        r.bold = True
    br.suppress_line_numbers(note)
    d.save(out)
    return dict(paragraphs=n_all, highlighted=n_new)


def render_lines(docx: Path) -> list[tuple[int, str]]:
    with tempfile.TemporaryDirectory() as td:
        subprocess.run(["soffice", "--headless", "--convert-to", "pdf", "--outdir", td, str(docx)],
                       check=True, capture_output=True)
        pdf = Path(td) / (docx.stem + ".pdf")
        txt = subprocess.run(["pdftotext", "-layout", str(pdf), "-"], check=True, capture_output=True,
                             text=True).stdout
        (MS / "Revised_Manuscript_clean.pdf").write_bytes(pdf.read_bytes())
    lines, pending = [], []
    for raw in txt.splitlines():
        if not raw.strip() or "\f" in raw and not raw.replace("\f", "").strip():
            continue
        m = re.match(r"^\s*(\d{1,4})\s*$", raw)
        if m:                                   # number printed on its own line (e.g. next to an equation)
            lines.append((int(m.group(1)), " ".join(pending)))
            pending = []
            continue
        m = re.match(r"^\s*(\d{1,4})\s{2,}(\S.*)$", raw)
        if m:
            lines.append((int(m.group(1)), " ".join(pending + [m.group(2)])))
            pending = []
        else:
            pending.append(raw.strip())
    return lines


def resolve(phrase: str, lines: list[tuple[int, str]]) -> int:
    target = norm(phrase)
    # join consecutive lines so that phrases spanning a line break are found
    flat, starts = "", []
    for no, t in lines:
        if not t.strip():          # bare page number or empty margin number: no text to match
            continue
        starts.append((len(flat), no))
        flat += norm(t) + " "
    pos = flat.find(target)
    if pos < 0:
        # retry with hyphenation removed
        pos = flat.replace("- ", "").find(target)
        if pos < 0:
            raise KeyError(f"anchor not found in rendered manuscript: {phrase!r}")
    no = starts[0][1]
    for off, n in starts:
        if off > pos:
            break
        no = n
    return no


def letter_docx(md_text: str, out: Path, numbered: bool = False):
    with tempfile.TemporaryDirectory() as td:
        ref = Path(td) / "reference.docx"
        br.reference_docx(ref)
        src = Path(td) / "letter.md"
        src.write_text(md_text)
        subprocess.run(["pandoc", str(src), "-f", "markdown+tex_math_dollars", "-t", "docx",
                        "--reference-doc", str(ref), "-o", str(out)], check=True)
    d = Document(out)
    from docx.shared import Inches, Pt
    from docx.enum.text import WD_LINE_SPACING
    sec = d.sections[0]
    sec.left_margin = sec.right_margin = sec.top_margin = sec.bottom_margin = Inches(1)
    for p in d.paragraphs:
        p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
        p.paragraph_format.space_after = Pt(6)
    br.page_numbers(sec)
    d.save(out)


def main():
    nums = json.load(open(RESULTS_DIR / "key_numbers_rev.json"))
    info = mark(CLEAN, MARKED)
    print("marked:", info)
    lines = render_lines(CLEAN)
    print("rendered lines:", len(lines), "last", lines[-1][0] if lines else None)
    resp = (SRC / "response.md").read_text()
    resp = br.fill(resp, nums)
    found = {}

    def rep(m):
        ph = m.group(1)
        if ph not in found:
            found[ph] = resolve(ph, lines)
        return f"line {found[ph]}"
    resp = ANCHOR.sub(rep, resp)
    json.dump(found, open(MS / "response_line_map.json", "w"), indent=1)
    (MS / "Response_to_Reviewers.md").write_text(resp)
    letter_docx(resp, MS / "Response_to_Reviewers.docx")
    nums = dict(nums, today=_dt.date.today().strftime("%d %B %Y").lstrip("0"))
    cov = br.fill((SRC / "cover_letter.md").read_text(), nums)
    (MS / "Cover_Letter_Revision.md").write_text(cov)
    letter_docx(cov, MS / "Cover_Letter_Revision.docx")
    print("wrote response, cover letter;", len(found), "anchors resolved")


if __name__ == "__main__":
    main()
