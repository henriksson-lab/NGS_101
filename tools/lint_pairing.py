#!/usr/bin/env python3
"""
Lint every generated page for duplex drawings whose columns do not base-pair.

SVG diagrams declare each Scene strand's annealed partner. Check those contacts
within each panel or reaction state. For older panels without explicit pairing metadata,
use adjacent antiparallel lines as a duplex. In both cases each overlapping
base column must satisfy chemdraw.bases_pair.

New drawings should be built with chemdraw.Scene, which cannot produce these at all.

Run:  python3 tools/lint_pairing.py [files...]     (default: every *.html under the repo)
Exit status 1 if anything is found.
"""
from __future__ import annotations

import html
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "lib"))
from chemdraw import bases_pair  # noqa: E402

SKIP = {"ref", "_data", ".cache", "_site"}   # archived exemplars, download caches, the assembled site
SEQ_TOKEN = re.compile(r"[ACGTUNWSRYKMBDHVXIacgtunwsrykmbdhvxi.]{3,}")
NATIVE_SEQ_TOKEN = re.compile(r"[ACGTUNWSRYKMBDHVXIacgtunwsrykmbdhvxi.]+")
WORD = re.compile(r"[A-Za-z.]+")


def orientation(line: str) -> str | None:
    fwd = "5'-" in line or "-3'" in line
    rev = "3'-" in line or "-5'" in line
    if fwd == rev:
        return None
    return "53" if fwd else "35"


NOT_BASES = re.compile(r"/[^/\s]+/|\[[^\]]*\]|\([^)]*\)")   # /5Phos/, [8bp UMI], (A)n


def cells(line: str, span: tuple[int, int] | None = None) -> dict[int, str]:
    out = {}
    if span is not None:
        start, end = span
        line = " " * start + line[start:end]
    line = NOT_BASES.sub(lambda m: " " * len(m.group()), line)
    # only what lies between the strand's own end labels is sequence: a gutter label
    # ("cDNA") before 5'-/3'- or a note after -3'/-5' is not
    heads = [i for i in (line.find("5'-"), line.find("3'-")) if i >= 0]
    if heads:
        h = min(heads) + 3
        line = " " * h + line[h:]
    tails = [i for i in (line.rfind("-3'"), line.rfind("-5'")) if i >= 0]
    if tails:
        line = line[:max(tails)]
    token = NATIVE_SEQ_TOKEN if span is not None else SEQ_TOKEN
    for m in WORD.finditer(line):
        w = m.group()
        if token.fullmatch(w) and not set(w) <= {"."}:
            for i, ch in enumerate(m.group()):
                out[m.start() + i] = ch
    return out


def lint_text(text: str) -> list[tuple[str, str, str, int]]:
    """-> [(caption, upper line, lower line, n bad columns)]"""
    found = []

    def check_pair(caption, a, b, span_a=None, span_b=None):
        oa, ob = orientation(a), orientation(b)
        if not oa or not ob or oa == ob:
            return
        ca, cb = cells(a, span_a), cells(b, span_b)
        both = set(ca) & set(cb)
        bad = [c for c in both if not bases_pair(ca[c], cb[c])]
        if bad:
            marks = "".join("^" if i in bad else " " for i in range(max(bad) + 1))
            found.append((caption, a.rstrip(), b.rstrip() + "\n    " + marks, len(bad)))

    blocks: list[tuple[str, list[str]]] = []
    for classes, figure in re.findall(r'<figure class="([^"]*)"[^>]*>(.*?)</figure>',
                                       text, flags=re.S):
        if "chem-panel" not in classes.split():
            continue
        cap = re.search(r"<figcaption>(.*?)</figcaption>", figure, flags=re.S)
        caption = html.unescape(re.sub(r"<[^>]+>", "", cap.group(1)))[:90] if cap else ""
        svg = re.search(r'<svg class="chem-svg[^>]*>(.*?)</svg>', figure, flags=re.S)
        if not svg:
            continue
        lines = []
        explicit = []
        action = caption
        workflow = "reaction-panel" in classes.split()

        def check_state():
            strands = {(scope, name): (line, span) for scope, name, _, line, span in explicit}
            for scope, _, partner, line, span in explicit:
                if (scope, partner) in strands:
                    other, other_span = strands[scope, partner]
                    check_pair(action, other, line, other_span, span)

        for attrs, row in re.findall(r"<text\b([^>]*)>(.*?)</text>", svg.group(1), flags=re.S):
            # Typed SVG annotations can contain strings such as "5'-phosphate" without
            # being molecular strands. Only untyped text remains eligible for the legacy
            # orientation heuristic.
            if re.search(
                r'\bclass="[^"]*\b(?:chem-comment|chem-(?:binding|process|state|reaction)-label)\b',
                attrs,
            ):
                if workflow and 'class="chem-reaction-label"' in attrs:
                    check_state()
                    explicit.clear()
                    action = html.unescape(re.sub(r"<[^>]+>", "", row))[:90]
                lines.append("")
                continue
            # SVG accessibility/hover metadata is not visible sequence text.
            row = re.sub(r"<title\b[^>]*>.*?</title>", "", row, flags=re.S)
            row = re.sub(
                r'<tspan class="[^"]*\bchem-unp\b[^"]*">(.*?)</tspan>',
                lambda m: " " * len(html.unescape(re.sub(r"<[^>]+>", "", m.group(1)))),
                row, flags=re.S)
            plain = html.unescape(re.sub(r"<[^>]+>", "", row))
            relationship = re.search(
                r'data-chem-pairing-scope="(\d+)" data-chem-strand="([^"]+)" '
                r'data-chem-partner="([^"]*)"', attrs,
            )
            if relationship:
                bounds = re.search(
                    r'data-chem-sequence-start="(\d+)" data-chem-sequence-end="(\d+)"', attrs,
                )
                span = tuple(map(int, bounds.groups())) if bounds else None
                explicit.append((*relationship.groups(), plain, span))
            spans = re.search(r'data-chem-strand-spans="([^"]+)"', attrs)
            if spans:
                for scope, name, partner, start, end in json.loads(html.unescape(spans[1])):
                    explicit.append((str(scope), name, partner, plain, (start, end)))
            lines.append("" if relationship or spans else plain)
        check_state()
        if not workflow:
            blocks.append((caption, lines))
    for block in re.findall(r"<pre>(.*?)</pre>", text, flags=re.S):
        cap = re.search(r"<i>(.*?)</i>", block, flags=re.S)
        caption = html.unescape(re.sub(r"<[^>]+>", "", cap.group(1)))[:90] if cap else ""
        # <unp> marks segments a Scene drew deliberately unpaired (a 5' flap): blank them
        block = re.sub(r"<unp>(.*?)</unp>", lambda m: " " * len(
            html.unescape(re.sub(r"<[^>]+>", "", m.group(1)))), block, flags=re.S)
        plain = html.unescape(re.sub(r"<[^>]+>", "", block))
        blocks.append((caption, plain.split("\n")))
    for caption, lines in blocks:
        for a, b in zip(lines, lines[1:]):
            check_pair(caption, a, b)
    return found


def main(argv: list[str]) -> int:
    files = [Path(a).resolve() for a in argv] or sorted(
        p for p in ROOT.rglob("*.html") if not (set(p.relative_to(ROOT).parts) & SKIP))
    total = 0
    for f in files:
        for caption, a, b, n in lint_text(f.read_text()):
            total += 1
            print(f"{f.relative_to(ROOT)}: {n} unpaired column(s)  [{caption}]\n    {a}\n    {b}\n")
    print(f"{total} problem duplex(es)")
    return 1 if total else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
