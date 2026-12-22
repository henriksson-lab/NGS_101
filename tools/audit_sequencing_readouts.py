#!/usr/bin/env python3
"""Audit sequencing primer contacts and terminal sequences in open readouts."""
from __future__ import annotations

import argparse
from collections import Counter
import concurrent.futures
import contextlib
import csv
import html
import io
import json
from pathlib import Path
import re
import subprocess
import sys

from selftest_source_oligos import ROOT, graph_module_paths, load

from readout_order import _output_views, put_output_views_after_reactions
from presentation_audit import sequencing_end_problems
from seqprimers import ensure_read_content, locate


DETAIL = re.compile(r"</?details\b[^>]*>", re.I)
FIGURE = re.compile(r"<figure\b[^>]*>(.*?)</figure>", re.S)
STRAND = re.compile(r'<text\b[^>]*class="chem-strand-text"[^>]*>(.*?)</text>', re.S)
TITLE = re.compile(r"<title\b[^>]*>.*?</title>", re.S)
TAG = re.compile(r"<[^>]+>")


def closed_details_removed(markup: str) -> str:
    """Preserve default-open disclosures that are themselves visible."""
    parts, hidden, stack, cursor = [], 0, [], 0
    for tag in DETAIL.finditer(markup):
        if not hidden:
            parts.append(markup[cursor:tag.start()])
        if tag[0].startswith("</"):
            if stack:
                hidden -= stack.pop()
        else:
            folded = not re.search(r"\sopen(?:[\s=>])", tag[0], re.I)
            stack.append(folded)
            hidden += folded
        cursor = tag.end()
    if not hidden:
        parts.append(markup[cursor:])
    return "".join(parts)


def figures(markup: str) -> list[tuple[str, tuple[str, ...]]]:
    return [(html.unescape(TAG.sub("", TITLE.sub("", figure))),
             tuple(html.unescape(TAG.sub("", TITLE.sub("", row)))
                   for row in STRAND.findall(figure)))
            for figure in FIGURE.findall(markup)]


def in_figures(role: str, sequence: str, candidates) -> bool:
    return any(role in text and any(sequence in row for row in strands)
               for text, strands in candidates)


def inspect(slug: str, page_file: str | None) -> list[tuple]:
    modules = graph_module_paths(ROOT / slug)
    if not modules:
        return [("—", "no_graph", 0, 0, "—", "—", "—")]
    page = ROOT / page_file if page_file else None
    if page and page.is_file():
        markup = put_output_views_after_reactions(page.read_text(encoding="utf-8"))
        open_markup = closed_details_removed(markup)
        open_readouts = _output_views(open_markup)
        shown = figures("".join(open_markup[view.start:view.end] for view in open_readouts))
        anywhere = figures(markup)
    else:
        open_readouts, shown, anywhere = (), (), ()
    results = []
    for path in modules:
        with contextlib.redirect_stdout(io.StringIO()):
            sys.path.insert(0, str(path.parent))
            try:
                graph = load(path).protocol_graph()
            finally:
                sys.path.pop(0)
        if not graph.sequencing:
            results.append(("—", "no_sequencing_terminal", 0, 0, "—", "—", "—"))
        for terminal, plan in graph.sequencing.items():
            contacts = []
            unplaced = {read.read for read in plan.unplaced_reads}
            for primer in plan.primers:
                hit = locate(plan.library, primer) if plan.library is not None else None
                if hit:
                    drawn = primer.seq if hit.strand == "bottom" else primer.seq[::-1]
                    contacts.append((primer.role, drawn))
                else:
                    unplaced.add(primer.role)
            # A different library on the same page can use the same primer.
            if len(graph.sequencing) > 1 and contacts:
                library = plan.library.top()
                open_figures = [(text, rows) for text, rows in shown
                                if any(library in strand for strand in rows)]
                all_figures = [(text, rows) for text, rows in anywhere
                               if any(library in strand for strand in rows)]
            else:
                open_figures, all_figures = shown, anywhere
            missing = [(role, seq) for role, seq in contacts
                       if not in_figures(role, seq, open_figures)]
            elsewhere = [role for role, seq in missing if in_figures(role, seq, all_figures)]
            if not page or not page.is_file():
                finding = "no_rendered_page"
            elif not contacts:
                finding = "no_computed_contact"
            elif not open_readouts:
                finding = "no_open_readout_detected"
            elif missing:
                finding = "missing_visible_contacts"
            else:
                finding = "computed_contacts_visible"
            results.append((terminal, finding, len(contacts), len(contacts) - len(missing),
                            ", ".join(role for role, _ in missing) or "—",
                            ", ".join(elsewhere) or "—", ", ".join(sorted(unplaced)) or "—"))
    return results


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--ends", action="store_true",
                        help="report the publication gate for both library ends")
    parser.add_argument("--jobs", type=int, default=10)
    parser.add_argument("--worker", nargs=2, metavar=("SLUG", "PAGE"), help=argparse.SUPPRESS)
    parser.add_argument("protocols", nargs="*")
    args = parser.parse_args()
    if args.worker:
        slug, page = args.worker
        print(json.dumps(inspect(slug, None if page == "—" else page)))
        return 0
    sys.path.insert(0, str(ROOT))
    from build_index import diagram_out

    with (ROOT / "catalogue/ours.tsv").open(encoding="utf-8") as file:
        rows = list(csv.DictReader(file, delimiter="\t"))
    catalogue = {row["dir"]: row["status"] for row in rows}
    published = [row["dir"] for row in rows
                 if row["status"] == "documented" and row["section"] == "published"]
    names = sorted(args.protocols or (published if args.ends else catalogue))
    if unknown := set(names) - catalogue.keys():
        parser.error("unknown protocols: " + ", ".join(sorted(unknown)))
    paths = {name: diagram_out(name) for name in names}

    if args.ends:
        counts = Counter()
        with contextlib.ExitStack() as stack:
            output = stack.enter_context(args.output.open("w", encoding="utf-8", newline="")) if args.output else sys.stdout
            writer = csv.writer(output, delimiter="\t", lineterminator="\n")
            writer.writerow(("protocol", "catalogue_status", "finding", "details"))
            for name, path in paths.items():
                if path is None or not path.is_file():
                    finding, details = "no_rendered_page", ""
                else:
                    try:
                        markup = ensure_read_content(path.read_text(encoding="utf-8"),
                                                     "sequencing end audit", require_declared=True)
                        problems = sequencing_end_problems(markup)
                    except ValueError as exc:
                        problems = [str(exc)]
                    finding = "review_required" if problems else "passes_ends_gate"
                    details = "; ".join(problems)
                counts[finding] += 1
                writer.writerow((name, catalogue[name], finding, details))
        print(f"{len(names)} catalogue entries, {dict(counts)}", file=sys.stderr)
        return 0

    def run(name):
        page = paths[name]
        try:
            proc = subprocess.run(
                [sys.executable, __file__, "--worker", name,
                 str(page.relative_to(ROOT)) if page else "—"],
                timeout=90, capture_output=True, text=True, cwd=ROOT, check=True)
            return name, json.loads(proc.stdout)
        except (ValueError, subprocess.SubprocessError) as error:
            message = getattr(error, "stderr", None) or str(error)
            return name, [("—", "audit_error", 0, 0, message.strip().splitlines()[-1], "—", "—")]

    counts = Counter()
    with contextlib.ExitStack() as stack:
        output = stack.enter_context(args.output.open("w", encoding="utf-8", newline="")) if args.output else sys.stdout
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(("protocol", "catalogue_status", "terminal", "finding", "computed_contacts",
                         "visible_contacts", "missing_visible_roles", "shown_elsewhere",
                         "unplaced_roles"))
        pool = stack.enter_context(concurrent.futures.ThreadPoolExecutor(args.jobs))
        for name, rows in pool.map(run, names):
            for row in rows:
                counts[row[1]] += 1
                writer.writerow((name, catalogue[name], *row))
    print(f"{len(names)} catalogue entries, {dict(counts)}", file=sys.stderr)
    return int(bool(counts["audit_error"]))


if __name__ == "__main__":
    raise SystemExit(main())
