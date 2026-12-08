#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "digenome-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    placeholders = tuple(part.name + "'" for part in plan.library if part.is_role_token())
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Whole-genome reads report the sequence and mapped starts of '
        'fragments across the sample. Repeated starts at the same genomic '
        'coordinate support a candidate cleavage site against the background '
        'of randomly sheared DNA. The original study used HiSeq X Ten. '
        'Read and index cycles and precise primer starts remain unassigned.</p>',
        panel(duplex_rows(plan.library, label="library", unpaired=placeholders),
              cls="long", caption=M.FINAL_CAPTION),
        '<h2>From the recovered DNA to the whole-genome library</h2>',
        '<p>The library retains both fragments with an existing break end and '
        'fragments with two sheared ends. The model shows end polishing and '
        'inferred adapter stems. Historical ligating ends remain unresolved.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, annotations=False,
                              first_view=(("library", "clean"),)),
        '<details><summary>Read table and unassigned primer sites</summary>',
        sp.unresolved_read_content_table(
            plan.library, M.SEQUENCING_UNAVAILABLE, read_lengths=plan.read_lengths,
            acquired_roles=plan.acquired_roles, declared_only=True,
            read_uses=plan.read_uses, read_length_basis=plan.read_length_basis),
        '</details>',
        '<details><summary>Adapter inference and separate vendor comparison</summary>',
        info(M.CAVEAT),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
