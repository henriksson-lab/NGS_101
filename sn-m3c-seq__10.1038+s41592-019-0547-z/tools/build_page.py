#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import snm3c as M
import seqprimers as sp
from chemdraw import Scene, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations, sequencing_limitation

OUT = HERE.parent / "sn-m3c-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    graph.require_publishable()
    plan, = graph.sequencing.values()
    endpoint = Scene()
    endpoint.strand("endpoint order", plan.library.segments,
                    label="Regional order on one amplified contact molecule")
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Both 150-base mates contribute contact and methylation information. '
        'The inherited RP-H primer carries an inline nucleus identifier. '
        'The outer PCR indexes label library pools. Exact native '
        'barcode positions and acquisition of the pool indexes remain open.</p>',
        sp.read_spec_table(M.READ_SPECS),
        panel(endpoint.rows(), cls="long", caption=M.FINAL_CAPTION),
        info("The cultured-cell libraries used MiSeq or HiSeq 4000. The human cortex "
             "libraries used HiSeq 4000 or NovaSeq 6000."),
        info("The analysis trims 25 bases from the 5′ end and three from the 3′ end "
             "of each mate. Those processing windows leave physical adapter and primer positions open."),
        sequencing_limitation(plan),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<h2>From DpnII contact ligation to the single-nucleus methylome library</h2>',
        '<p>DpnII cohesive ends join directly. After sorting, the selected nucleus '
        'supplies DNA for bisulfite conversion. RP-H copies the converted strand '
        'and adds the inline identifier before pooling. Adaptase completes the '
        'other end, and PCR adds the outer indexes.</p>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("contacts", "inactive"),
            ("nucleus", "remaining_contacts"),
            ("converted", "nucleus"),
            ("copied", "annealed"),
            ("pooled", "treated"),
            ("adapted", "ss_copies"),
            ("amplified", "adapted"),
            ("clean3", "column_pool"),
        )),
        '<details><summary>Inherited snmC-seq2 finishing and acquisition scope</summary>',
        info(M.CAVEAT), info(M.SEQUENCING_ENDING), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<p>A separately withdrawn conventional MiSeq library assesses the '
        'contact preparation. Its graph is in the full preparation disclosure.</p>',
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
