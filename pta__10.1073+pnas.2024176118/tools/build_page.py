#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as P
import seqprimers as sp
from chemdraw import Scene, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "pta.html"


def render():
    graph = P.protocol_graph()
    terminal = graph.materials["sequencing_stock"]
    plan = graph.sequencing[terminal.id]
    strand = terminal.state.strands["copies"]
    library_view = Scene()
    library_view.strand("retained", strand.segs, label=strand.label)
    library_view.labels("retained")
    return assemble_page(graph, (
        head(P.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{P.TITLE}</h1>',
        f'<p class="research-notes"><a href="{P.NOTES}">Research notes</a></p>',
        info(P.SOURCE),
        '<p>The original human benchmark used PTA to amplify genomic DNA from '
        'individual cells before sequencing.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(P.READ_SPECS, plan.limitation),
        panel(library_view.rows(), cls="long",
              caption="Inferred outer P5/P7 intervals and physical i5/i7 regions "
                      "flank the retained genomic copy. Exact index widths and read entry remain open."),
        '<h2>How amplified genomic copies reach the indexed library</h2>',
        '<p>Termination limits further extension of a class of PTA daughter strands. '
        'The purified reaction enters HyperPlus without fragmentation. Adapter '
        'ligation, PCR and gel selection produce the recovered library. Processing '
        'of individual blocked PTA ends remains unresolved.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("pta_product", "genome"),
            ("prepared", "purified"),
            ("ligated", "prepared"),
            ("selected", "post_ligation_eluate"),
        )),
        '<details><summary>Conditional adapter contact and benchmark source scope</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        f'<p>{P.CAVEAT}</p>',
        '<p>The displayed benchmark library uses the 15-cycle PCR from the main '
        'Library Preparation Methods. The CD34+ cord-blood kindred-cell arm uses '
        'the supplier PTA and a separate eight-cycle library PCR.</p>',
        '</details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
