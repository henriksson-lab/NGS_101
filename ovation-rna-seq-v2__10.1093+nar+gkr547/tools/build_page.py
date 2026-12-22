#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import ovation_rna_seq_v2 as protocol
from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, render_annotations

OUT = HERE.parent / "ovation-rna-seq-v2.html"


def render() -> str:
    graph = protocol.protocol_graph()
    route = workflow_from_protocol_graph(graph, "library",
                                         omit_unchanged=frozenset({"allocate_sheared_portion"}))
    readout = SequencingReadout(
        "library",
        caption="INFERRED — sheared Ovation cDNA with unresolved native adapter ends",
        reads=(SourceRead("Sequencing output", "unassigned",
                          "Transcript-derived insert from the sheared cDNA", "include"),),
        after_html='<p>The study reports barcoded adapters. Barcode side, width and read '
                   'assignment remain open.</p>',
    )
    return "\n".join([
        head(protocol.TITLE),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>Ovation RNA-Seq System &mdash; whole-transcriptome cDNA</h1>',
        info(protocol.SOURCE),
        '<p>The three preparations in the shearing comparison share cDNA made from one 50-ng '
        'mouse testis RNA aliquot. The route follows the sheared Illumina library with selected handoffs inferred from the 2009 '
        'Ovation guide. <a href="#sequencing-readout">Sequencing readout</a></p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>How the library is built</h2>',
        workflow_panel(route, caption="Total RNA to the selected sheared sequencing library"),
        readout.render(graph),
        '<details><summary>Adapter contact and preparation comparisons</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '<p><a href="01_ovation-rna-seq-v2.html">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
