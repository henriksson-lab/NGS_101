#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import seqprimers as sp
import telopcr as M
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "telopcr-seq.html"


def render():
    graph = M.protocol_graph()
    graph.require_publishable()
    return "\n".join([
        head("TeloPCR-seq"),
        '<div class="wrap" data-protocol-complete="true"><h1>TeloPCR-seq</h1>',
        '<p class="research-notes"><a href="01_telopcr-seq.html">Research notes</a></p>',
        info('Bennett et al. (2016), <a href="https://doi.org/10.1002/1873-3468.12444">FEBS Letters</a>.'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec("Sequencing output", "variable",
                         "PacBio RS circular consensus reads of the telomere amplicon",
                         "include"),
        ], "Repeated passes traverse the insert through the SMRTbell hairpins. "
           "The sequencing-primer bases and native hairpin junctions remain unassigned."),
        info("The walkthrough starts at the native telomere end after covalent attachment "
             "of the phosphorylated, 3′-blocked single-stranded anchor. The anchor and "
             "subtelomeric primers define the PCR amplicon. The period 250-bp PacBio "
             "checklist supports a conditional A/T contact. Its exact applicability "
             "to the Yale kit revision remains unresolved."),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        '<h2>Library construction</h2>',
        protocol_graph_panels(graph, first_view=(("recover_circles_eluate", "anchored_end"),)),
        '<details><summary>Supporting reaction annotations</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '<details><summary>Oligo orders</summary><seq>',
        *oligo_rows(M.oligos()),
        '</seq></details>',
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '</div>',
    ])


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
