#!/usr/bin/env python3
"""Build the TT-seq chemistry page and its conditional read layout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import tt_seq as S
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "tt-seq.html"


def render() -> str:
    graph = S.protocol_graph().require_publishable()
    plan, = graph.sequencing.values()
    reads = (
        sp.read_spec("Read 1", plan.read_lengths["Read 1"], "Captured RNA, converted to cDNA", "include"),
        sp.read_spec("Index 1 (i7)", plan.read_lengths["Index 1 (i7)"], "Sample barcode", "demultiplex"),
        sp.read_spec("Read 2", plan.read_lengths["Read 2"], "Opposite end of the cDNA fragment", "include"),
    )
    return "\n".join([
        head(S.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{S.TITLE}</h1>', info(S.SOURCE),
        f'<p class="research-notes"><a href="{S.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(reads),
        sequencing_limitation(plan),
        panel(duplex_rows(S.FINAL_LIBRARY, label="Illumina reference"),
              caption=S.FINAL_CAPTION),
        info("The defining supplement supplies the paired-read and index lengths. The "
             "diagram is an Illumina-compatible reference. The native NuGEN oligos, PCR "
             "contacts and loaded sequencing primer sites remain unassigned."),
        '<h2>From pulse-labelled RNA fragments to strand-specific cDNA</h2>',
        info("A five-minute 4-thiouridine pulse marks newly made RNA. Fragmentation before "
             "selection enriches RNA fragments that carry the pulse label. Biotinylated "
             "fragments bind streptavidin, then DTT releases the retained RNA. The commercial "
             "kit converts it to cDNA. The downstream end and adaptor operations follow "
             "an inferred kit-family model."),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("labelled_rna", "cells"),
            ("biotinylated", "to_fragment"),
            ("eluted", "capture_denatured"),
            ("second_strand_cdna", "dnase_treated"),
            ("selected_cdna", "kit_fragmented_cdna"),
            ("library_amplicons", "indac_pcr_input"),
        )),
        '<details><summary>4sU capture and NuGEN kit-family sources</summary>',
        info(S.CAPTURE_SOURCE), info(S.KIT_SOURCE), info(S.KIT_WORKFLOW), '</details>',
        '<details><summary>Illumina reference primer sites</summary>',
        sp.section(plan.library, plan.primers, heading="Conditional sequencing primer sites",
                   required_roles=plan.required_roles, show_read_content=False),
        '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
