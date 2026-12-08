#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "butt-seq.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["nextseq_library"]
    unpaired = tuple(segment.name + "'" for segment in plan.library if segment.is_role_token())
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Capture native 3′ ends of chromatin-associated nascent RNA. '
        '<a href="https://doi.org/10.1101/gad.350434.123">Yu and Rosbash (2023)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Biological Read 1 is FASTQ R1. The first index acquisition supplies the eight-base '
        'UMI in FASTQ R2. The second index acquisition carries the i5 sample barcode. '
        'Biological Read 2 is FASTQ R3 and reports the native RNA endpoint. '
        'The biological read lengths remain open.</p>',
        sp.read_content_table(plan.library, chem.SEQ_PRIMERS, plan.read_lengths, plan.read_uses,
                              acquired_roles=plan.acquired_roles,
                              read_length_basis=plan.read_length_basis),
        panel(duplex_rows(plan.library, label="library", unpaired=unpaired), cls="long", caption=chem.FINAL_CAPTION),
        '<p>The article assigns the first biological Read 2 base to the RNA endpoint. '
        'The computed standard primer leaves one fixed T first. The loaded primer remains open.</p>',
        '<h2>Retained molecular route</h2>',
        '<p>The first TGIRT switch copies the native RNA 3′ end and introduces the UMI. '
        'The second switch adds the opposite primer region. The article and oligo workbook give '
        'different second-starter lengths. The walkthrough uses the full-length workbook variant.</p>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(("amplified_library", "nascent_rna"),)),
        '<details><summary>Calculated sequencing primers and Read 2 entry discrepancy</summary>',
        sp.section(plan.library, chem.SEQ_PRIMERS, heading="Sequencing primers",
                   intro=chem.SEQUENCING_INTRO, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   read_length_basis=plan.read_length_basis, show_read_content=False),
        AnnotationSlot.SEQUENCING,
        '</details>',
        '<details><summary>Printed starters, oligo orders and source discrepancies</summary>',
        f'<p>{chem.CAVEAT}</p>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
