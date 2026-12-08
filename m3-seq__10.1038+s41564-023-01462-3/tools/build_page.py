#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import m3_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info

OUT = HERE.parent / "m3-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    barcoding = workflow_from_protocol_graph(graph, "dual_barcoded_cdna")
    finish = workflow_from_protocol_graph(
        graph, "library_pcr_product", stop_steps=frozenset({"spri_after_depletion"}),
        omit_unchanged=frozenset({"spri_after_final_rt"}),
    )
    return "\n".join([
        head(M.TITLE),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>M3-seq &mdash; single-cell RNA indexing</h1>',
        info(M.SOURCE + ' The selected example follows endogenous transcripts from '
             'laboratory <i>E. coli</i> MG1655.'),
        '<h2>Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              acquired_roles=plan.acquired_roles),
        sp.diagram(plan.library, plan.primers,
                   caption="INFERRED — representative native-library structure and primer sites"),
        '<p>The reported NovaSeq reads put the UMI and plate barcode in Read 1, '
        'the droplet barcode in Index 2, the sample index in Index 1 and '
        'the transcript insert in Read 2. The plate and droplet barcodes '
        'together identify the cell.</p>',
        '<h2>How the reads acquire their identifiers</h2>',
        '<p>Reverse transcription adds the plate barcode and UMI. The printed '
        'bridge pairs with both the bead arm and the retained Read 1 handle, '
        'placing the bead barcode at the nick that ligation seals.</p>',
        workflow_panel(barcoding, caption="Cellular RNA to dual-barcoded first strand"),
        '<p>The full preparation copies and fragments the cDNA, transcribes a '
        'barcoded RNA library, then depletes rRNA from that library. The '
        'retained full-length class is copied back into DNA before sample '
        'indexing. The final PCR view shows the contact on that inferred '
        'single-strand class.</p>',
        workflow_panel(finish, caption="Recovered RNA library to the indexed cDNA product"),
        '<details><summary>Full library preparation and other outcomes</summary>',
        protocol_graph_panels(graph),
        '</details>',
        '<details><summary>Source oligos and compatible primer sites</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(plan.library, plan.primers, heading="Compatible sequencing primer sites",
                   required_roles=plan.acquired_roles, show_read_content=False),
        f'<p><a href="{M.NOTES}">Research notes</a></p>',
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
