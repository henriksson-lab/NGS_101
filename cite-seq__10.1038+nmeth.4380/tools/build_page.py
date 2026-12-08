#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import cite_seq as model
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_views import PrimerBindingSection, assemble_page
from seqprimers import diagram, read_spec_table

OUT = HERE.parent / "cite-seq.html"


def render():
    graph = model.protocol_graph()
    tags = graph.sequencing["adt_sequencing_stock"]
    transcripts = graph.sequencing["gex_library"]
    return assemble_page(graph, [
        head(model.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{model.TITLE}</h1>', info(model.SOURCE),
        f'<p class="research-notes"><a href="{model.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        '<p>The original 10x 3′ v2 cord-blood experiment uses separate antibody-tag and '
        'transcript libraries. Read 1 records the cell barcode and UMI in both libraries. '
        'Read 2 identifies the antibody or sequences the transcript.</p>',
        '<h3>Antibody-derived tags</h3>',
        read_spec_table(model.READ_SPECS["Final antibody-derived-tag library"],
                        'Read file roles from the HiSeq 2500 deposit.'),
        diagram(tags.library, tags.primers,
                caption="INFERRED — the RPI1 example with a compatible Read 1 site"),
        '<h3>Transcripts</h3>',
        read_spec_table(model.READ_SPECS["Final transcript library"],
                        'Read file roles from the HiSeq 2500 deposit.'),
        diagram(transcripts.library, transcripts.primers, caption="Delegated 10x v2 library reference"),
        info('Instrument cycles and separate index acquisition remain open for both libraries. '
             'The original ADT Read 2 primer and its footprint remain unassigned. '
             'The authors’ later 10x v2 scheme shows the tag read entering from the opposite '
             f'end to Read 1. <a href="{model.AUTHOR_SCHEME}">Authors’ assay scheme</a> · '
             f'<a href="{model.ADT_GEO}">ADT deposit</a> · '
             f'<a href="{model.RNA_GEO}">Transcript deposit</a>'),
        '<h2>Shared copying and separation of the two libraries</h2>',
        '<p>The same bead supplies identifiers to transcript and antibody-tag copies. The '
        'short antibody-derived fraction goes into its own PCR with PE 1.0 and an RPI primer.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "adt_branch", stop_steps={"partition"}),
            caption="From the occupied droplet to the antibody-tag fraction"),
        workflow_panel(workflow_from_protocol_graph(
            graph, "adt_pcr_product", stop_steps={"adt_stock_view"}),
            caption="Representative ADT strand during the dedicated library PCR"),
        '<details><summary>Transcript library from the bead-bound cDNA</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "gex_library", stop_steps={"split"})),
        '</details>',
        '<details><summary>Full preparation and QC</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '</details>',
        '<details><summary>Antibody tag orders, panel mapping and compatible primer sites</summary>',
        info(model.CAVEAT), '<seq>', *oligo_rows(model.oligos()), '</seq>',
        PrimerBindingSection("adt_sequencing_stock", "Antibody-tag primer site",
                             "Compatible Read 1 site", show_read_content=False),
        PrimerBindingSection("gex_library", "Transcript-library primer sites",
                             "10x v2 guide sites", show_read_content=False),
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
