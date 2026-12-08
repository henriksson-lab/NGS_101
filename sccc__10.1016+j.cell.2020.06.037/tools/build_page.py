#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import Scene, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations

OUT = HERE.parent / "sccc.html"


def render() -> str:
    graph = chem.protocol_graph()
    graph.require_publishable()
    junction = graph.materials["junction_library"].state
    expression = graph.materials["expression_library"].state
    endpoint = Scene()
    endpoint.strand("junction order", junction.segments,
                    label="Regional insertion-junction library")
    expression_view = Scene()
    expression_view.strand("expression order", expression.segments,
                           label="Regional 10x expression library")
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout for the insertion junction</h2>',
        '<p>Read 1 identifies the cell and transcript molecule through the 10x '
        'cell barcode and UMI. Read 2 starts with <code>GGTTAA</code> and maps '
        'to one genomic flank to locate the insertion. The shared cell barcode '
        'links that position to a separately sequenced expression profile. '
        'Index 1 identifies the sample. Index 2 reads a terminal-repeat sequence '
        'used to check circularization.</p>',
        sp.read_spec_table(chem.READ_SPECS),
        panel(endpoint.rows(), cls="long",
              caption="Regional insertion-junction roles. Exact occupied primer sites, "
                      "full physical order and cycle counts remain open."),
        info('This readout applies to the reported NextSeq 500 junction library. '
             'The expression library uses a separate run and is described below.'),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<h2>From the barcoded cDNA to the retained junction library</h2>',
        '<p>The junction aliquot of the recovered droplet cDNA carries both the '
        'cell identifiers and the insertion flank. Enrichment PCR marks the '
        'amplicon for capture. Circularization brings the identifier and junction '
        'regions closer along the same molecule. Shearing and biotin capture '
        'retain junction-bearing fragments, and the custom adapter supplies '
        'the sample index before final PCR.</p>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("junction_amplicon", "junction_branch"),
            ("clean_circle", "junction_enrich_eluate"),
            ("captured_junction", "clean_circle"),
            ("repaired_junction", "captured_junction"),
            ("adapter_tagged_junction", "end_repair_rsb_retained"),
            ("junction_library", "adapter_tagged_junction"),
        )),
        '<details><summary>Separate gene-expression library and readout</summary>',
        info(graph.sequencing["expression_library"].limitation),
        panel(expression_view.rows(), cls="long",
              caption="Source-bounded expression endpoint. Its cell barcode allows "
                      "comparison with the junction readout."),
        '</details>',
        '<details><summary>Junction oligo orders, primer contacts and source evidence</summary>',
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        info(chem.CAVEAT), info(chem.SEQUENCING_UNAVAILABLE), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
