#!/usr/bin/env python3
"""Build Flex sequencing readouts and the retained sample workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import flex as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import (
    duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel,
)
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "flex.html"


def render() -> str:
    graph = M.protocol_graph()
    readouts = []
    references = []
    for heading, library, _, caption, intro in M.FINAL_LIBRARIES:
        plan, = (plan for plan in graph.sequencing.values() if plan.library == library)
        readouts.extend((
            f'<h3>{heading}</h3>',
            sp.read_content_table(library, plan.primers, plan.read_lengths, plan.read_uses,
                                  plan.acquired_roles, read_length_basis=plan.read_length_basis),
            panel(duplex_rows(library, label=library.name), cls="long", caption=caption),
            info(plan.limitation),
        ))
        references.append(sp.section(
            library, plan.primers, heading=heading, intro=intro, required_roles=plan.required_roles,
            show_read_content=False, read_length_basis=plan.read_length_basis))
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 carries the 16-base GEM barcode and 12-base UMI in both '
        'libraries. Gene-expression Read 2S identifies the ligated probe '
        'pair from fixed RNA. Protein-expression Read 2N identifies the '
        'antibody feature and its multiplex barcode. Both libraries use '
        'paired 10-base sample-index reads.</p>',
        *readouts,
        '<h2>From fixed cells to the gene-expression library</h2>',
        '<p>RNA brings adjacent probe halves together for nick sealing '
        'inside the GEM. Antibody oligos acquire a separate multiplexing '
        'barcode in that same compartment. Both reporter classes receive '
        'the GEM barcode and UMI and are preamplified together. Separate '
        'TS and TN index PCRs finish the two libraries.</p>',
        '<p>The vendor prints both final library layouts. 10x does not print the '
        'commercial whole-transcriptome probe orders, the Pre-Amp or Dual Index TS/TN '
        'primer sequences, or the chemistry that attaches the antibody multiplexing '
        'barcode. The drawn primers are inferred from the printed library constants '
        'and standard Illumina index-primer architecture.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "flex_pcr_product", stop_steps={"fix"},
            omit_unchanged={"wash_unbound", "filter_sample", "preamp_cleanup_step"}),
            caption="Fixed, antibody-labeled cells through reporter recovery and TS index PCR"),
        '<details><summary>Antibody barcode attachment in the GEM</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "protein_barcoded", stop_steps={"partition"}),
            caption="The antibody reporter acquires the multiplex label and droplet identifiers"),
        '</details>',
        '<details><summary>Protein-expression library from the shared reporter mixture</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "flex_protein_pcr_product", stop_steps={"recover_gems"},
            omit_unchanged={"preamp_cleanup_step"}),
            caption="Recovered gene and protein reporters through shared preamplification and TN index PCR"),
        '</details>',
        '<details><summary>Complete preparation, branch inputs and other materials</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '</details>',
        '<details><summary>Oligo orders, primer sites and source scope</summary>',
        info(M.CAVEAT),
        AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(M.oligos()), '</seq>', *references,
        HandoffSection(), '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
