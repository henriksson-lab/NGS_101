#!/usr/bin/env python3
"""Build a sequencing-first view of original amplification-free PBAT."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import pbat as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import Construct, MolecularState, Workflow, duplex_rows, panel, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "pbat.html"


def retained_route(graph):
    states = graph.materials
    converted = states["converted_ssdna"]
    workflow = Workflow(MolecularState(converted.label, tuple(converted.state)), track_graph=False)
    for key, action, note in (
        ("first_extension_product", "Copy converted DNA with the biotinylated N4 primer",
         "The first copy adds one sequencing handle."),
        ("bead_bound_first_strand", "Capture the first copy and release its parental strand",
         "Alkaline denaturation removes the converted parent after biotin capture."),
        ("completed_second", "Prime and complete the second strand",
         "Second N4 priming adds the opposite handle, followed by Bst completion."),
    ):
        material = states[key]
        rows = (duplex_rows(material.state, label=material.label)
                if isinstance(material.state, Construct) else material.state.rows())
        workflow.react(action, rows, name=material.label, note=note)
    workflow.react("Anneal Primer-3 to the second strand",
                   graph.steps["primer3_extension"].geometry.rows(),
                   name="Primer-3 site on a representative molecule")
    workflow.react("Complete the P5-bearing duplex",
                   duplex_rows(states["pbat_library"].state, label="Primer-3 extension product"),
                   name="Completed duplex without library PCR")
    workflow.react("Select the library-sized duplexes",
                   duplex_rows(states["selected_library"].state, label="Retained library"),
                   name="Size-selected sequencing library",
                   note="The duplex is transferred and residual single strands are digested before selection.")
    return workflow_panel(workflow, cls="long")


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["sequencing_stock"]
    library = plan.library
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The single-end read usually comes from the G-poor complement of the '
        'bisulfite-treated strand. An original unmodified C becomes U and its '
        'complement reports A, while a bisulfite-protected C reports G. The study '
        'also observed occasional C-poor reads from the opposite strand.</p>',
        '<p>Table 1 reports 121-base reads for mouse astrocytes and 101-base reads '
        'for mouse neurons. The original library has no sample index.</p>',
        panel(duplex_rows(library, label="amplification-free library"), cls="long",
              caption=M.FINAL_CAPTION),
        '<p>The modeled read enters through the first N4 tract and can reach '
        'the opposite handle on a short insert.</p>',
        '<h2>From converted single strands to two sequencing handles</h2>',
        retained_route(graph),
        '<details><summary>Mate assignment and acquisition settings</summary>',
        sp.read_spec_table((
            sp.read_spec("Read 1", "121 (mouse astrocytes), 101 (mouse neurons)",
                         "Generally G-poor genomic sequence complementary to the converted DNA", "include"),
        ), "Table 1 reports single-end reads on GAIIx for astrocytes and "
           "HiSeq 2000 for neurons. The original library has no sample index."),
        '</details>',
        '<details><summary>Full first-strand recovery, handle addition and size selection</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '</details>',
        '<details><summary>Other published reads, primer sites and oligo orders</summary>',
        info(M.CAVEAT),
        '<p>The source’s other Table 1 dataset uses GAIIx with 116-base single reads. '
        'Supplementary Figure S3 presents a candidate mechanism for opposite-strand reads.</p>',
        sp.section(library, plan.primers, required_roles=plan.required_roles, show_read_content=False),
        '<seq>', *oligo_rows(M.oligos()), '</seq>', '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
