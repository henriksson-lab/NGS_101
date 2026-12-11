#!/usr/bin/env python3
"""Build GAGE-seq branch-specific library and readout views."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import gage_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "gage-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    dna_route = workflow_from_protocol_graph(
        graph, "dna_sequencing_pool",
        omit_unchanged=frozenset({
            "first_pool_precipitation", "second_pool_precipitation", "dna_ligation_cleanup",
            "dna_pre_cleanup", "dna_allocate_preamp_qc", "dna_allocate_fragmentation_tubes",
            "dna_neutralize", "dna_final_cleanup",
        }),
    )
    rna_route = workflow_from_protocol_graph(
        graph, "rna_sequencing_pool", stop_steps=frozenset({"separate"}),
        omit_unchanged=frozenset({
            "wash_tail", "rna_pre_cleanup", "rna_allocate_preamp_qc",
            "rna_allocate_fragmentation_tubes", "rna_neutralize", "rna_final_cleanup",
        }),
    )
    readouts = []
    references = []
    for heading, library, primers, caption, intro in M.FINAL_LIBRARIES:
        plan, = (plan for plan in graph.sequencing.values() if plan.library == library)
        unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
        readouts.extend((
            f'<h3>{heading}</h3>',
            sp.read_spec_table(M.READ_SPECS[heading], M.READ_SPECS_NOTE),
            panel(duplex_rows(library, label=heading, unpaired=unpaired), cls="long", caption=caption),
        ))
        references.append(sp.section(
            plan.library, plan.primers, heading=f'Sequencing primers: {heading}', intro=intro,
            required_roles=plan.required_roles, unassigned_roles=plan.unassigned_roles,
            show_read_content=False,
        ))
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>', *readouts,
        info("The Methods trim 12 bases from chromatin-contact Read 1. This fits an AD-1 barcode "
             "and restriction-end start. The shown Tn5-side start remains conditional."),
        '<h2>From the barcoded analytes to the chromatin-contact library</h2>',
        '<p>The DNA contacts and cDNA remain separate molecules through the two barcode rounds. '
        'Streptavidin then captures the biotinylated cDNA. The genomic supernatant supplies '
        'the contact library, and the bound cDNA enters the RNA-derived library route.</p>',
        workflow_panel(dna_route, caption="Shared preparation and the retained chromatin-contact DNA"),
        '<details><summary>RNA library from the cDNA captured at the streptavidin split</summary>',
        workflow_panel(rna_route, caption="Bead-bound cDNA to the retained RNA-derived library"), '</details>',
        '<details><summary>Complete preparation, amplifications and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Source oligos, primer positions and supporting molecular views</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        AnnotationSlot.AFTER_WORKFLOW, *references, info(M.CAVEAT), '</details>',
        '</main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
