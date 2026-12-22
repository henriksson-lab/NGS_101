#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import long_read_chia_pet as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations, sequencing_limitation

OUT = HERE.parent / "long-read-chia-pet.html"


def render() -> str:
    graph = M.protocol_graph()
    graph.require_publishable()
    plan, = graph.sequencing.values()
    rows = duplex_rows(
        plan.library, label="sequencing library",
        unpaired=tuple(part.name + "'" for part in plan.library if part.is_role_token()),
    )
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The reported 150- or 250-base mates enter opposite genomic tags. '
        'The internal bridge identifies a linker-bearing insert, and alignment '
        'of the genomic tags locates the contact. The 8-base Nextera index pair '
        'used for each library and the index-read cycles are not reported by Li et al.</p>',
        sp.read_spec_table(M.READ_SPECS, sp.PARTIAL_GEOMETRY_NOTE),
        panel(rows, cls="long", caption=M.FINAL_CAPTION),
        sequencing_limitation(plan),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<h2>From the protein-associated chromatin ends to the retained library</h2>',
        '<p>The biotinylated bridge ligates to dA-tailed chromatin ends. '
        'Crosslink reversal releases the DNA before Tn5 tagmentation. '
        'Streptavidin then retains fragments that still carry the bridge. '
        'PCR adds the outer indexes, and the pooled products are size-selected. '
        'The internal bridge sequence persists in the copies, while the biotin '
        'used for capture stays on the original linker.</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("bridge_contact", "enriched_chromatin"),
            ("released", "chip_combined_eluate"),
            ("tagmented_contact", "recovered_contact_dna"),
            ("captured_contact", "tagment_capture_input"),
            ("sequencing_library", "pcr_beads"),
            ("selected_library", "cleaned_library"),
        )),
        '<details><summary>Conditional Nextera primer contacts and source scope</summary>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False),
        info(M.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
