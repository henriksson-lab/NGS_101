#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, assemble_page, sequencing_limitation

M = chem.SPEC
OUT = HERE.parent / "chil-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    library = plan.library
    unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Standard single-target ChIL uses a 51-cycle genomic read from the '
        'probe-derived end. Ad2 installs an eight-base sample-index region, '
        'with acquisition unassigned for this route. The N11 tract comes '
        'from the random RT primer and carries no molecule identifier.</p>',
        sp.read_content_table(library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, unassigned_roles=plan.unassigned_roles,
                              read_length_basis=plan.read_length_basis),
        panel(duplex_rows(library, label="representative single-target ChIL library",
                          unpaired=unpaired), cls="long", caption=M.FINAL_CAPTION),
        sequencing_limitation(plan),
        AnnotationSlot.INTRO, AnnotationSlot.SEQUENCING,
        '<h2>From the antibody-directed probe to the genomic read</h2>',
        '<p>The probe’s integration near the antibody-bound target provides '
        'the template for T7 transcription after fill-in. Reverse '
        'transcription copies the resulting RNA, and indexed PCR and size '
        'selection complete the library.</p>',
        AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tagged", "chromatin"), ("rna", "tagged"), ("library_cdna", "rna_purified"),
            ("library_library", "ad2_duplex"), ("egel_selected_fraction", "preselection_stock"),
        )),
        '<details><summary>Oligo orders, conditional primer contacts and source scope</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(library, plan.primers, required_roles=plan.required_roles,
                   read_lengths=plan.read_lengths, unassigned_roles=plan.unassigned_roles,
                   show_read_content=False),
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, HandoffSection(),
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
