#!/usr/bin/env python3
"""Build original SPRITE readout and connected DNA library workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import sprite_protocol as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "sprite.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    library = plan.library
    unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>In the DNA branch, fragments in one immobilized chromatin complex '
        'acquire a shared five-part tag while remaining separate molecules.</p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 starts with the DPM tag and continues into genomic DNA. '
        'Read 2 reads the remaining split-pool tags from the opposite end. '
        'Together the five tags identify the spatial cluster. The printed primer example '
        'contains a sample-index sequence. Index acquisition for the selected run remains open.</p>',
        sp.read_spec_table(M.READ_SPECS, plan.limitation),
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        AnnotationSlot.INTRO,
        '<h2>From the intact complex to the tagged DNA library</h2>',
        '<p>The DNA ends acquire DPM first. Four more ligations add Odd, Even, '
        'Odd and Terminal tags in successive wells. Crosslink reversal releases '
        'the tagged fragments, and PCR adds the sequencing arms.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("repaired_complex", "blunted_complex"), ("dpm_tagged", "repaired_complex"),
            ("odd_1_tagged", "dpm_remaining"), ("even_tagged", "odd_1_washed"),
            ("odd_2_tagged", "even_washed"), ("terminal_tagged", "odd_2_washed"),
            ("released_tagged_dna", "terminal_washed"), ("amplified_library", "purified_tagged_dna"),
        )),
        '<details><summary>Oligo orders and sequencing-primer placement</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False, unassigned_roles=plan.unassigned_roles),
        info(M.SEQUENCING_UNAVAILABLE), info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, HandoffSection(),
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
