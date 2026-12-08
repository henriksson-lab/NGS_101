#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import taps as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "taps.html"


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
        '<p>Two 80-base mates read the converted genomic insert from opposite '
        'ends on the NextSeq 500. Original 5mC and 5hmC both read as T, while '
        'unmodified C reads as C. The displayed i7 position is a candidate '
        'library feature. Its acquisition and sequence remain unassigned.</p>',
        sp.read_content_table(library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, unassigned_roles=plan.unassigned_roles,
                              read_length_basis=plan.read_length_basis),
        panel(duplex_rows(library, label="whole-genome TAPS library", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        AnnotationSlot.INTRO, AnnotationSlot.SEQUENCING,
        '<h2>From the adapted fragment to the TAPS readout</h2>',
        '<p>Ligation attaches the printed adapter before two oxidation rounds. '
        'Reduction converts 5caC to DHU. The PCR copies read through DHU to '
        'encode the modified positions as T. The low-input and cell-free '
        'libraries use one oxidation round.</p>',
        AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("ligated_library", "sized"),
            ("oxidation_1_product", "ligated_clean"),
            ("oxidation_2_product", "oxidation_1_purified"),
            ("converted_library", "oxidation_2_purified"),
            ("amplified", "taps_paired_copy"),
        )),
        '<details><summary>Primer placement, candidate indexed ends and source scope</summary>',
        sp.section(library, plan.primers, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False),
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, HandoffSection(),
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
