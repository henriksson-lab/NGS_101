#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "codec.html"


def render():
    graph = M.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    return assemble_page(graph, (
        head(M.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        info(M.SOURCE),
        '<p>CODEC links copies of both original strands so one read pair can report '
        'both sides of a genomic duplex.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles),
        f'<p>{M.SEQUENCING_ENDING} The illustrated three-base UMIs and 18-base '
        'inline sample indexes come from representative adapter set 1. Its use '
        'in the SPM run remains unassigned.</p>',
        panel(duplex_rows(plan.library, label="Linked-duplex reference",
                          unpaired=tuple(part.name + "'" for part in plan.library
                                         if part.is_role_token())),
              cls="long",
              caption="Read 1 and Read 2 start near the bridge and run outward to opposite "
                      "original-strand copies. The full linked strand remains unresolved."),
        '<h2>How both original strands enter one cluster</h2>',
        '<p>Commercial end preparation supplies the two dA ends. The adapter '
        'quadruplex attaches its two arms to opposite genomic ends. '
        'Strand displacement links the two original complements in one molecule '
        'before library PCR.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("end_prepped", "sheared"),
            ("adapted", "repaired"),
            ("linked", "adapted"),
            ("amplified", "linked_clean"),
        )),
        '<details><summary>Adapter-set oligos, primer contacts and other preparation variants</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        f'<p>{M.CAVEAT}</p><seq>',
        *oligo_rows(M.oligos()),
        '</seq>',
        sp.section(plan.library, plan.primers,
                   required_roles=plan.acquired_roles, read_lengths=plan.read_lengths,
                   read_uses=plan.read_uses, show_read_content=False),
        '</details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
