#!/usr/bin/env python3
"""Build the retained linker-bearing human NET-seq workflow and readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import human_net_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "human-net-seq.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    terminal, = graph.sequencing
    plan = graph.sequencing[terminal]
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS,
                           "Selected NextSeq 500 single-read 75-cycle run. The same Methods "
                           "also describe a HiSeq 2000 single-read 50-cycle run."),
        panel(duplex_rows(library, label="2015 human NET-seq library", unpaired=unpaired),
              caption=M.FINAL_CAPTION),
        info("After removing the six-base molecular barcode, the first aligned base reports "
             "the nascent RNA 3′ end. The analysis uses the barcode and mapped position "
             "together to identify PCR duplicates. Index acquisition remains unassigned."),
        '<h2>From the native RNA 3′ end to the selected library</h2>',
        info(M.SUMMARY),
        info("The 2015 depletion step targets mature RNA-derived circles. The exact Table S1 "
             "probe orders remain open. The 2016 successor probe set is a separate comparison."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("selected_rna", "nascent_rna"),
            ("cdna", "selected_rna"),
            ("circle", "selected"),
            ("depletion_supernatant", "circle_aliquot"),
            ("selected_library", "depleted"),
        )),
        '<details><summary>Full oligo orders and custom primer placement</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False, intro=M.SEQUENCING_INTRO),
        '</details>',
        '<details><summary>2015 depletion scope, primer provenance and read filtering</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW,
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
