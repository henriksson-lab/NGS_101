#!/usr/bin/env python3
"""Build original PRO-seq library chemistry and readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import pro_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "pro-seq.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    plan = graph.sequencing["sequencing_library"]
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS),
        panel(duplex_rows(library, label="library", unpaired=unpaired), caption=M.FINAL_CAPTION),
        info("The original Drosophila PRO-seq supplement reports Genome Analyzer 2 or "
             "HiSeq 2000. Read 1 begins with the complement of the nascent RNA 3′ end. Analysis "
             "reverse-complements the reads before alignment, then uses mapped 3′ ends "
             "to locate polymerase active sites. The i7 region belongs to the later "
             "RPI-n comparator. Historical index acquisition and cycles remain open."),
        '<h2>From the RNA 3′ end to the RP1/TruSeq library</h2>',
        info(M.SUMMARY),
        info("After the first streptavidin recovery, VRA3 ligates to the informative RNA "
             "3′ end. A second capture precedes TAP and PNK processing of the RNA 5′ end. "
             "VRA5 ligation and a third capture precede RP1-primed copying and final indexing."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("labelled", "nascent_rna"),
            ("fragmented_rna", "extracted_runon_rna"),
            ("first_capture", "desalted_rna"),
            ("captured", "first_recovered_rna"),
            ("tap_product", "captured"),
            ("repaired", "recover_tap_retained"),
            ("third_capture", "recover_kinase_retained"),
            ("cdna", "third_capture"),
            ("page_library", "production_cdna"),
        )),
        '<details><summary>Original VRA3, VRA5 and RP1 orders and later RPI-n comparator</summary><seq>',
        *oligo_rows(M.oligos()), '</seq>', info(M.CAVEAT), '</details>',
        '<details><summary>Conditional PCR contacts from the later mammalian protocol</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Historical acquisition limits and read trimming</summary>',
        info(M.SEQUENCING_ENDING),
        sp.unavailable_diagram(library, M.SEQUENCING_UNAVAILABLE), '</details>',
        '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
