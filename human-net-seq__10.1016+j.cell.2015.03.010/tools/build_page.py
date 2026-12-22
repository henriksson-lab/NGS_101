#!/usr/bin/env python3
"""Build the retained linker-bearing human NET-seq workflow and readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import human_net_seq as M
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "human-net-seq.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    terminal, = graph.sequencing
    plan = graph.sequencing[terminal]
    readout = SequencingReadout(
        terminal, caption=M.FINAL_CAPTION,
        note="The published oLSC006 primer first reads the six-base molecular barcode, "
             "then cDNA from the nascent RNA 3′ end. The first aligned base reports the "
             "polymerase position. The analysis uses the barcode and mapped position to identify PCR duplicates.",
        reads=(SourceRead("Read 1", plan.read_lengths["Read 1"],
                          "Six-base molecular barcode, then nascent-RNA-end cDNA",
                          "extract_then_include"),),
    ).render(graph)
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From the native RNA 3′ end to the selected library</h2>',
        info(M.SUMMARY),
        info("Depletion probes bind complementary mature RNA-derived circles. Streptavidin "
             "captures probe-bound circles while the supernatant supplies PCR."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("selected_rna", "nascent_rna"),
            ("cdna", "selected_rna"),
            ("circle", "selected"),
            ("depletion_supernatant", "circle_aliquot"),
            ("final_library_stock", "depleted"),
        )),
        readout,
        '<details><summary>Original modified linker and RT primer orders</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details>',
        '<details><summary>Table S1 depletion probe orders</summary>',
        '<p>Table S1 lists twenty HPLC-purified probes with 5′ biotin-TEG. The Methods describes '
        'nineteen targeted mature RNAs. <a href="' + M.DEPLETION_SOURCE + '">Original Table S1</a></p>',
        '<seq>', *oligo_rows(f"{target} (5′→3′): /5Biotin-TEG/{sequence}"
                            for target, sequence in M.DEPLETION_OLIGOS), '</seq></details>',
        '<details><summary>PCR primer provenance and read filtering</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW,
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
