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
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "easysci.html"


def render() -> str:
    graph = M.protocol_graph()
    library = graph.materials["library_library"].state
    unpaired = tuple(part.name + "'" for part in library if part.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The NovaSeq RNA recipe uses 100/10/10/100 cycles. In the inferred '
        'layout, Read 1 passes through the 8-base UMI, RT-well barcode and '
        'priming region before cDNA. Read 2 enters cDNA from its other end. '
        'Index 1 supplies the PCR-well barcode and Index 2 the ligation-well barcode.</p>',
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        panel(duplex_rows(library, label="representative indexed RNA library", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        AnnotationSlot.INTRO, AnnotationSlot.SEQUENCING,
        '<h2>From barcoded reverse transcription to the three-well identifier</h2>',
        '<p>Both short-dT and random-hexamer RT primers carry a UMI and '
        'RT-well barcode. After the nuclei are redistributed, splinted '
        'ligation adds the second barcode. Tagmentation and PCR add the '
        'indexed opposite end.</p>',
        AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("first_index_cdna", "rt_well_nuclei"),
            ("two_round_nuclei", "redistributed_nuclei"),
            ("double_stranded_cdna", "two_round_nuclei"),
            ("tagmented_cdna", "purified_cdna"),
            ("indexed_well", "filled_cdna"),
        )),
        '<details><summary>Oligo orders, source scope and FASTQ naming</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        info(M.SEQUENCING_INTRO), info(M.SEQUENCING_UNAVAILABLE), info(M.CAVEAT),
        AnnotationSlot.AFTER_WORKFLOW, HandoffSection(),
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
