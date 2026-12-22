#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "dart-seq.html"


def render():
    graph = chem.protocol_graph()
    return assemble_page(graph, (
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<p>The original human-cell assay uses C-to-U marks near methylated adenosines in '
        'endogenous RNA. The directional library preserves the strand information '
        'needed to locate those marks.</p>',
        '<h2>How the directional library records RNA marks</h2>',
        '<p>The diagram starts with the study’s marked total RNA. The inferred kit '
        'route copies RNA to first-strand cDNA, marks the second strand with dUTP, '
        'and ligates the two hairpin adaptors. After USER opening, reciprocal PCR '
        'extends the arms and adds both outer ends while retaining strand direction.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True, first_view=(
            ("first_cdna", "directional_kit_input"), ("directional_cdna", "first_cdna"),
            ("ligated_cdna", "kit_recovered_cdna"), ("opened_cdna", "ligated_cdna"),
            ("index_first_copy", "pcr_strand"), ("kit_indexed", "index_first_copy"),
            ("library", "kit_indexed"),
        )),
        SequencingReadout(
            "loaded_library",
            note="The 2019 supplementary protocol describes the typical single 50-base HiSeq "
                 "4000 read. The analysis reverse-complements it before identifying C-to-U sites.",
            caption=chem.FINAL_CAPTION,
            reads=(
                SourceRead("Read 1", chem.READ_LENGTHS["Read 1"],
                           "Directional cDNA sequence", "include"),
                SourceRead("Index 1 (i7)", None,
                           f"GSM4024125 barcode {chem.SAMPLE_INDEX} (6 bases)", "demultiplex"),
            ),
        ).render(graph),
        '<details><summary>Vendor comparison and primer evidence</summary>',
        f'<p>{chem.CAVEAT}</p>',
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING,
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
