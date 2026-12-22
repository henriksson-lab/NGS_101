#!/usr/bin/env python3
"""Build the NAI-N3 icSHAPE workflow and sequencing readout."""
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

OUT = HERE.parent / "icshape.html"


def render() -> str:
    graph = chem.protocol_graph()
    return assemble_page(graph, (
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<p>The NAI-N3 branch reads where reverse transcription stops on chemically marked RNA.</p>',
        f'<p><a href="{chem.NOTES}">Research notes</a> · <a href="#sequencing-readout">Readout</a></p>',
        '<h2>From the RNA adduct to the sequencing library</h2>',
        '<p>The activated adapter ligates the repaired RNA end. The RT primer contributes the '
        'inline identifiers before streptavidin captures the biotin-tagged RNA–cDNA hybrids. '
        'RNA digestion and elution recover cDNA, whose 5′ phosphate enables circularization.</p>',
        '<p>The inferred P5 founding copy crosses the circle closure and stops at a C18 linker. '
        'P3 binds the copied adapter-side tract. Reciprocal amplification gives the full P5 and '
        'P3 ends retained by gel selection.</p>',
        AnnotationSlot.INTRO,
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("final_column_out", "repair_out"),),
        ),
        SequencingReadout("retained_library_stock",
            note="The inferred ACCT example carries the UMI as NNNN and NNHHH in Read 1. "
                 "The four-base sample barcode sits between them.",
            caption=chem.FINAL_CAPTION,
            reads=(SourceRead("Read 1", "75 (recommended)",
                "UMI positions 1–4, sample barcode ACCT at positions 5–8, UMI positions 9–13, "
                "then the RNA-derived sequence beginning at the RT stop.",
                "extract_then_include"),),
            after_html="<p>The protocol’s linked DMSO example reads GGTT in the same positions, "
                       "the reverse complement of AACC in the printed RT primer. The displayed "
                       "NAI-N3 branch uses the ACCT in-vivo example reported in Step 70.</p>"),
        '<details><summary>Circle contacts, branch limits and complete oligo orders</summary>',
        info(chem.CAVEAT), AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(chem.oligos()), '</seq>', '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
