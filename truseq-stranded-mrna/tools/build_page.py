#!/usr/bin/env python3
"""Build the retained-poly(A) TruSeq workflow and conditional readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "truseq-stranded-mrna.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.SEQUENCING_ENDING),
        panel(M.final_rows(), caption=M.FINAL_CAPTION),
        info(M.SEQUENCING_UNAVAILABLE),
        '<h2>From bead-enriched RNA to a strand-specific cDNA library</h2>',
        info("The retained RNA after two poly(A) captures is fragmented and copied. "
             "dUTP marks the second strand and suppresses its amplification. "
             "The reference adapters carry the indexes at ligation, before selective PCR."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("first_polya_capture", "rna"),
            ("marked", "selected"),
            ("adapted", "clean_cdna_clean"),
            ("amplified", "pcr_input"),
        )),
        '<details><summary>HS handling, CD adapter choice and strand-marking scope</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
