#!/usr/bin/env python3
"""Build a retained-RNA TimeLapse-seq workflow and its source-qualified readout."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import SequencingReadout, assemble_page

OUT = HERE.parent / "timelapse-seq.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From the K562 pulse label to a sequenced conversion signal</h2>',
        info(M.SUMMARY),
        info("The K562 Methods and Supplementary Note report 100 µM for the four-hour "
             "pulse, while the Supplementary Protocol prints 100 mM. The experimental "
             "readout follows the Methods account."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("labelled_rna", "cells"),
            ("recoded_rna", "isolated_rna"),
            ("reduced_rna", "cleaned_recoded_rna"),
            ("indexed_cdna", "conditioned_kit_input"),
            ("sequencing_handoff", "indexed_clean2"),
        )),
        SequencingReadout('sequencing_handoff', caption=M.FINAL_CAPTION,
                          note=M.SEQUENCING_ENDING,
                          after_html=info("Apparent T-to-C substitutions report the recoded pulse label. "
                                          "Both labelled and unlabelled RNA can enter the library.")).render(graph),
        '<details><summary>Published pulse discrepancy, SMARTer kit and separate methods</summary>',
        info(M.CAVEAT), '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
