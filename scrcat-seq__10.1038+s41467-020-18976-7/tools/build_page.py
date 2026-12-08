#!/usr/bin/env python3
"""Build the scRCAT-seq readout and retained molecular workflow."""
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
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "scrcat-seq.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    plan = graph.sequencing["sequencing_pool"]
    parts = [head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
             f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
             f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
             '<h2 id="sequencing-readout">Sequencing readout</h2>',
             info("One X Ten PE150 library contains both transcript-end classes. Read 1 identifies "
                  "the end class and carries the UMI and cell barcode on the TES class. "
                  "Read 2 enters the insert from the tagmented end."),
             sequencing_limitation(plan)]
    primer_details = []
    for number, (heading, library, primers, caption, intro) in enumerate(M.FINAL_LIBRARIES, start=1):
        parts.extend((f'<h3 id="sequencing-library-{number}">{heading}</h3>',
                      info(intro), panel(duplex_rows(library, label="library"),
                                         caption="INFERRED — " + caption),
                      sp.read_content_table(library, primers, plan.read_lengths,
                                            plan.read_uses, plan.acquired_roles,
                                            unassigned_roles=plan.unassigned_roles)))
        primer_details.extend((f'<details><summary>{heading} sequencing primer placements</summary>',
                               sp.section(library, primers, required_roles=plan.required_roles,
                                          read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                                          show_read_content=False),
                               '</details>'))
    parts.extend((
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From the two cDNA ends to one sequencing pool</h2>', info(M.SUMMARY),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("switched", "cell"),
            ("size_selected_library", "end_capture_input"),
            ("sequencing_pool", "retained_cell_library"),
        )),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        *primer_details,
        '<details><summary>Smart-seq2 and Nextera XT component provenance</summary>',
        info(M.CAVEAT), '</details>',
        '<details><summary>scRCAT-seq oligo orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details>', '</div>'))
    return "\n".join(parts)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
