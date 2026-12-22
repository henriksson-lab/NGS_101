#!/usr/bin/env python3
"""Build the soluble-fragment CUT&RUN protocol page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import cut_run as S
from chemdraw import (protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, render_annotations

OUT = HERE.parent / "cut-run.html"


def render() -> str:
    graph = S.protocol_graph().require_publishable()
    return "\n".join([
        head(S.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{S.TITLE}</h1>', info(S.SOURCE),
        f'<p><a href="{S.NOTES}">Research notes</a> · <a href="#sequencing-readout">Readout</a></p>',
        '<h2>From released chromatin fragments to the soluble-fraction library</h2>',
        info(S.SUMMARY),
        '<p>The deposited total-DNA record describes collecting supernatant. Appendix 2 describes '
        'whole-reaction extraction for that branch. The route below follows Appendix 2’s soluble '
        'yeast preparation.</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        workflow_panel(workflow_from_protocol_graph(
            graph, "submitted_cut_run_library", stop_steps=frozenset({"resuspend_dna"}),
            omit_unchanged=frozenset({"recover_ligation_precursor"})),
            caption="From recovered supernatant DNA to the soluble-fraction library"),
        '<details><summary>Full soluble-fraction preparation and other outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        SequencingReadout("submitted_cut_run_library",
            note="The inferred adapter intervals use features common to both cited library families. "
                 "The Read 2 suffix is shared with Read 1, so it alone cannot place the full Read 2 oligo.",
            caption=S.FINAL_CAPTION,
            reads=(SourceRead("Read 1", S.PAIRED_READ_CYCLES, "Released DNA from one fragment end.", "include"),
                   SourceRead("Read 2", S.PAIRED_READ_CYCLES, "Released DNA from the opposite fragment end.", "include"))).render(graph),
        '<details><summary>Extraction variants and acquisition comparisons</summary>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
