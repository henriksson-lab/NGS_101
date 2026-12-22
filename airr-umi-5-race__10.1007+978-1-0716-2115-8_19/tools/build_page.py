#!/usr/bin/env python3
"""Build the AIRR-seq molecular workflow and readout."""
import sys
from pathlib import Path

H = Path(__file__).resolve().parent
sys.path[:0] = [str(H), str(H.parents[1] / "lib")]

import airr_umi as M
from chemdraw import workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, WorkflowSection, assemble_page

OUT = H.parent / "airr-umi-5-race.html"


def render(protocol=M) -> str:
    graph = protocol.protocol_graph()
    reads = (
        SourceRead("Read 1", "300 (recommended)", "Constant region into the rearranged variable region", "include"),
        SourceRead("Index 1 (i7)", "8-nt identifier", "D703 sample index in the chapter’s example", "demultiplex"),
        SourceRead("Index 2 (i5)", "8-nt identifier", "D501 sample index in the MiSeq example", "demultiplex"),
        SourceRead("Read 2", "300 (recommended)", "12-base UMI, seven-base linker/template-switch interval, then leader and V region", "extract_then_include"),
    )
    return assemble_page(graph, [
        head(protocol.TITLE), '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{protocol.TITLE}</h1>',
        '<p>Assign a molecule identifier to human B-cell receptor cDNA and '
        'sequence its rearranged variable region.</p>',
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>Retained molecular route</h2>',
        workflow_panel(protocol.workflow(graph), cls="long"),
        SequencingReadout(
            "library", caption=protocol.FINAL_CAPTION, reads=reads,
            note="MiSeq Reagent Kit v3. The chapter’s example reports D703 and D501 with the seven-base Read 2 interval shown below.",
            after_html=("<p>Read 2 reports <code>" + protocol.READ2_LINKER_EXAMPLE + "</code> after the UMI. "
                        "The diagram shows its inferred complementary tract. The chapter does not separate the linker and template-switch contributions.</p>"),
        ).render(graph),
        AnnotationSlot.SEQUENCING,
        '<details><summary>Full reverse transcription, chain-specific PCR and size selection</summary>',
        WorkflowSection("Complete molecular preparation"),
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<details><summary>Source chapter and index assignments</summary>',
        info(protocol.SOURCE),
        f'<p><a href="{protocol.VENDOR_OVERVIEW}">Takara kit overview</a> · '
        f'<a href="{protocol.ILLUMINA_HT}">Illumina TruSeq HT adapter reference</a></p>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{protocol.NOTES}">Research notes</a></p>',
        '</div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
