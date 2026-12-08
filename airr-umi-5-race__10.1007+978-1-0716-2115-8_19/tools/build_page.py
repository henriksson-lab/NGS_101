#!/usr/bin/env python3
"""Build the AIRR-seq molecular workflow and readout."""
import sys
from pathlib import Path

H = Path(__file__).resolve().parent
sys.path[:0] = [str(H), str(H.parents[1] / "lib")]

import airr_umi as M
import seqprimers as sp
from chemdraw import panel, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page, sequencing_limitation

OUT = H.parent / "airr-umi-5-race.html"


def render(protocol=M) -> str:
    graph = protocol.protocol_graph()
    plan, = graph.sequencing.values()
    read_specs = (
        sp.read_spec('Read 1', '300 (recommended)', 'BCR constant-region side into the rearranged variable region', 'include'),
        sp.read_spec('Read 2', '300 (recommended)', '12-nt UMI, 7-nt linker/template-switch interval, then leader and V region',
                     'extract_then_include'),
        sp.read_spec('Index 1 (i7)', '8-nt identifier', 'Sample index D701–D712', 'demultiplex'),
        sp.read_spec('Index 2 (i5)', '8-nt identifier', 'Sample index D501–D504 in MiSeq read orientation', 'demultiplex'),
    )
    return assemble_page(graph, [
        head(protocol.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{protocol.TITLE}</h1>',
        '<p>Assign a molecule identifier to human B-cell receptor cDNA and '
        'sequence its rearranged variable region.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Recommended MiSeq Reagent Kit v3 run. The index widths describe the physical '
        'identifiers. The chapter’s Read 2 example anchors the trimming instructions.</p>',
        sp.read_spec_table(read_specs),
        panel(protocol.library_scene(graph.materials["library"].state).rows(),
              cls="long", caption=protocol.FINAL_CAPTION),
        '<p class="caveat">Figure 5 labels a four-base linker followed by an unsized '
        'template-switch block. The written trimming method assigns seven bases to the '
        'combined interval. The diagram follows that combined length.</p>',
        '<p>The chapter’s example Read 2 reports <code>' + protocol.READ2_LINKER_EXAMPLE +
        '</code> immediately after the UMI. The workflow shows its inferred complementary '
        'tract on the depicted library strand. The kit linker and template-switch contributions '
        'remain unresolved.</p>',
        sequencing_limitation(plan),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        workflow_panel(protocol.workflow(graph), cls="long"),
        '<details><summary>Full reverse transcription, chain-specific PCR and size selection</summary>',
        WorkflowSection("Complete molecular preparation"),
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<details><summary>Source chapter and index assignments</summary>',
        info(protocol.SOURCE),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{protocol.NOTES}">Research notes</a></p>',
        '</div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
