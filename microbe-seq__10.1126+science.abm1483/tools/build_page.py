#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import microbe_seq as M
import seqprimers as sp
from chemdraw import MolecularState, Workflow, duplex_rows, panel, protocol_graph_panels, strand_row, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "microbe-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["library"]
    library = plan.library
    unpaired = tuple(part.name + "'" for part in library if part.is_role_token())
    end_rows = duplex_rows(library, label="barcoded library", unpaired=unpaired)
    pooled = graph.materials["purified_amplicons"]
    route = Workflow(MolecularState(pooled.label, (strand_row(pooled.state),)), track_graph=False)
    route.react("Add the flow-cell end and sample index", end_rows, name="Recovered indexed library",
                note="The exact P5PE1 and custom Read 1 primer sites remain unresolved.")
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>In the 100-base run, the 45-base Read 1 identifies the barcoded '
        'origin and Read 2 reports genomic sequence. In the 300-base run, the '
        '150-base Read 1 also reports 75 bases of genomic sequence after an '
        'intervening adapter interval. Read 2 again reports genomic sequence. '
        'The eight-base i7 identifies the sequencing sample in both layouts.</p>',
        panel(end_rows, cls="long", caption=M.FINAL_CAPTION),
        '<p>The <a href="https://drive.google.com/uc?export=download&amp;id=1YP9OvFHr0qXfHCGFUQTZCwvKl3sQNU_M">published Methods</a> '
        'support the read layouts. The junction drawing remains preprint-derived. '
        'The Methods refer to Table S8 for the custom Read 1 primer. Its site remains unverified.</p>',
        '<h2>From the pooled barcoded DNA to the sequencing library</h2>',
        workflow_panel(route, cls="long"),
        '<details><summary>Read layouts and custom primer limitation</summary>',
        AnnotationSlot.SEQUENCING, info(M.SEQUENCING_ENDING), info(plan.limitation),
        sp.read_spec_table(M.READ_SPECS), '</details>',
        '<details><summary>Preparation, source provenance and reference molecular views</summary>',
        info(M.CAVEAT), AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        protocol_graph_panels(graph, collapse_precursors=True), AnnotationSlot.AFTER_WORKFLOW,
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
