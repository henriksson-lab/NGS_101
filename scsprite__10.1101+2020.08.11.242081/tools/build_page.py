#!/usr/bin/env python3
"""Build native scSPRITE library and sequencing views."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scsprite as M
from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, WorkflowSection, assemble_page

OUT = HERE.parent / "scsprite.html"


def retained_route(graph):
    route = workflow_from_protocol_graph(
        graph, "library", stop_steps={"digest"},
        omit_unchanged={
            "wash_digest", "allocate_tailing", "stop_tailing", "wash_tailed",
            "remove_coupling_flow", "quench_nhs", "wash_nhs_complexes",
            "cleanup_spatial_odd", "cleanup_spatial_even", "final_tag_cleanup",
            "allocate_reversal_tubes", "collect_reversal_liquid", "pool_reversal_liquids",
            "column_cleanup", "dilute_for_gel", "allocate_library_qc",
        },
    )
    return workflow_panel(route, cls="long")


def render() -> str:
    graph = M.protocol_graph()
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{M.TITLE}</h1>',
        '<p>Map genomic fragments to their parent nucleus and to a crosslinked spatial complex '
        'within that nucleus.</p>',
        '<h2>Retained molecular route</h2>',
        '<p>The paper calls the PCR reagent a 2× Q5 Hot Start master mix and gives M0493S. '
        'The NEB catalogue lists M0493S for the standalone enzyme and M0494S for the mix. '
        'The diagram follows the reported formulation, with the exact stock unresolved.</p>',
        retained_route(graph),
        '<details><summary>Full in-nucleus tagging, complex recovery and library preparation</summary>',
        WorkflowSection("Complete molecular preparation"), '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<p>Read 1 carries the DPM tag and genomic sequence. Read 2 carries '
        'the other five tags. The first three parts identify the nucleus. '
        'All six identify a spatial complex within that nucleus.</p>',
        SequencingReadout(
            "library", caption="Inferred P7-side and tag-bearing library interval",
            reads=(
                SourceRead("Read 1", "Unassigned", f'At least {M.READ_MINIMUMS["Read 1"]} bases specified. '
                           "DPM tag followed by genomic DNA", "extract_then_include"),
                SourceRead("Read 2", "Unassigned", f'At least {M.READ_MINIMUMS["Read 2"]} bases specified. '
                           "Y-even, Even, Odd, Even and Odd tags", "extract"),
            ),
        ).render_library(graph),
        '<p>The matched mouse stem-cell run submitted two FASTQ mates from NovaSeq 6000, '
        'each with 150 stored bases. '
        'The archive leaves instrument '
        'cycles and pre-deposit trimming open. The published analysis trims Read 1 '
        'to 100 bases before alignment.</p>',
        '<p>Each read pair reports one tagged fragment. After mapping, the analysis groups separate '
        'fragments that share all six tags. Their joint membership in a recovered complex supports '
        'proximity inference.</p>',
        '<p>Both adapter arms occur together in short deposited pairs. Those pairs lack '
        'the complete tag chain, so the P5-side attachment in this diagram remains open.</p>',
        '<p>The published Methods specify six tags. The pipeline image shows five and its '
        'experimental scope is unassigned. The diagram follows the Methods.</p>',
        '<p>A later reanalysis of this exact run also looks for the 16-base interval immediately '
        'before DPM when Read 2 reaches it. That interval belongs to the DPM oligo. '
        '<a href="https://github.com/ZhengmzLab/ScSmOP/blob/a8c86101fa08c30e3c1cb2697b80f07e4280c369/'
        'ConfigFiles/scsprite_config.json.gz">ScSmOP barcode-chain reference</a>.</p>',
        '</section>',
        '<details><summary>Source tag orders, local contacts and parser scope</summary>',
        info(M.SOURCE), info(M.CAVEAT),
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING, '</details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
