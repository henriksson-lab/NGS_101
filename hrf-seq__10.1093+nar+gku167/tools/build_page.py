#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info

OUT = HERE.parent / "hrf-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    mates = tuple(primer for primer in plan.primers if primer.role in plan.acquired_roles)
    route = workflow_from_protocol_graph(
        graph, "library_library", stop_steps=frozenset({"take_ligation_cdna"}),
        omit_unchanged=frozenset({"ligation_cleanup", "purify_pcr", "pool_libraries"}),
    )
    return "\n".join([
        head(chem.TITLE),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>HRF-Seq &mdash; RNA backbone accessibility</h1>',
        info(chem.SOURCE),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(chem.READ_SPECS, 'Reported paired 100-base reads on Illumina HiSeq.'),
        sp.diagram(plan.library, mates,
                   caption="Representative ribosome library with the published AGTTCC index member"),
        '<p>The barcode counts molecules. The first cDNA base in Read 1 locates the '
        'reverse-transcription stop, and the start of Read 2 locates the random '
        'priming site. Comparing stops in treated and untreated ribosomes '
        'reports solvent accessibility.</p>',
        '<p class="caveat">The six-base sample index is part of the physical library. '
        'The reported run leaves index acquisition and cycles unassigned.</p>',
        '<h2>How the library is built</h2>',
        '<p>The route starts with single-stranded cDNA copied from probed ribosomal '
        'RNA. The barcode adapter joins the cDNA at the end that records the stop. '
        'The first PCR copies create both primer sites and add the sample index.</p>',
        workflow_panel(route, caption="Stop-terminated cDNA to the size-selected library"),
        '<details><summary>Ribosome probing, cDNA recovery and library pooling</summary>',
        protocol_graph_panels(graph),
        '</details>',
        '<details><summary>Primer evidence and read processing</summary>',
        info(chem.CAVEAT),
        '<p>The analysis saves the first seven bases of Read 1 as the molecular barcode '
        'and removes the last seven bases of Read 2 during preprocessing. The linked '
        '<a href="https://doi.org/10.1007/978-1-62703-514-9_13">earlier library protocol</a> '
        'remains unavailable beyond its abstract.</p>',
        '<p><a href="01_hrf_seq.html">Research notes and published oligos</a></p>',
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
