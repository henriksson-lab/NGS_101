#!/usr/bin/env python3
"""Build the default DMS-seq workflow and readout."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from seqprimers import read_spec, read_spec_table
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "dms-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan, = graph.sequencing.values()
    return "\n".join([
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>',
        info('Reverse-transcription stops in the selected yeast library report DMS accessibility. '
             '<a href="https://doi.org/10.1038/nature12894">Rouskin et al., Nature (2014)</a>.'),
        '<p class="caveat">Figure 1a gives 60–70 bp for fragments and 25–45 bp for inserts. '
        'The workflow follows the detailed Methods, which specify 60–80 nt for RNA fragments '
        'and 25–50 nt above the RT primer for cDNA. Exact gel boundaries and study RT/PCR '
        'primer orders remain uncertain.</p>',
        '<h2>Sequencing readout</h2>',
        read_spec_table([
            read_spec("Sequencing output", None, "Copy of the cDNA end near the reverse-transcription stop", "include"),
        ], "HiSeq 2000. Physical read orientation, primer placement and index cycles remain open."),
        sequencing_limitation(plan),
        '<h2>Library preparation</h2>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '<details><summary>Linker order and research notes</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
