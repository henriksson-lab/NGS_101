#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "spatac-seq.html"


def render() -> str:
    graph = chem.protocol_graph().require_publishable()
    plan = graph.sequencing["library_a"]
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Four 8-base barcode fields identify a nucleus. Read 1 carries '
        'the round-2 barcode and one half of round 1. Read 2 carries '
        'round 3 and the other half of round 1. The i5 and i7 indexes '
        'identify the PCR sublibrary.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              read_uses=plan.read_uses, acquired_roles=plan.acquired_roles),
        panel(duplex_rows(plan.library, label="representative indexed sublibrary"),
              cls="long", caption="TruSeq Read 1 and Nextera Read 2 sites flank "
                                  "the four barcode fields and the genomic insert."),
        '<p>The run uses 150-base mates. Genomic sequence begins at cycle 66 '
        'in Read 1 and cycle 51 in Read 2. The authors’ processing code ends '
        'those genomic segments at 115 and 100. The paper and GEO Methods '
        'instead end them at 121 and 101.</p>',
        info(chem.CAVEAT), AnnotationSlot.INTRO,
        '<h2>From fixed nuclei to one sequenced sublibrary</h2>',
        '<p>In the native zebrafish workflow, tagmentation installs the paired '
        'round-1 barcode ends. Pooling and redistribution precede each '
        'ligation round, which adds the new well’s barcode to one end. '
        'PCR then adds the i5 and i7 sublibrary indexes.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tagged_a", "round1_well_a"), ("round2_product_a", "round2_well_a"),
            ("round3_product_a", "round3_well_a"), ("indexed_a", "sublibrary_a"),
        )),
        '<details><summary>Oligo orders and sequencing-primer placement</summary><seq>',
        *oligo_rows(chem.oligos()), '</seq>',
        sp.diagram(plan.library, plan.primers),
        info(chem.SEQUENCING_INTRO), HandoffSection(),
        '</details></main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
