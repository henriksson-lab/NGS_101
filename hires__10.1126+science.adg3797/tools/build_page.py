#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import Construct, protocol_graph_panels
from page import head, info
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "hires.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    joint = graph.materials["joint_library"].state
    rna = Construct(joint.strands["transcript DNA library"].segs,
                    name="HiRES transcript DNA library class")
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From one nucleus to the joint library</h2>',
        '<p>Reverse transcription adds the GAT5-RT region before DNA proximity '
        'ligation. Both molecule classes proceed through the same sorted well '
        'and tagmentation. RNA-P7 enriches the transcript-derived molecules '
        'before staged well indexing and pooling.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("copied", "nuclei"), ("joined", "copied"), ("sorted", "joined"),
            ("amplified", "lysed"), ("tagged", "tagment_input"),
            ("extended", "prepared_enrichment_mix"), ("enriched", "extended"),
            ("indexed", "prepared_indexing_mix"), ("joint_library", "pooled"),
        )),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>One NovaSeq PE150 library contains both contact DNA and '
        'transcript-derived DNA. DNA pairs map to both sides of a contact. '
        'For RNA pairs, the GAT5-RT motif near the start of Read 2 identifies '
        'the class, the UMI supports deduplication, and Read 1 supplies '
        'the transcript alignment.</p>',
        sp.diagram(plan.library, plan.primers,
                   caption="Inferred contact-DNA duplex from the selected embryo workflow",
                   short_labels=True, label_segments=True),
        sp.diagram(rna, plan.primers,
                   caption="Inferred RNA-derived duplex from the same indexed well",
                   short_labels=True, label_segments=True),
        sp.read_spec_table(M.READ_SPECS),
        info(plan.limitation),
        '</section>',
        '<details><summary>Oligo orders, transcript interval and source scope</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        info(M.CAVEAT), HandoffSection(),
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
