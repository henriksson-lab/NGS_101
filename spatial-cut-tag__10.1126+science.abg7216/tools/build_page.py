#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import spatial_cut_tag as P
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT=H.parent/"spatial-cut-tag.html"


def render() -> str:
    graph = P.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    return "\n".join([
        head(P.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{P.TITLE}</h1>', info(P.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<p>The custom Read 1 records the tissue coordinate as barcode B at cycles '
        '1–8 and barcode A at cycles 39–46, then enters genomic DNA. Read 2 starts '
        'from the opposite genomic end. The i7 read distinguishes libraries.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, read_length_basis=plan.read_length_basis),
        panel(P.final_rows(), cls="long", caption=P.FINAL_CAPTION),
        '<p>The 2022 Tn5ME-A sequence is used here. The different Tn5ME-A sequence '
        'printed in the 2024 protocol lacks the contact with ligation linker 1.</p>',
        '<h2>How the reads are built</h2>',
        '<p>Targeted tagmentation transfers the linker-bearing end before spatial '
        'barcoding. Two perpendicular channel sets attach A and B tags in '
        'sequence, so their combination identifies a tissue pixel. Library PCR '
        'completes the sequencing arms and adds i7.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("tagged_fragment", "secondary_bound"),
                        ("ab_barcoded", "tagged_fragment"),
                        ("amplified", "pcr_ready_lysate")),
        ),
        '<details><summary>Oligo orders and evidence for the two ligations</summary><seq>',
        *oligo_rows(P.oligos()), '</seq>',
        render_annotations(graph, AnnotationSlot.INTRO),
        info(P.CAVEAT), '</details>',
        '<details><summary>Detailed sequencing-primer placement</summary>',
        sp.section(plan.library, plan.primers, intro=P.SEQUENCING_INTRO,
                   required_roles=plan.acquired_roles, read_lengths=plan.read_lengths,
                   read_uses=plan.read_uses, show_read_content=False,
                   read_length_basis=plan.read_length_basis),
        info(plan.limitation), '</details>',
        f'<p class="research-notes"><a href="{P.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
