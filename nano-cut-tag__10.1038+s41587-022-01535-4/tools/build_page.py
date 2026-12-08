#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import nano_cut_tag as P
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT=H.parent/"nano-cut-tag.html"


def render() -> str:
    graph = P.protocol_graph()
    plan = graph.sequencing["size_selected_library"]
    return "\n".join([
        head(P.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{P.TITLE}</h1>', info(P.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<p>Read 1 and Read 2 locate the two genomic ends. On the custom Index 2 '
        'read, cycles 1–8 report the chromatin target through its MeA barcode, '
        'and cycles 30–45 report the 10x cell barcode. Index 1 identifies the '
        'sample. The representative BcdB tag corresponds to H3K27ac.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, read_length_basis=plan.read_length_basis),
        sp.diagram(plan.library, plan.primers, caption=P.FINAL_CAPTION),
        '<p>The post-MeB duplex competent for indexing PCR is inferred. The PCR '
        'program differs between the published and later detailed methods, '
        'and the corrected MeA oligo supplies the barcode sequence drawn here. '
        'The reported nanobody affinities are used because the published and '
        'deposited fusion identifiers disagree.</p>',
        '<h2>How the reads are built</h2>',
        '<p>Targeted MeA transfer installs the chromatin-modality barcode. '
        'Linear copying from the gel bead adds the cell barcode. A second '
        'tagmentation installs the opposite MeB end, and PCR adds the sample '
        'index before size selection.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("mea_tagged", "targeted_nuclei"),
                        ("cell_barcoded", "mea_tagged"),
                        ("twice_tagged", "meb_template"),
                        ("sequencing_library", "purified_twice_tagged"),
                        ("size_selection_eluate", "sequencing_library")),
        ),
        '<details><summary>Oligo orders, source discrepancies and PCR contacts</summary><seq>',
        *oligo_rows(P.oligos()), '</seq>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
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
