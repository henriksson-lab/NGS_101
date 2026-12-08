#!/usr/bin/env python3
"""Build easySHARE-seq native joint sequencing and branch workflows."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "easyshare-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    readouts = []
    references = []
    for heading, library, _, caption, intro in M.FINAL_LIBRARIES:
        plan, = (plan for plan in graph.sequencing.values() if plan.library == library)
        roles = {
            "Read 1": "include", "Index 1 (i7)": "extract",
            "Index 2 (i5)": "demultiplex",
            "Read 2": "extract_then_include" if heading == "RNA library" else "include",
        }
        readouts.extend((
            f'<h3>{heading}</h3>',
            sp.read_content_table(library, plan.primers, plan.read_lengths, roles,
                                  plan.acquired_roles),
            panel(duplex_rows(library, label=heading), cls="long", caption=caption),
        ))
        references.extend((
            f'<h3>{heading}</h3>',
            sp.section(library, plan.primers, intro=intro, required_roles=plan.required_roles,
                       show_read_content=False),
        ))
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        '<p>The reported NovaSeq 6000 S4 run acquires 150/17/8/150 cycles. Index 1 '
        'reads two cell-barcode blocks separated by TCT. Index 2 separates the modalities.</p>',
        *readouts,
        '<p>N501 and N502 illustrate different Index 2 values. The reported '
        'run distinguishes modalities with this read; the study does not assign '
        'these exact examples to its libraries.</p>',
        '<h2>From shared indexing to distinct RNA and ATAC molecules</h2>',
        '<p>Both cDNA and tagged genomic fragments acquire the first two '
        'ligation barcodes. Streptavidin retains biotinylated cDNA and leaves '
        'ATAC material in a separate fraction. Template switching and a '
        'second tagmentation prepare the RNA branch. Each finishing PCR adds '
        'its sublibrary index.</p>',
        '<p>The Tn5-B2S order differs between the Key Resources Table and '
        'Supplementary file 1. The workbook order contains the mosaic end '
        'and agrees with the shared handle.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("copied", "nuclei"), ("round1", "copied"), ("indexed", "pooled"),
                        ("cdna_beads", "released"), ("switched", "cdna_beads"),
                        ("rna_pcr_product", "rna_branch"), ("atac_pcr_product", "atac_branch")),
        ),
        '<details><summary>Source discrepancy, primer placement and oligo orders</summary>',
        info(M.CAVEAT), AnnotationSlot.INTRO, AnnotationSlot.AFTER_WORKFLOW,
        *references, '<seq>', *oligo_rows(M.oligos()),
        '</seq></details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
