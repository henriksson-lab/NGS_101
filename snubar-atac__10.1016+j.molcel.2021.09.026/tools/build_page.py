#!/usr/bin/env python3
"""Build a sequencing-first view of the separate ATAC and SBO substrates."""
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

OUT = HERE.parent / "snubar-atac.html"


def render() -> str:
    graph = M.protocol_graph()
    atac = graph.sequencing["mixed_atac_component"]
    sbo = graph.sequencing["mixed_sbo_component"]
    spec = M.SPEC
    return assemble_page(graph, (
        head(spec.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{spec.TITLE}</h1>', info(spec.SOURCE),
        f'<p><a href="{spec.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        '<p>Both libraries report the 10x cell barcode in Index 2. ATAC Read 1 and '
        'Read 2 map accessible DNA, with an eight-base sample index in Index 1. '
        'SBO Read 1 supplies the nucleus’s sample barcode and UMI. The separate '
        'libraries are pooled for one 50/8/16/50-cycle run (R1/i7/i5/R2).</p>',
        '<h3>ATAC accessibility library</h3>',
        panel(duplex_rows(atac.library, label="ATAC library"), cls="long",
              caption="Genomic DNA library with an eight-base sample index and 16-base cell barcode"),
        '<h3>SBO sample-barcode library</h3>',
        panel(duplex_rows(sbo.library, label="SBO library"), cls="long",
              caption="Oligo-derived library with a six-base RPIX index and 16-base cell barcode"),
        '<p>The mixed run acquires eight i7 cycles; the six-base RPIX index fills the first six. '
        'The study names no SBO Index 1 or Read 2 primer. The RPIX arm forms the TruSeq Small RNA '
        'index and Read 2 sites, drawn as inferred standard-primer contacts. '
        'For the SBO junction, the model uses the printed RPIX primer order. '
        'Figure S1A reverses 12 bases in its final-library drawing.</p>',
        '<h2>From the sample tag to two sequencing libraries</h2>',
        '<p>Tagmentation supplies the universal tail that binds the sample oligo. '
        'GEM extension adds the same cell-barcode identity to independent ATAC '
        'and SBO products. The first SPRI split separates the ATAC bead fraction '
        'from the SBO-containing supernatant. Each fraction is amplified separately.</p>',
        '<p>The published summary and detailed instructions assign the two '
        'elution buffers differently. The retained path follows Methods S1.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("sample_tagged", "nuclei"), ("gap_filled", "barcoded"),
                        ("gem_amplified", "gap_filled"),
                        ("atac_bound", "gem_cleaned"), ("atac_pcr_product", "atac_template"),
                        ("sbo_pcr_product", "barcode_template")),
        ),
        '<details><summary>Source discrepancies, primer sites and oligo orders</summary>',
        info(spec.CAVEAT), AnnotationSlot.INTRO, AnnotationSlot.AFTER_WORKFLOW,
        '<h3>ATAC sequencing assignments</h3>',
        sp.read_content_table(atac.library, atac.primers, atac.read_lengths,
                              atac.read_uses, atac.acquired_roles),
        '<h3>SBO sequencing assignments</h3>',
        sp.read_content_table(sbo.library, sbo.primers, sbo.read_lengths,
                              sbo.read_uses, sbo.acquired_roles,
                              unplaced_reads=sbo.unplaced_reads),
        sp.section(atac.library, atac.primers, heading="ATAC primer sites",
                   required_roles=atac.required_roles, show_read_content=False),
        sp.section(sbo.library, sbo.primers, heading="SBO primer sites",
                   required_roles=sbo.required_roles, show_read_content=False,
                   unplaced_reads=sbo.unplaced_reads),
        '<seq>', *oligo_rows(spec.oligos()), '</seq>', '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
