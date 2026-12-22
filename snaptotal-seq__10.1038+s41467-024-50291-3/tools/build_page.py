#!/usr/bin/env python3
"""Build a sequencing-first view of the snapTotal-seq readout options."""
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
from protocol_views import assemble_page

OUT = HERE.parent / "snaptotal-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan = graph.sequencing["library"]
    library = plan.library
    return assemble_page(graph, (
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        '<h3>Reported runs · custom primers on NextSeq 500</h3>',
        '<p>Read 1 gives the captured transcript. The analysis extracts the UMI from '
        'Read 2 bases 1–5. The custom Read 2 and i7 primer orders differ from the '
        'matching region of the printed template, and the paper does not state where '
        'they land.</p>',
        '<h3>Standard Illumina primer option</h3>',
        sp.read_content_table(library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles),
        panel(duplex_rows(library, label="standard-primer library"), cls="long",
              caption=chem.FINAL_CAPTION),
        '<h2>From total RNA to the standard-primer library</h2>',
        '<p>Reverse transcription introduces the five-base UMI. GAT27-mediated '
        'amplification precedes cell barcoding. The processed cDNA fragments then '
        'receive the Y adapter and the sequencing ends.</p>',
        '<p>For the second double-strand conversion, Supplementary Data 12 omits '
        'five 3′ bases from the Adapter-DSC order printed in Methods.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("switched_cdna", "first_strand_cdna"),
                        ("barcoded_cdna", "amplified_cdna"),
                        ("adapter_ligated", "handle_fragments"),
                        ("library", "library_pcr_template")),
        ),
        '<details><summary>Source discrepancies, primer sites and oligo orders</summary>',
        AnnotationSlot.INTRO,
        sp.section(library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False),
        '<seq>', *oligo_rows(chem.oligos()), '</seq>', '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
