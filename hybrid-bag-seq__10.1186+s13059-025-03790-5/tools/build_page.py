#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import Scene, panel, protocol_graph_panels
from page import head, info
from protocol_views import handoff_section

M = chem.SPEC
OUT = HERE.parent / "hybrid-bag-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    final = Scene()
    final.strand("Read 1 side", plan.library.segments,
                 label="regional library order, starting at P5")
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info(M.SEQUENCING_ENDING),
        '<p>The three BAG barcode fields together identify the gel containing one '
        'nucleus. The varietal tag combines two split-pool fields with '
        'four bases beyond CATG. Read 2 starts from the random tagmentation '
        'end and reads back into the DNA- or RNA-derived insert.</p>',
        sp.read_spec_table(M.READ_SPECS, sp.PARTIAL_GEOMETRY_NOTE),
        panel(final.rows(), cls="long", caption=M.FINAL_CAPTION),
        '<p><strong>Inferred:</strong> The regional Read 1 order follows the '
        'printed oligo arms. If a cDNA molecule is cut at the CATG site in '
        'the template-switch oligo, its four downstream varietal bases may '
        'come from that oligo. Their provenance in the cDNA reads remains unresolved.</p>',
        info(M.SEQUENCING_UNAVAILABLE),
        '<h2>From the gel-bound copies to the sequenced library</h2>',
        '<p>Both kinds of copy stay in the gel during the split-pool rounds. '
        'NlaIII creates the first ligation site, Bst extension adds the second '
        'tag, and PCR adds the third barcode. The selected tagmented fragments '
        'keep the barcode end for the final PCR.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("copies", "bag"), ("round1_product", "exo_treated"),
            ("round2_product", "round1_product"), ("amplified", "round3_well_input"),
            ("tagmented", "tagment_input"), ("index_pcr_product", "neutralized_tagmented"),
        )),
        '<details><summary>Oligo orders, Read 1 primer placement and source scope</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(plan.library, plan.primers, intro=M.SEQUENCING_INTRO,
                   required_roles=plan.acquired_roles, read_lengths=plan.read_lengths,
                   show_read_content=False),
        info(M.CAVEAT), handoff_section(graph),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
