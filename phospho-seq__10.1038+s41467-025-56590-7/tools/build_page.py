#!/usr/bin/env python3
"""Build the same-run ATAC, antibody-tag and hashing readout page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import SequencingReadout, handoff_section

OUT = HERE.parent / "phospho-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    readouts = (
        ("ATAC fragments", SequencingReadout(
            "atac_production",
            note="Read 1 and Read 2 enter opposite ends of the accessible DNA fragment. "
                 "The bead barcode in i5 identifies the cell.",
            caption="Same-kit scATAC v1.1 endpoint inferred for the selected ATAC library.",
        )),
        ("TotalSeq-B antibody tags (ADT)", SequencingReadout(
            "tsb_production",
            note="In the compatible layout, Read 2 spans the two intrinsic UMI parts "
                 "and the 15-base antibody barcode between them. The bead barcode in "
                 "i5 links the tag to the same cell as its ATAC fragments.",
            caption="Inferred BOB capture product carrying the study's printed D7xx primer family.",
        )),
        ("TotalSeq-A sample hash tags (HTO)", SequencingReadout(
            "tsa_production",
            note="Read 1 enters the BOA-derived bridging identifier followed by a dT "
                 "tract. The hash barcode identifies the hashed input. The bead barcode "
                 "in i5 identifies the cell.",
            caption="Inferred BOA capture product carrying the study's printed RPxx primer family.",
        )),
    )
    return "\n".join((
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true" '
        'data-check-reaction-output-sequence="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<p>The same cells supply ATAC fragments, intracellular antibody tags '
        'and sample-hashing tags. The three libraries are prepared separately '
        'and pooled before sequencing.</p>',
        '<h2>Retained molecular routes</h2>',
        '<p>Tagmentation attaches compatible arms to opposite genomic strands. '
        'GEM extension adds the bead-derived P5 and cell barcode to ATAC fragments '
        'and copies tags through the BOA or BOB bridge. The first SPRI split keeps '
        'ATAC DNA on beads and retains tags in the saved supernatant. Each library '
        'then receives its own indexed P7 end during PCR.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("tagmented_cells", "stained_cells"),
                                          ("barcoded_products", "gems"),
                                          ("atac_branch", "silane_eluate"),
                                          ("atac_first_copy", "atac_branch"),
                                          ("atac_amplicon", "atac_first_copy"),
                                          ("atac_library", "atac_amplicon"),
                                          ("tsa_first_copy", "tsa_input"),
                                          ("tsa_amplicon", "tsa_first_copy"),
                                          ("tsb_first_copy", "tsb_input"),
                                          ("tsb_amplicon", "tsb_first_copy"))),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>The published NextSeq 550 run pools 65% ATAC, 25% ADT and 10% HTO '
        'and uses 34/8/16/34 cycles in Read 1/i7/i5/Read 2 order. The i7 words '
        'vary by library. The instrument’s i5 workflow determines the reported '
        'barcode orientation.</p>',
        *(f'<h3>{label}</h3>\n' + readout.render_library(graph) for label, readout in readouts),
        '</section>',
        '<details><summary>Oligo orders, bridge evidence and sequencing handoff</summary>',
        info(chem.CAVEAT), handoff_section(graph),
        '<h3>Oligo orders</h3><seq>', *oligo_rows(chem.oligos()), '</seq>',
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
