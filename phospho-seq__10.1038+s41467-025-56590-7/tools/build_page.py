#!/usr/bin/env python3
"""Build the same-run ATAC, antibody-tag and hashing readout page."""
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

OUT = HERE.parent / "phospho-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    read_names = {
        "Read 1": ("Accessible-chromatin fragment end in ATAC. Exact tag intervals open.",
                   "Include ATAC sequence"),
        "Index 1 (i7)": ("Sample/library index. The paper prints indexed P7 tag primer families.",
                         "Demultiplex"),
        "Index 2 (i5)": ("16-base cell barcode in the compatible 10x scATAC v1.1 layout.",
                         "Extract cell barcode"),
        "Read 2": ("Opposite accessible-chromatin fragment end in ATAC. Exact tag intervals open.",
                   "Include ATAC sequence"),
    }
    reads = tuple(sp.ReadContent(read, str(cycles), *read_names[read])
                  for read, cycles in chem.READ_LENGTHS.items())
    endpoints = Scene()
    for key, label in (("atac_library", "ATAC DNA"),
                       ("tsb_library", "TotalSeq-B antibody tag"),
                       ("tsa_library", "TotalSeq-A hash tag")):
        endpoints.strand(key, list(graph.materials[key].state), label=label)
    return "\n".join((
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<p>The same cells supply ATAC fragments, intracellular antibody tags '
        'and sample-hashing tags. The three libraries are prepared separately '
        'before pooling for sequencing.</p>',
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        sp.read_spec_table(reads, "Published mixed-library NextSeq 550 cycle counts. "
                   "The same-kit guide supports the ATAC cell-barcode location. Exact "
                   "read-primer positions and tag-read cycle boundaries remain open."),
        panel(endpoints.rows(), cls="long",
              caption="INFERRED — the three sequenced library regions are shown separately. "
                      "The ADT barcode identifies the antibody, and the HTO barcode "
                      "identifies the hashed sample. The antibody tag carries its own "
                      "10+9-base UMI. The sample hash acquires the BOA-derived identifier."),
        '</section>', '<h2>Retained molecular routes</h2>',
        '<p>Tagmentation provides the accessible-DNA fragment ends. In the GEM, '
        'the bead oligo supplies a cell barcode, and BOA or BOB couples tags to '
        'the capture chemistry. The first SPRI split keeps ATAC DNA on beads '
        'and retains the tags in the saved supernatant. The ATAC, '
        'antibody-tag and hash libraries then receive separate PCR amplification.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("tagmented_cells", "stained_cells"),
                                          ("barcoded_products", "gems"),
                                          ("atac_branch", "silane_eluate"),
                                          ("atac_library", "atac_branch"),
                                          ("tsa_amplicon", "tsa_input"),
                                          ("tsb_amplicon", "tsb_input"))),
        '<details><summary>Oligo orders, bridge evidence and sequencing handoff</summary>',
        info(chem.CAVEAT), handoff_section(graph),
        '<h3>Oligo orders</h3><seq>', *oligo_rows(chem.oligos()), '</seq>',
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
