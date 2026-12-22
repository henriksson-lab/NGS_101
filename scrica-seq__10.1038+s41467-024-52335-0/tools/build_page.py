#!/usr/bin/env python3
"""Build branch-qualified scRICA-seq readout and workflow."""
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

OUT = HERE.parent / "scrica-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    endpoints = []
    primer_maps = []
    for heading, library, primers, caption, intro in M.FINAL_LIBRARIES:
        if "long-fragment" in heading:
            endpoints.extend((f'<h3>{heading}</h3>',
                              panel(duplex_rows(library, label="library"),
                                    cls="long", caption=f"INFERRED — {caption}")))
        if primers:
            primer_maps.extend((f'<h3>{heading}</h3>',
                                sp.section(library, primers, intro=intro,
                                           required_roles=("Read 1", "Read 2"),
                                           unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
                                           show_read_content=False)))
    readouts = sp.read_spec_table(M.READ_SPECS["TSS long-fragment library"],
                                  "Low-throughput isoform libraries, NovaSeq 6000 PE150.")
    accessibility = graph.sequencing["atac_library"]
    linker = M.linker_contacts(graph.materials["labelled"].state, graph.materials["linker"].state)
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>', readouts,
        '<p>Read 1 maps cDNA-derived sequence. Read 2 supplies the cell barcode and '
        'molecule UMI used to group cDNA fragments from the same original transcript. '
        'In the inferred start-site (TSS) layout, Read 2 encounters tag1, UMI and '
        'N6 in that order. In the end-site (TES) layout it encounters N6, UMI and tag1. '
        'The physical i7 and i5 sample indexes are separate from those identifiers. '
        'Their acquisition cycles and the exact Read 2 trimming coordinates remain open.</p>',
        info('The low-throughput diagram in Supplementary Fig. 3 labels N6 as a '
             'six-base cell barcode, and the Supplementary Data 2 oligo row prints N6. '
             'The accompanying workbook footnote gives 16 bases. The layouts below '
             'use six bases for the low-throughput library.'),
        *endpoints,
        AnnotationSlot.INTRO,
        '<h3>Low-throughput accessibility library</h3>',
        '<p>The nucleus supplies the accessibility library paired with the RNA from the same cell. '
        'Its native library assembly and sequencing layout remain unassigned.</p>',
        '<h2>From labelled cDNA to transcript-end reads</h2>',
        '<p>Circularization places the original cDNA ends next to each other. '
        'Rolling-circle amplification repeats the labelled cDNA, preserving its '
        'identifiers in each repeat. Fragmentation then samples different '
        'intervals from those repeats. Supplementary Fig. 3 supports the '
        'S5/mosaic-end arm. The paper does not print the TTE Mix adapter oligos; '
        'the page draws Nextera-type S5–ME and S7–ME arms (inferred), which the printed '
        'Tn5-i5 and Tn5-i7 primers match. The far Tn5 end of each selected fragment lies '
        'beyond the tag1 or TSO priming site and is not copied into the library.</p>',
        panel(linker.rows(), cls="long",
              caption="INFERRED — The printed linker pairs with both cDNA ends. "
                      "The windows show sequence compatibility; the strand processing during assembly is unassigned."),
        '<p>The open route follows TSS fragments through tag1 selection and '
        'sample indexing to the long size fraction. The separate TES aliquot '
        'selects fragments using the TSO-derived end. Both pools retain separate '
        'long and short fractions.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("assembled", "labelled"),
            ("concatemer", "circle"),
            ("rna_template", "purify_rca_recovered"),
            ("tss_first", "tss_fragments"),
            ("tss_second", "purify_tss_pcr1_recovered"),
            ("tss_long", "purify_tss_pcr2_recovered"),
        )),
        '<details><summary>Phi29 contact on the closed cDNA</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<details><summary>Read processing examples, sequencing primer maps and oligo orders</summary>',
        info(M.READ_SPECS_NOTE), info(accessibility.limitation),
        *primer_maps, '<seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
