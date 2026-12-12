#!/usr/bin/env python3
"""Build the UDA-seq reaction workflow and branch-specific readouts."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "uda-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    readouts = []
    for heading, library, _, caption, _ in chem.FINAL_LIBRARIES:
        unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
        readouts.extend((
            f'<h3>{heading}</h3>', sp.read_spec_table(
                chem.READ_SPECS[heading],
                "Paired lengths are reported. The identifier positions are derived from the "
                "library model and published post-index processing."),
            panel(duplex_rows(library, label=heading, unpaired=unpaired), cls="long", caption=caption),
        ))
    return assemble_page(graph, (
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '<h2>From RNA copying in the droplet to the RNA library</h2>',
        '<p>The droplet and well barcodes jointly identify each cell. After the indexed wells '
        'are pooled, the RNA aliquot goes through cDNA capture and library finishing. '
        'The published i7-only Tn5 oligo supplies s7 and the mosaic end at the drawn cDNA junction. '
        'The Nextera-i7 PCR primer adds the sample index at that end. The printed P5 '
        'order is shown as the inferred Partial P5 candidate for downstream PCR.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "rna_library", stop_steps={"describe_gem_constituents"},
        ), caption="RNA in the GEM through well indexing to the finished RNA library"),
        '<details><summary>ATAC library from the accessible-DNA aliquot at the split</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "atac_library", stop_steps={"split_modalities"},
        ), caption="Accessible-DNA aliquot to its selected ATAC library"), '</details>',
        '<details><summary>ATAC barcode attachment in the same droplet</summary>',
        info("The inferred fragment has S5 and a mosaic end on the barcode side, "
             "and S7 and a mosaic end on the opposite strand. The matched 10x guide "
             "prints both arms in the final library. The barcode ligation contact remains open."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "gem_barcoded_atac", stop_steps={"describe_gem_constituents"}),
            caption="ATAC barcode attachment in the same GEM"),
        '</details>',
        '<details><summary>Full preparation, pooling, and other material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Bead oligos, index primers and source evidence</summary>',
        info("The 22-base P5 order in Supplementary Table 7 matches the retained P5 end "
             "of both representative libraries. The downstream Partial P5 assignment is "
             "an inference. The source's exact ordered primer remains open."),
        info(chem.CAVEAT), AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(chem.oligos()), '</seq>', '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>', info(chem.SEQ_LIMIT), *readouts,
        AnnotationSlot.SEQUENCING, '</section>',
        '</main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
