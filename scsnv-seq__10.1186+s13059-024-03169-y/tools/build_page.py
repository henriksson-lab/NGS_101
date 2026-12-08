#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
from page import head, info, table
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "scsnv-seq.html"


def render():
    graph = chem.protocol_graph()
    readouts = chem.READ_SPECS
    native = graph.materials["rna_final_cleanup_retained"]
    alternate_libraries = (
        ("Guide and iBAR library", "guide_library"),
        ("PuroR-barcode library", "puro_library"),
        ("Targeted genotype library", "genotype_library"),
    )
    supporting = []
    for title, material in alternate_libraries:
        plan = graph.sequencing[material]
        supporting.extend((
            f'<details><summary>{title} and its readout</summary>',
            sp.read_spec_table(readouts[title], chem.READ_SPECS_NOTE),
            sp.unavailable_diagram(plan.library, plan.limitation),
            '</details>',
        ))
    return assemble_page(graph, (
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<p>The transcriptome library measures endogenous gene expression. Shared '
        'Chromium cell identities and separate clone identifiers link the study’s other libraries.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(readouts["Transcriptome library"], chem.READ_SPECS_NOTE),
        panel(native.state.rows(), cls="long",
              caption="Inferred 5′ HT transcriptome endpoint from the long cDNA fraction. "
                      "The kit-reference i5 and i7 positions distinguish pooled samples. "
                      "Study primer landings, index members and acquired cycles remain open."),
        table(("Other library", "What it identifies"), (
            ("Guide and iBAR", "Guide-associated identity in a Chromium cell"),
            ("PuroR barcode", "A clone from a transcribed barcode in a Chromium cell"),
            ("Targeted genotype", "Genotype in a separate Tapestri cell, linked by clone identity"),
        )),
        '<p>The transcriptome endpoint was sequenced on NovaSeq 6000. The evidence '
        'leaves exact mate and acquired index roles open. The printed nested primer carries '
        'a library index on both targeted RNA branches.</p>',
        '<h2>From end-prepared endogenous cDNA to the transcriptome library</h2>',
        '<p>The bead contributes the cell barcode and UMI before cDNA fractionation. '
        'The diagram starts with the retained long fraction after fragmentation and '
        'end preparation. The 10x guide supports the inferred adapter and index arms.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, native.id, stop_steps={"rna_fragment"},
            omit_unchanged={"rna_post_ligation", "rna_final_cleanup"})),
        *supporting,
        '<details><summary>Primer orders and study-specific library evidence</summary>',
        f'<p>{chem.CAVEAT}</p>',
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING,
        '</details>',
        '<details><summary>Complete preparation and physical fractions</summary>',
        WorkflowSection("Source preparation and independent molecular branches"), '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
