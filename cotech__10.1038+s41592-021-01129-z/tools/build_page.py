#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, WorkflowSection, assemble_page

OUT = HERE.parent / "cotech.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    dna = SequencingReadout(
        "dna_library", caption="CoTECH chromatin library from Extended Data Fig. 1a",
        reads=(
            SourceRead("Read 1", 150, "TruSeq entry into the T5 first-well barcode arm and chromatin DNA.", "include"),
            SourceRead("Read 2", 150, "TruSeq entry into the T7 first-well barcode arm and the opposite insert end.", "include"),
        ),
    )
    rna = SequencingReadout(
        "rna_library", caption="CoTECH transcript library from Extended Data Fig. 1b",
        reads=(
            SourceRead("Read 1", 150, "Nextera MEA-side entry into the transcript-derived insert.", "include"),
            SourceRead("Read 2", 150, "TruSeq entry into the RT well barcode, eight-base UMI, and copied 3′ RNA region.", "include"),
        ),
    )
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Measure chromatin occupancy and endogenous RNA from the same cells. '
        '<a href="https://doi.org/10.1038/s41592-021-01129-z">Xiong et al. (2021)</a>.</p>',
        '<h2>Retained molecular routes</h2>',
        '<p>The first well contains labelled chromatin and RNA. The two branches follow the '
        'selected molecules from separate 5 µl aliquots of the same preamplified eluate '
        'through their library PCRs.</p>',
        workflow_panel(workflow_from_protocol_graph(graph, "rna_library"),
                       caption="First-well preparation through the indexed transcript library"),
        workflow_panel(workflow_from_protocol_graph(graph, "dna_library", stop_steps={"branch_inputs"}),
                       caption="Chromatin-directed input through the indexed chromatin library"),
        '<details><summary>Full first-well processing, redistribution and branch finishing</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>The two layouts follow published Extended Data Fig. 1 using compatible orders from '
        'Supplementary Table 1. The executed barcode combination and index-cycle settings remain open.</p>',
        '<h3>Chromatin library</h3>',
        dna.render_library(graph),
        '<h3>Transcript library</h3>',
        rna.render_library(graph),
        '<p>The published analysis trims adapters and low-quality bases with Cutadapt. '
        'It aligns Read 1 from the transcript library in single-end mode and '
        'aligns both mates from the chromatin library.</p>',
        AnnotationSlot.SEQUENCING,
        '</section>',
        '<details><summary>Published component orders and conditional contacts</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
