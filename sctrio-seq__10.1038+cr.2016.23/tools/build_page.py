#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, render_annotations

OUT = HERE.parent / "sctrio-seq.html"


def render_page():
    graph = chem.protocol_graph()
    rrbs = SequencingReadout(
        "dna_loaded_library", caption="Inferred scTrio_mESC_1_RRBS library (SRR2544637)",
        note="The published Methods report 100 bases per mate. In the archived RRBS subset, "
             "both mates have 101 bases and preserve adapter read-through.",
        reads=(
            SourceRead("Read 1", 100, "One end of the bisulfite-converted insert, used for "
                       "methylation and copy-number analysis.", "include"),
            SourceRead("Read 2", 100, "Opposite end of the same nuclear DNA library.", "include"),
        ),
    )
    rna = SequencingReadout(
        "rna_loaded_library", caption="Inferred scTrio_mESC_1_RNA library compatible with E7500 Index 23 (SRR2544636)",
        note="The RNA archive has 101 bases per mate. Read-through supports the six-base sample "
             "index GAGTGG, its two flanking bases and the compatible TruSeq read arms.",
        after_html=f'<p><a href="{chem.RNA_ARCHIVE}">Matched archived RNA reads</a></p>',
        reads=(
            SourceRead("Read 1", 100, "One end of the RNA-derived cDNA.", "include"),
            SourceRead("Read 2", 100, "Opposite end of the RNA-derived cDNA.", "include"),
        ),
    )
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', f'<p><a href="{chem.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info(chem.SOURCE),
        '<h2>Nuclear library for methylation and copy number</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "dna_loaded_library", stop_steps={"digest_mspi"}), cls="long",
            caption="Independent RRBS production"),
        '<h2>Cytoplasmic transcriptome library</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "rna_loaded_library", stop_steps={"cdna_pcr"}), cls="long",
            caption="Independent E7370L production"),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<h3>Genome and methylome</h3>',
        rrbs.render_library(graph),
        '<h3>Transcriptome</h3>',
        rna.render_library(graph),
        '</section>',
        '<details><summary>Complete preparation and two-locus quality check</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Source scope and molecular details</summary>',
        info(chem.CAVEAT),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
