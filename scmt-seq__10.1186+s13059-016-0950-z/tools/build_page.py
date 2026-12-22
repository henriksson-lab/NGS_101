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

OUT = HERE.parent / "scmt-seq.html"


def render_page():
    graph = chem.protocol_graph()
    rna_id = "submitted_cytosol_library"
    dna_id = "submitted_nuclear_library"
    cytosol = SequencingReadout(
        rna_id, caption="Inferred Nextera XT transcriptome duplex for Cytosol-6",
        note="Cytosolic cDNA measures transcript abundance. Read-through in the sampled "
             "archive supports the Nextera mosaic-end sequence.",
        reads=(SourceRead("Read 1", None, "Cytosolic transcript-derived cDNA", "include"),),
    )
    nucleus = SequencingReadout(
        dna_id, caption="Inferred methylated TruSeq-compatible duplex for Nucleus-6",
        note="Nuclear scRRBS estimates methylation from C/T at covered genomic sites. "
             "Read-through supports TTAGGC and the P7-facing sequence on this library.",
        reads=(SourceRead("Read 1", None, "Genomic bisulfite-converted methylome insert", "include"),),
    )
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<p>The nucleus is lifted out of a single lysed neuron. Cytosol supplies '
        'the RNA library and the nucleus supplies the DNA methylome library. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>Cytosolic cDNA library</h2>',
        '<p>The cited Smart-seq2 route amplifies cDNA. Nextera adds the terminal '
        'arms to selected fragments, and indexing PCR completes the library.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "rna_clean_library", stop_steps={"take_cdna"}),
            caption="Selected cDNA through Nextera tagging, extension and index PCR"),
        '<h2>Nuclear methylome library</h2>',
        '<p>MspI produces the genomic fragments. Protected adapters ligate before '
        'bisulfite conversion and remain through both PCR rounds.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "dna_library", stop_steps={"release_dna"},
            omit_unchanged={"purify_bs", "purify_page_fraction"}),
            caption="Released nuclear DNA through MspI, adapter ligation, bisulfite and PCR"),
        '<details><summary>Cell fractionation, full preparation and other outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>Cytosol-6 and Nucleus-6 are matched fractions of the same mouse neuron.</p>',
        '<h3>Transcriptome</h3>', cytosol.render_library(graph),
        '<h3>Methylome</h3>', nucleus.render_library(graph),
        '</section>',
        '<details><summary>Inferred adapter and PCR contacts</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        info(chem.CAVEAT), '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
