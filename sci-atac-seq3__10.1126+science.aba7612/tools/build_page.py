#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHARED = HERE.parents[1] / "sci-atac-seq__10.1126+science.aab1601" / "tools"
sys.path.insert(0, str(SHARED))
from page_parts import preamble
import sciatac
from sci3_graph import CAVEAT, key_oligos, protocol_graph
import seqprimers as sp
from chemdraw import (duplex_rows, panel, protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "sci-atac-seq3.html"


def render() -> str:
    graph = protocol_graph().require_publishable()
    plan, = graph.sequencing.values()
    if sp.verify(plan.library, plan.primers, required_roles=plan.acquired_roles):
        raise ValueError("read layout does not match final library")
    specs = (
        sp.read_spec("Read 1", plan.read_lengths["Read 1"], "Genomic insert", "include"),
        sp.read_spec("Index 1 (i7)", "10 + 15 dark + 10", "N7 then i7",
                     "extract_and_demultiplex"),
        sp.read_spec("Index 2 (i5)", "10 + 15 dark + 10", "N5 then i5",
                     "extract_and_demultiplex"),
        sp.read_spec("Read 2", plan.read_lengths["Read 2"], "Opposite genomic mate", "include"),
    )
    return assemble_page(graph, [
        head(f"{sciatac.SCI3} library chemistry"),
        preamble(sciatac.SCI3, complete=True),
        '<p class="research-notes"><a href="01_sci-atac-seq3.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The two 51-base NovaSeq mates read opposite ends of the accessible '
        'genomic insert. Index 1 starts at the N7 ligation barcode and then reads '
        'PCR i7. Index 2 starts at N5 and then reads PCR i5. Each index traverses '
        'a 15-cycle dark interval between its two ten-base barcodes. N5, N7 and '
        'the PCR index pair identify the three successive wells.</p>',
        panel(duplex_rows(plan.library, label="sequencing library"), cls="long",
              caption="Final three-level library from Supplementary Table S7. "
                      "N5 and N7 are internal to the PCR i5 and i7 indexes."),
        '<h2>From the tagmented genomic fragment to the three-level library</h2>',
        '<p>Plain Nextera Tn5 makes fragments with s5 and s7 ends. Splinted '
        'ligations add N5 and N7 in successive wells. The inferred opening '
        'extension completes a template for the third-round PCR, whose '
        'primers add the P5/i5 and P7/i7 arms.</p>',
        CAVEAT, AnnotationSlot.INTRO,
        workflow_panel(workflow_from_protocol_graph(
            graph, "amplified_library", stop_steps=frozenset({"tagment"}),
            omit_unchanged=frozenset({"stop_tagmentation", "wash_tagmented_nuclei", "n5_stop",
                                      "n5_recover", "n7_stop", "n7_recover"})),
            caption="From tagmented fragments through the two ligation rounds and indexed PCR"),
        '<details><summary>Full tagmentation, indexing and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>NovaSeq read settings and dark cycles</summary>',
        sp.read_spec_table(specs, plan.limitation), '</details>',
        '<details><summary>Primer placement and ordered oligos</summary>',
        sp.diagram(plan.library, plan.primers), key_oligos(), AnnotationSlot.AFTER_WORKFLOW,
        '</details></div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
