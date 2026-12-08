#!/usr/bin/env python3
"""Build the native STRT-seq-2i workflow and source-qualified readout."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHARED = HERE.parents[1] / "strt-seq__10.1101+gr.110882.110" / "tools"
sys.path.insert(0, str(SHARED))

import strt
from page_parts import oligos
from chem import protocol_graph
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page
import seqprimers as sp

OUT = HERE.parent / "strt-seq-2i.html"


def render() -> str:
    graph = protocol_graph().require_publishable()
    plan, = graph.sequencing.values()
    readout = sp.read_content_table(
        plan.library, plan.primers, plan.read_lengths, plan.read_uses,
        plan.acquired_roles, unplaced_reads=plan.unplaced_reads,
    )
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, (
        head("STRT-seq-2i library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>STRT-seq-2i — 5′-end single-cell RNA sequencing</h1>',
        info('<a href="https://doi.org/10.1038/s41598-017-16546-4">Published STRT-seq-2i Methods (2017)</a>.'),
        '<p class="research-notes"><a href="../strt-seq__10.1101+gr.110882.110/01_strt-seq.html#strt-seq-2i-conditions-from-the-methods-preprint-sci-rep">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>', readout, info(plan.limitation),
        panel(duplex_rows(library, label="STRT-seq-2i library", unpaired=unpaired),
              caption="INFERRED — regional duplex showing the full-subarray-barcode outcome"),
        '<p>The published Methods report 45 acquired Read 1 bases. Supplementary '
        'Figure S1 describes 48 bases. This page uses the Methods run description.</p>',
        info("Read 1 starts with the UMI and G tract at the transcript 5′ end. Index 1 "
             "identifies the subarray, and Index 2 identifies the source well within it. "
             "The final PCR primer overlaps three subarray-barcode bases. The drawn "
             "boundary retains those bases. Actual copying or proofreading at the site remains open."),
        '<h2>From the indexed cDNA 5′ end to a two-index library</h2>',
        info("Template switching supplies the source 5′ handle. The first PCR gives the "
             "cDNA a well index, and tagmentation supplies the subarray index. Biotin "
             "capture retains the transcript-end fragment for strand recovery and a second PCR."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("amplified_cdna", "mrna"),
            ("captured_cdna", "assessed_cdna_stock"),
            ("single_strand_template", "adapter_cleaned_cdna"),
            ("unselected_library", "bead_bound_template"),
            ("library", "pcr_cleaned_library"),
        )),
        '<details><summary>Second-PCR primer names and concentration discrepancy</summary>',
        AnnotationSlot.INTRO, '</details>',
        '<details><summary>Printed oligos and supporting index-primer sites</summary>',
        oligos(strt.TWO_I), AnnotationSlot.AFTER_WORKFLOW,
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False, unplaced_reads=plan.unplaced_reads),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
