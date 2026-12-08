#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations
from seqprimers import read_spec_table

OUT = HERE.parent / "scm-t-seq.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    dna_caption = chem.FINAL_LIBRARIES[1][3]
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<p>The transcriptome and DNA methylome libraries come from the same cell and are sequenced in separate pools.</p>',
        '<h3>DNA methylome library</h3>',
        read_spec_table(chem.READ_SPECS["DNA methylome library"],
                        "C/T calls report genomic methylation. The first-read prefix includes six random-priming bases."),
        panel(duplex_rows(chem.DNA, label="methylome",
                          unpaired=tuple(seg.name + "'" for seg in chem.DNA if seg.is_role_token())),
              cls="long", caption=dna_caption),
        '<h3>RNA library</h3>',
        read_spec_table(chem.READ_SPECS["RNA library"],
                        "The paired reads cover opposite ends of transcript-derived cDNA."),
        '<h2>Copy bisulfite-treated DNA and recover the indexed methylome library</h2>',
        info("Oligo(dT) beads capture the RNA, and the genomic DNA is recovered from the liquid. "
             "The methylome library carries primer-derived, non-genomic DNA alongside the genomic library."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "dna_final_library", stop_steps={"dna_recovery"}), cls="long"),
        '<details><summary>Independent bead-captured RNA library</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "rna_sequencing_pool", stop_steps={"separate"}), cls="long"), '</details>',
        '<details><summary>Complete preparation, pool allocation and other material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>RNA library regions, oligo orders and primer evidence</summary>',
        panel(duplex_rows(chem.RNA, label="RNA library",
                          unpaired=tuple(seg.name + "'" for seg in chem.RNA if seg.is_role_token())),
              cls="long", caption=chem.FINAL_LIBRARIES[0][3]),
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        info(chem.CAVEAT),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
