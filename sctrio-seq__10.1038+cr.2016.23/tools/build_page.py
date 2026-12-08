#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations
from seqprimers import read_spec_table

OUT = HERE.parent / "sctrio-seq.html"


def render_page():
    graph = chem.protocol_graph()
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<p>The published HiSeq 2000/2500 runs sequence paired 100-base reads from each library.</p>',
        *(f'<h3>{heading}</h3>' + read_spec_table(specs, chem.READ_SPECS_NOTE[heading])
          for heading, specs in chem.READ_SPECS.items()),
        '<h2>Build the nuclear library for methylation and copy-number analysis</h2>',
        info("MspI fragments from the nucleus receive premethylated adapters before bisulfite "
             "conversion. The Illumina reference shows only a representative adapter end. "
             "The study's full adapter orders and native primer contacts remain open."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "dna_library", stop_steps={"digest_mspi"}), cls="long"),
        '<p>The size-selected library proceeds to sequencing after qPCR detects both genomic loci.</p>',
        '<details><summary>Independent cytoplasmic transcriptome library</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "rna_loaded_library", stop_steps={"separate"}), cls="long"), '</details>',
        '<details><summary>Complete preparation and two-locus quality check</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Final library regions and conditional primer contacts</summary>',
        *(panel(duplex_rows(library, label=heading,
                            unpaired=tuple(seg.name + "'" for seg in library if seg.is_role_token())),
                cls="long", caption=caption)
          for heading, library, _primers, caption, _intro in chem.FINAL_LIBRARIES),
        info(chem.CAVEAT),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
