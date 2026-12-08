#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import gt_seq as chem
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations
from seqprimers import read_spec_table

OUT = HERE.parent / "g-t-seq.html"


def render_page():
    graph = chem.protocol_graph()
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<p>The transcriptome and genome are sequenced as separate Nextera XT libraries '
        'from the same cell. The 2015 methods report HiSeq 2500 fast mode or MiSeq.</p>',
        *(f'<h3>{heading}</h3>' + read_spec_table(specs, chem.READ_SPECS_NOTE[heading])
          for heading, specs in chem.READ_SPECS.items()),
        '<h3>Representative Nextera XT end of the transcriptome library</h3>',
        panel(duplex_rows(chem.RNA, label="transcriptome",
                          unpaired=tuple(seg.name + "'" for seg in chem.RNA if seg.is_role_token())),
              cls="long", caption="INFERRED — the shared mosaic end is resolved. "
              "Native insert junctions, primer contacts and indexes remain open."),
        '<h2>Capture mRNA while recovering genomic DNA separately</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, "retained_rna_beads"), cls="long"),
        '<h2>Make and index the transcriptome library</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "switched", stop_steps={"wash_rna_beads"}), cls="long"),
        info("The defining 2015 template-switch oligo has AC immediately upstream of its "
             "riboguanosines. The separate 2016 protocol specifies ACAT at that position."),
        info("ISPCR amplification supplies the cDNA duplexes for Nextera XT."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "rna_library", stop_steps={"rna_cleanup"}), cls="long"),
        '<details><summary>Independent genomic DNA and Nextera XT library</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "dna_submitted_pool", stop_steps={"separate"}), cls="long"),
        '</details>',
        '<details><summary>Complete separation, preparation and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Genome library region, oligo orders and source limits</summary>',
        panel(duplex_rows(chem.DNA, label="genome",
                          unpaired=tuple(seg.name + "'" for seg in chem.DNA if seg.is_role_token())),
              cls="long", caption=chem.FINAL_LIBRARIES[1][3]),
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        info(chem.CAVEAT),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
