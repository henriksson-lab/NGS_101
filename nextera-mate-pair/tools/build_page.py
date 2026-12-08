#!/usr/bin/env python3
"""Build the Nextera mate-pair junction and its sequencing readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import nextera_mate_pair as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import PrimerBindingSection, assemble_page

OUT = HERE.parent / "nextera-mate-pair.html"


def render() -> str:
    graph = M.protocol_graph()
    terminal = "normalized_library"
    plan = graph.sequencing[terminal]
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table((
            sp.read_spec("Read 1", None, "Original right genomic end in the drawing", "include"),
            sp.read_spec("Read 2", None, "Original left genomic end in the drawing", "include"),
            sp.read_spec("Index 1 (i7)", None, "Six-base TruSeq Set A sample index", "demultiplex"),
        ), "Illumina describes paired-end analysis and a single-index workflow. "
           "The kit specifies no executed cycle recipe."),
        panel(duplex_rows(plan.library, label="one junction-spanning library"), cls="long",
              caption=M.FINAL_CAPTION),
        '<p>The reads enter from opposite ends of the short library molecule. '
        'Their genomic portions map outward (RF) on the original long molecule when the '
        'junction lies between the reads. A read can also enter the junction sequence, '
        'which the vendor’s analysis trims.</p>',
        '<h2>How the distant ends become neighbors</h2>',
        '<p>The blunt circle joins the original right end to the original left end. '
        'A short shear fragment retains the two adjacent tags at that junction. '
        'Streptavidin selects the tagged fragment, which enters single-index TruSeq library preparation.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("circles", "long_fragments"),
            ("captured", "linear_removal_stopped"),
            ("pcr_tube", "captured"),
        )),
        '<details><summary>Single-junction products, carryover and gel-plus preparation</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>TruSeq primer placements and index handling</summary>',
        PrimerBindingSection(terminal, "TruSeq read and index primer sites",
                             "Primer placement on the duplicated-junction template",
                             intro_html=M.SEQUENCING_INTRO, show_read_content=False),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
