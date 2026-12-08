#!/usr/bin/env python3
"""Build the paired-end CAGEscan readout and retained library route."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "cagescan.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    plan = graph.sequencing["ga2_ready_library"]
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS),
        panel(duplex_rows(library, label="CAGEscan library", unpaired=unpaired),
              caption=M.FINAL_CAPTION),
        info("Read 1 maps the cap-proximal end after the inline template-switch barcode. "
             "Read 2 maps the random-primed downstream site. Each aligned pair therefore "
             "links a transcription start to a downstream position in that cDNA. "
             "The original Genome Analyzer II uses the custom primer pair from Table 8. "
             "Native primer placement and exact acquired cycles remain open."),
        '<h2>From cap-proximal template switching to the paired-end library</h2>',
        info("Random-primed cDNA copies the template-switch oligo near the cap. "
             "Semi-suppressive PCR favors the retained cDNA class. A second PCR "
             "replaces the semi-suppressive ends with paired-end library arms. "
             "Independently barcoded libraries are pooled after production."),
        info("The publisher corrected the concentration units for both PCR primer mixes "
             "from millimolar to nanomolar. The reactions follow the corrected units."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("switched", "rna"),
            ("semi_pcr_product", "production1"),
            ("adapter_pcr_product", "production2"),
            ("multiplexed_library", "adjusted_library"),
        )),
        '<details><summary>Publisher correction to primer concentration units</summary>',
        AnnotationSlot.INTRO, '</details>',
        '<details><summary>Printed CAGEscan oligos and end-assembly limits</summary><seq>',
        *oligo_rows(M.oligos()), '</seq>', info(M.CAVEAT), info(plan.limitation),
        AnnotationSlot.SEQUENCING, '</details>',
        '<details><summary>Semi-suppressive PCR products and candidate replacement contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
