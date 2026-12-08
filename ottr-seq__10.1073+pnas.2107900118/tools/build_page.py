#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from chemdraw import annotation_rows, panel, protocol_graph_panels, strand_row
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "ottr-seq.html"


def render():
    graph = chem.protocol_graph()
    plan = graph.sequencing["library_for_sequencing"]
    return assemble_page(graph, (
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<p>The published universal-adapter preparation captures endogenous human small RNAs, '
        'including those from cells and extracellular vesicles. Its two template transitions '
        'place adapter-derived regions on opposite sides of the cDNA.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(chem.READ_SPECS, chem.SEQUENCING_INTRO),
        panel([strand_row(plan.library), *annotation_rows(plan.library)], cls="long",
              caption="Regional, primer-oriented library strand. The R2-derived side is "
              "primer-proximal and the R1-derived side comes from the terminating template. "
              "Exact primer entry sites and index identities remain open."),
        '<h2>How the retained cDNA gets both library ends</h2>',
        '<p>The first template transition copies the RNA from its 3′ end. '
        'The next copies the terminating adapter template at the opposite cDNA end. '
        'Indexing PCR completes the library.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True, first_view=(
            ("first_copy", "ddntp_depleted"), ("dual_adapter_cdna", "first_copy"),
            ("amplified_library", "pcr_input"),
        )),
        '<details><summary>Adapter evidence and the selected universal-adapter branch</summary>',
        f'<p>{chem.CAVEAT}</p>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING,
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
