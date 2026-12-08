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

OUT = HERE.parent / "dart-seq.html"


def render():
    graph = chem.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    return assemble_page(graph, (
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<p>The original human-cell assay uses C-to-U marks near methylated adenosines in '
        'endogenous RNA. The directional library preserves the strand information '
        'needed to locate those marks.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(chem.READ_SPECS, chem.SEQUENCING_ENDING),
        panel([strand_row(plan.library), *annotation_rows(plan.library)], cls="long",
              caption="Inferred Read 1 arm from the NEBNext adapter family. "
              "After reverse-complementing the directional reads, a reference cytidine "
              "appears as T in DNA sequence at an RNA C-to-U mark. "
              "The historical primer, sample index and index cycles remain open."),
        '<h2>How the directional library records RNA marks</h2>',
        '<p>The diagram starts with the study’s marked total RNA. The inferred kit '
        'route copies RNA to first-strand cDNA, marks the second strand with dUTP, '
        'and installs the adapter-derived read arm. The PCR retains strand direction.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True, first_view=(
            ("first_cdna", "directional_kit_input"), ("directional_cdna", "first_cdna"),
            ("ligated_cdna", "kit_recovered_cdna"), ("opened_cdna", "ligated_cdna"),
            ("library", "opened_cdna_eluate"),
        )),
        '<details><summary>Vendor comparison and primer evidence</summary>',
        f'<p>{chem.CAVEAT}</p>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING,
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
