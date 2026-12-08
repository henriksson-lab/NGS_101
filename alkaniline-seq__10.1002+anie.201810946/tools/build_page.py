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

OUT = HERE.parent / "alkaniline-seq.html"


def render():
    graph = chem.protocol_graph()
    plan = graph.sequencing["library"]
    return assemble_page(graph, (
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<p>AlkAniline-seq locates susceptible bases in endogenous yeast RNA by '
        'sequencing the downstream fragments released by cleavage.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec("Read 1", None, "First mapped base at N+1 reports cleavage at N",
                         plan.read_uses["Read 1"]),
        ], "The historical cycle count and loaded primer remain unassigned. Other abasic-lesion "
           "sources can produce the same cleavage signal."),
        panel([strand_row(plan.library), *annotation_rows(plan.library)], cls="long",
              caption="Regional library strand. The graph places the first mapped insert base "
              "one nucleotide downstream of the susceptible site. The shown 3′ adapter is inferred "
              "from a kit reference. Exact outer arms and index remain open."),
        '<h2>How cleavage selects RNA for sequencing</h2>',
        '<p>Background RNA ends are dephosphorylated before cleavage. The new 5′ phosphate '
        'on a downstream fragment allows selective 5′ adapter attachment. Reverse transcription '
        'and PCR preserve that fragment boundary in the library.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True, first_view=(
            ("dephosphorylated", "alkali_rna"), ("cleaved", "dephosphorylated"),
            ("selected_rna", "cleaved"), ("cdna", "selected_rna"), ("library", "cdna"),
        )),
        '<details><summary>Oligos, kit comparator and original source limitations</summary>',
        f'<p>{chem.CAVEAT}</p><p>{chem.SEQUENCING_INTRO}</p>',
        '<ul>' + ''.join(f'<li>{oligo}</li>' for oligo in chem.oligos()) + '</ul>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING,
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
