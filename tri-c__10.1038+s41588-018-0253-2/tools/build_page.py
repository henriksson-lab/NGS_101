from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, handoff_section, render_annotations

OUT = HERE.parent / "tri-c.html"


def render():
    graph = chem.protocol_graph()
    return "\n".join((
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From the sheared junction-bearing duplex to the captured library</h2>',
        '<p>Adapter ligation and PCR add the library ends before pooling. In each '
        'capture round, a viewpoint probe retains DNA on streptavidin beads. '
        'The washed bead-bound fraction feeds PCR. Round-one PCR products feed '
        'the second capture, and the recovered round-two products form the sequencing library.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(
                ("captured_round1", "recover_tailed_dna_eluate"),
                ("captured_round2", "amplified_capture_round1"),
                ("sequencing_library", "capture_round2_pcr_aliquot_1"),
            ),
        ),
        info('The 2018 detailed method names E7370 in its heading. Its separate end-repair, '
             'dA-tailing and ligation steps match the E6040 workflow from its materials list. '
             'The detailed method gives the capture-probe concentration per oligo, while the '
             'article gives a total pool concentration.'),
        SequencingReadout(
            "sequencing_library",
            note=chem.SEQUENCING_INTRO,
            caption=chem.FINAL_CAPTION,
            reads=(
                SourceRead("Read 1", "250 first experiment; 150 second", "One end of the concatemer", "include"),
                SourceRead("Read 2", "250 first experiment; 150 second", "Opposite end of the same concatemer", "include"),
            ),
            after_html="<p>A multiway call requires a viewpoint and at least two reporters "
                       "from one concatemer. The shearing coordinates identify PCR duplicates.</p>",
        ).render(graph),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<details><summary>Historical kit, probe and cleanup discrepancies</summary>',
        info(chem.CAVEAT), handoff_section(graph), '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
