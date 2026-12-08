from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations
from seqprimers import read_spec_table

OUT = HERE.parent / "tri-c.html"


def render():
    graph = chem.protocol_graph()
    library = graph.sequencing["sequencing_library"].library
    rows = duplex_rows(library, label="library",
                       unpaired=tuple(part.name + "'" for part in library if part.is_role_token()))
    return "\n".join((
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The two mates read opposite ends of one sonicated NlaIII concatemer. '
        'A multiway call requires a viewpoint and at least two reporters on that '
        'molecule. The shearing coordinates identify PCR duplicates. '
        'The reported sample-index role distinguishes pooled libraries.</p>',
        read_spec_table(chem.READ_SPECS, chem.SEQUENCING_INTRO),
        panel(rows, cls="long", caption=chem.FINAL_CAPTION),
        info('The 2018 detailed method lists two different kit identifiers and gives '
             'probe concentration per oligo, while the article gives a total pool '
             'concentration. Historical adapter and index assignments remain open.'),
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
                ("post_capture_cleanup_round2_replicate1_kept", "capture_round2_pcr_aliquot_1"),
            ),
        ),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<details><summary>Historical kit, probe and cleanup discrepancies</summary>',
        info(chem.CAVEAT), handoff_section(graph), '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
