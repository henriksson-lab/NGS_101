#!/usr/bin/env python3
"""Build the NEBNext E6420 cellular RNA library and recommended readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import low_input_rna as M
from chemdraw import MolecularState, Workflow, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, assemble_page

OUT = HERE.parent / "nebnext-single-cell-low-input-rna.html"


def retained_route(graph):
    source = graph.materials['prepared_rna']
    workflow = Workflow(MolecularState(source.label, tuple(source.state.rows())), track_graph=False)
    for endpoint, label, note in (
        ('first', 'Copy polyadenylated cellular RNA',
         'The anchored dT primer contributes its fixed amplification handle to the cDNA.'),
        ('switched', 'Copy the template-switch oligo',
         'The illustrated cDNA has a terminal dC tract complementary to the TSO’s rG residues. '
         'Copying its DNA block supplies the second amplification handle.'),
        ('cdna_rebind_retained', 'Amplify cDNA with one primer species',
         'The primer contacts the copied TSO on the first strand and the copied RT handle on its '
         'daughter. Two bead recoveries supply the cDNA for fragmentation.'),
        ('tailed', 'Fragment, repair and dA-tail the cDNA',
         'The FS reaction produces a ligation-ready class with a 3′ dA at each end.'),
        ('ligated', 'Seal a hairpin adapter at each fragment end',
         'The E7335 terminal dT pairs with fragment dA. Ligation seals both strand junctions.'),
        ('ligation_pcr_aliquot', 'Open both hairpins and recover the adapted DNA',
         'USER removes the dU in each loop. Bead cleanup and elution supply the opened library to PCR.'),
        ('opened_single_strands', 'Separate the opened strands',
         'Initial PCR denaturation exposes the truncated 3′ adapter arms.'),
        ('index_pcr_product', 'Complete the library by indexed PCR',
         'Index 1 supplies P7 and i7. The universal primer binds its daughter and supplies P5.'),
        ('library', 'Recover the indexed library',
         'A final bead cleanup and analytical sampling leave the indexed duplex for sequencing.'),
    ):
        output = graph.materials[endpoint]
        rows = output.state.rows()
        workflow.react(label, rows, name=output.label, note=note)
    return workflow_panel(workflow, cls='long')


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<h2>From cellular RNA to the single-index library</h2>',
        retained_route(graph),
        '<details><summary>Full preparation and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '</details>',
        '<details><summary>cDNA PCR, fragment end repair and index PCR contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        SequencingReadout(
            'library', caption='E6420 library with the E7335 Index 1 example',
            note='Read 1 and Read 2 enter opposite ends of the fragmented cDNA. The compatible '
                 'i7 read of the selected Index 1 example is ATCACG. E6420 also allows a separate '
                 'dual-index oligo kit.',
        ),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
