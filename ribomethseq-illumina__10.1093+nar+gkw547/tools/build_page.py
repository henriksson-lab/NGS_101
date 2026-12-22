#!/usr/bin/env python3
"""Build the distinct paired-end and single-read Illumina RiboMethSeq readouts."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "ribomethseq.html"


def retained_route(graph):
    source = graph.materials['input']
    workflow = Workflow(MolecularState(source.label, tuple(source.state.rows())), track_graph=False)
    for endpoint, label, note in (
        ('hydrolyse_product', 'Partially hydrolyse yeast rRNA',
         'Cleavage exposes RNA ends while bonds immediately after 2′-O-methylated bases are protected.'),
        ('dephosphorylate_product', 'Expose a 3′ hydroxyl',
         'Antarctic phosphatase removes the 3′ phosphate left by hydrolysis.'),
        ('minelute_product', 'Add a 5′ phosphate',
         'T4 PNK transfers phosphate from ATP. MinElute recovery retains the end-repaired RNA.'),
        ('ligate_3_product', 'Seal the 3′ adapter to the RNA',
         'The preadenylated adapter joins the fragment 3′ hydroxyl.'),
        ('rt_primed_ligation_pool', 'Anneal the RT primer to the 3′ adapter',
         'The primer binds adapted RNA and sequesters surplus free 3′ adapter.'),
        ('ligate_5_product', 'Seal the 5′ adapter to the RNA',
         'The 5′ adapter’s hydroxyl joins the fragment’s repaired 5′ phosphate.'),
        ('rt_product', 'Copy across the fragment and 5′ adapter',
         'The adapter-bound primer supplies the first strand’s initial interval.'),
        ('pcr_library', 'Amplify the duplex and add the sequencing ends',
         'The SR PCR primer supplies P5. The indexed PCR primer binds its daughter and supplies P7 '
         'and the sample-index slot.'),
        ('library_pe75', 'Recover and pool the paired-end library',
         'The amplified RNA-derived interval survives library cleanup and pool loading. '
         'The study’s exact cleanup branch remains open.'),
    ):
        output = graph.materials[endpoint]
        workflow.react(label, output.state.rows(), name=output.label, note=note)
    return workflow_panel(workflow, cls='long')


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    parts = [
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        info("RNA 2′-O-methylation reduces alkaline cleavage immediately after the modified "
             "ribose. Read endpoints map the resulting fragment boundaries. Their depletion "
             "at a position supports an inferred modification site."),
        '<h2>From alkaline RNA cleavage to the paired-end library</h2>',
        info(M.CAVEAT),
        retained_route(graph),
        '<details><summary>Full library preparation and run branches</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '</details>',
        '<details><summary>E7330S adapter and primer orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details>',
        '<details><summary>Conditional E7330S PCR contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        SequencingReadout(
            'library_pe75',
            note='The inferred E7330S duplex represents the named kit branch with the reported '
                 'MiSeq setting for alkaline-fragmented yeast rRNA.',
            caption='Inferred E7330S duplex with both RNA cleavage boundaries',
            reads=(
                SourceRead('Read 1', 75, 'RNA 5′ cleavage boundary followed by the fragment sequence.', 'include'),
                SourceRead('Read 2', 75, 'RNA 3′ cleavage boundary followed by the reverse-complement '
                           'fragment sequence.', 'include'),
            ),
            after_html=info('The independent HiSeq 1000 run from yeast total RNA used one 50-base '
                            'read for RNA-end profiling. Read 1 supplies the 5′ boundary. A short '
                            'fragment can also supply the 3′ boundary after adapter trimming. '
                            'The historical kit assignment for that preparation remains open.'),
        ),
        '<details><summary>Earlier Ion Torrent implementation</summary>',
        info(M.ION_REFERENCE), '</details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p></div>',
    ]
    return assemble_page(graph, parts)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
