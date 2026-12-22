#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, assemble_page

OUT=H.parent/"cap-seq.html"


def render_private():
    graph = chem.protocol_graph().require_publishable()
    return assemble_page(graph, (
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        info(chem.SUMMARY + ' <a href="#sequencing-readout">Sequencing readout</a>.'),
        '<h2>Native enriched library preparation</h2>',
        info('INFERRED — adapter, PCR primer and sequencing primer bases follow the standard '
             'Illumina paired-end oligos for the adapter family named in the cited Skene method.'),
        AnnotationSlot.INTRO,
        workflow_panel(workflow_from_protocol_graph(
            graph, 'library', stop_steps={'recover_tailed', 'immobilize'},
            omit_unchanged={'wash_pcr', 'purify_pcr'})),
        '<details><summary>Source DNA end preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'clean_tail')),
        '</details>',
        '<details><summary>CXXC capture matrix preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'immobilized_cxxc')),
        '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        SequencingReadout('acquired_library',
                          caption='INFERRED — PE reference amplicon and Read 1 direction'),
        '<details><summary>Defining and cited library methods</summary>',
        info(chem.SOURCE),
        info(chem.CAVEAT),
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '</main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_private(), encoding="utf-8")
    print(f"wrote {OUT}")
