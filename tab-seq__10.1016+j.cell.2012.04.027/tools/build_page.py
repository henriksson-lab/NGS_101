#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, assemble_page
OUT=H.parent/"tab-seq.html"
protocol_graph = chem.protocol_graph
HANDLING = frozenset({'glucose_cleanup', 'biospin', 'qiagen', 'wgbs_gel', 'allocate_qpcr',
                      'purify_pcr_library', 'allocate_final_qpcr',
                      'submit_h1_library'})


def render() -> str:
    graph = chem.protocol_graph().require_publishable()
    return assemble_page(graph, (
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<p>βGT first protects 5hmC as 5gmC. mTet1 then oxidizes 5mC to 5caC, so bisulfite '
        'converts both unmodified C and oxidized 5mC to uracil while 5gmC is retained. After PCR, '
        'C at an informative CpG reports original 5hmC and T reports original C or 5mC. The H1 '
        'library carries methylated TruSeq adapters ligated before conversion. '
        '<a href="#sequencing-readout">Jump to sequencing readout</a>.</p>',
        info('INFERRED — ' + chem.CAVEAT),
        '<p>The displayed CpG is an inferred hg18 reference window near POU5F1. Each strand '
        'shows one possible original modification state at that site.</p>',
        '<h2>From sonicated H1 DNA to the sequenced library</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'h1_submission', omit_unchanged=HANDLING),
                       caption='H1 genomic DNA through protection, oxidation, adapter ligation, '
                               'bisulfite conversion and PCR'),
        '<details><summary>Full H1 preparation with cleanups, qPCR aliquots and material outcomes</summary>',
        protocol_graph_panels(graph), '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        SequencingReadout('h1_submission',
                          caption='INFERRED — TruSeq single-index library and read directions'),
        '<p>Read 1 and Read 2 cover converted genomic DNA from the two ends of each fragment. '
        'At an informative CpG, retained C reports protected 5hmC and T reports converted C or '
        '5mC. Incomplete protection or conversion can affect those calls. The published Extended '
        'Experimental Procedures report 2 × 101 sequencing; both deposited H1 runs store 50 bases '
        'for each mate.</p>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>', '</main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
