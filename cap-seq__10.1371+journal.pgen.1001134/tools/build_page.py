#!/usr/bin/env python3
from dataclasses import replace
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
from chemdraw import workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page, deposited_read_layouts

OUT=H.parent/"cap-seq.html"


def render_private():
    graph = chem.protocol_graph()
    reference = graph.materials["amplified"].chemical_state
    primer = chem.sp.TRUSEQ['R1']
    first_read = chem.sp.diagram(
        reference, (replace(primer, min_anneal=len(primer.seq)),),
        caption='INFERRED — legacy PE Read 1 direction on the reference amplicon',
    )
    return assemble_page(graph, (
        head(chem.TITLE),
        f'<main class="wrap"><h1>{chem.TITLE}</h1>',
        f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        info('One Read 1 maps a genomic fragment retained by CXXC capture of clustered '
             'unmethylated CpGs in human blood DNA. The five single-end runs '
             'of GSM535953 contain fixed deposited lengths of 36–72 bases. Published Table S1 '
             'records five lanes across three replicates; the individual lane-to-run '
             'assignment, acquisition mask and loaded primer remain open.'),
        first_read,
        '<h2>Native enriched library preparation</h2>',
        info('INFERRED — the legacy paired-end adapter in the ligation-ready view follows '
             'the cited Skene method and the vendor oligo table. The mapped CAP library uses '
             'one read. Its historical stock and occupied primer sites remain open.'),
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
        '<details><summary>Archived read lengths</summary>',
        chem.sp.read_spec_table((chem.sp.read_spec(
            'Read 1', None, 'Genomic sequence from CXXC-retained human blood DNA', 'include'),),
            'The archived lengths describe the deposited sequence for each run.'),
        deposited_read_layouts(graph.sequencing['acquired_library']),
        '</details>',
        '<details><summary>Defining and cited library methods</summary>',
        info(chem.SOURCE),
        info(chem.CAVEAT),
        '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_private(), encoding="utf-8")
    print(f"wrote {OUT}")
