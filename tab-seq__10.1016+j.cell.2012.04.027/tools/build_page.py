#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
from chemdraw import MolecularState, Workflow, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import deposited_read_layouts, render_annotations
from seqprimers import read_spec_table
OUT=H.parent/"tab-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan = graph.sequencing['h1_submission']
    states = graph.materials
    start = states['fragmented']
    controls = tuple(name for name in start.state.strands if name.startswith('independent spike-in'))
    route = Workflow(MolecularState('Fragmented H1 DNA — conditional CpG states on the reference locus',
                                    tuple(start.state.rows(omit=controls))), track_graph=False)
    for key, label, note in (
        ('protected', 'Glucosylate 5hmC to protect it', 'The glucose-bearing base remains on the original DNA.'),
        ('oxidized', 'Oxidize 5mC to 5caC', 'The protected 5gmC still occupies the original CpG site.'),
        ('wgbs_ligated', 'Prepare the fragment ends and attach methylated adapters',
         'The historical adapter orders and junctions remain open.'),
        ('converted', 'Convert exposed C and 5caC to uracil with bisulfite',
         'The original protected 5gmC remains physically distinct from uracil.'),
        ('purified_library', 'Copy the converted bases by PCR and recover the library',
         'The daughter sequence records ordinary C at the original protected site and T after conversion.'),
    ):
        output = states[key]
        route.react(label, output.state.rows(omit=controls), name=output.label, note=note)
    return '\n'.join([
        head(chem.TITLE), '<div class="wrap">', f'<h1>{chem.TITLE}</h1>',
        info(chem.SOURCE), info('Private preview. The study oligo orders remain under review.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The H1 sample uses paired-end reads of converted genomic DNA. At an informative '
        'site, retained C reports protected 5hmC and T reports converted C or 5mC. '
        'Incomplete conversion can affect those calls. Both deposited H1 runs store '
        '50 bases for each mate.</p>',
        read_spec_table(chem.READ_SPECS, plan.limitation),
        '<p>The displayed sequence is an inferred hg18 reference window near POU5F1. '
        'Its CpG before treatment is shown under each possible chemical state.</p>',
        '<h2>From the genomic CpG site to the copied library</h2>', workflow_panel(route),
        '<details><summary>Matched stored H1 read lengths</summary>',
        deposited_read_layouts(plan), '</details>',
        '<details><summary>Full H1 library preparation, controls and material outcomes</summary>',
        protocol_graph_panels(graph, private_preview=True), '</details>',
        '<details><summary>Reference reaction and end-geometry diagrams</summary>',
        info(chem.CAVEAT),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '</details>', f'<p><a href="{chem.NOTES}">Research notes</a></p>', '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
