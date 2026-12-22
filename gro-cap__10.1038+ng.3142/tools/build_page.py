#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, protocol_graph_panels, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "gro-cap.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    source = graph.materials['nuclei']
    workflow = Workflow(MolecularState(source.label, tuple(source.state.rows())), track_graph=False)
    for endpoint, label, note in (
        ('enriched_runon', 'Extend and recover BrU-labelled nascent RNA',
         'Engaged polymerases incorporate BrU in the run-on. The label enables the first affinity capture.'),
        ('twice_enriched_rna', 'Ligate RA3 and recover run-on RNA',
         'RNA ligase joins the 3′ adapter before the second BrU capture and any cap selection.'),
        ('extract_phosphatase_recovered', 'Select against uncapped RNA 5′ ends',
         'Terminator degrades RNAs bearing a 5′ monophosphate. Antarctic phosphatase removes '
         'remaining exposed 5′ phosphates.'),
        ('extract_tap_recovered', 'Expose a ligatable 5′ phosphate at capped ends',
         'TAP removes the cap. The separate no-TAP aliquot measures background.'),
        ('fully_ligated_enriched', 'Ligate RA5 at the RNA start',
         'RA5 joins the revealed 5′ phosphate, and the third BrU capture recovers the adapted transcripts.'),
        ('library_cdna', 'Copy the double-adapted RNA',
         'The compatible RTP binds RA3. Continued extension copies the RNA start and the ligated RA5.'),
        ('library_rna_free_cdna', 'Digest the RNA template',
         'The RNA digestion leaves the first-strand DNA available for PCR.'),
        ('library_amplified', 'Complete both library ends by PCR',
         'RP1 binds copied RA5 and contributes P5. The compatible RPI binds its daughter and adds P7 '
         'and the example index slot.'),
        ('library_library', 'Recover the sequenced duplex from PAGE',
         'The selected gel fraction is eluted, extracted and precipitated before sequencing.'),
    ):
        output = graph.materials[endpoint]
        workflow.react(label, output.state.rows(), name=output.label, note=note)
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Select capped 5′ ends from nascent run-on RNA to map initiation at promoters and '
        'enhancers. <a href="https://doi.org/10.1038/ng.3142">Core et al. (2014)</a>.</p>',
        info('Core et al. follow Kruesi’s cap-selection workflow. The duplex shows a compatible '
             'Illumina Small RNA primer family for the subsequently delegated RT and PCR. '
             'The original experiments’ primer and index assignments remain open.'),
        '<h2>Retained molecular route</h2>',
        workflow_panel(workflow, cls='long'),
        '<details><summary>Full run-on, extraction and library workup</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '</details>',
        '<details><summary>Adapter and primer orders and reciprocal PCR contacts</summary>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        AnnotationSlot.INTRO,
        SequencingReadout(
            'library_library', caption='Inferred Illumina Small RNA reference duplex for TAP+ GRO-cap',
            note='The inferred Read 1 contact enters immediately after RA5, at the first transcribed '
                 'base. The example uses a six-base RPI index slot.',
            reads=(SourceRead('Read 1', None, 'Nascent RNA start and downstream transcript sequence. '
                              'Reads were trimmed to 30 bases before mapping.', 'include'),),
        ),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
