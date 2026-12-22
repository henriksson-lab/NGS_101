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
from protocol_views import SequencingReadout, assemble_page

OUT = HERE.parent / "pseudo-seq.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    source = graph.materials['input']
    workflow = Workflow(MolecularState(source.label, tuple(source.state.rows())), track_graph=False)
    for endpoint, label, note in (
        ('fragment_product', 'Fragment yeast total RNA',
         'Zinc hydrolysis produces RNA fragments for the selected treated library.'),
        ('reverse_cmc_product', 'Derivatize RNA and retain Ψ–CMC',
         'Alkaline reversal removes the U and G adducts. The separate −CMC library measures background stops.'),
        ('precipitate_rna_size_recovered', 'Repair RNA ends and retain a short gel fraction',
         'PNK and CIP expose the 3′ hydroxyl. Denaturing PAGE narrows the RNA fragment lengths.'),
        ('precipitate_ligated_recovered', 'Ligate the 3′ adapter',
         'The inferred adenylated donor seals to the repaired RNA. Its terminal ddC remains in the adapter.'),
        ('rt_primed', 'Anneal the phosphorylated RT primer',
         'The primer contacts the adapter, including its ddC base. Both iSp18 spacers stay in the primer tail.'),
        ('precipitate_cdna_recovered', 'Copy RNA and recover truncated cDNA',
         'AMV reverse transcription stops before the Ψ–CMC adduct. Gel selection retains shortened cDNAs.'),
        ('circle_product', 'Close the stop-defined cDNA with CircLigase',
         'The cDNA 3′ hydroxyl joins the RT primer’s 5′ phosphate.'),
        ('library_amplified', 'Amplify across the closure and add the sample index',
         'The forward primer copies the closure and the RT-binding arm along the DNA arc. '
         'The indexed primer binds its daughter and supplies P7. The copied arc excludes both spacers.'),
        ('loaded_library', 'Recover and submit the duplex',
         'Gel recovery and precipitation retain the library for HiSeq 2000 sequencing.'),
    ):
        output = graph.materials[endpoint]
        rows = output.state.rows() if hasattr(output.state, 'rows') else output.state
        workflow.react(label, rows, name=output.label, note=note)
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p>Map pseudouridine in endogenous RNA by comparing reverse-transcription '
        f'stops in separate treated and mock libraries. {chem.SOURCE}</p>',
        info(chem.CAVEAT),
        '<h2>Retained molecular route</h2>',
        workflow_panel(workflow, cls='long'),
        '<details><summary>Full yeast preparation and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '</details>',
        '<details><summary>Printed oligos and indexed PCR contact</summary>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        SequencingReadout(
            'loaded_library', caption='Inferred PCR duplex from circularized yeast cDNA',
            note='The mapped 5′ read end reports the stop-defined cDNA boundary. Enrichment one '
                 'nucleotide 3′ of a candidate uridine over the separate mock library supports a '
                 'Ψ-dependent stop. The six-base PCR sample index is a separate interval.',
        ),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
