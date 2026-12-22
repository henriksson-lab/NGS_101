#!/usr/bin/env python3
from pathlib import Path
from page_parts import preamble, protocol_graph as sci_atac_graph, two_oligos
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import PrimerBindingSection, assemble_page
import sciatac
import seqprimers as sp

OUT = Path(__file__).resolve().parents[1] / "sci-atac-seq.html"


def protocol_graph():
    return sci_atac_graph(sciatac.SCI15)


def render() -> str:
    graph = protocol_graph()
    plan = graph.sequencing["sequencing_library"]
    route = workflow_from_protocol_graph(
        graph, "sequencing_library",
        omit_unchanged=frozenset({"stop_tagmentation", "allocate_qc", "prepare_loading"}),
    )
    return assemble_page(graph, [
        head("Original sci-ATAC-seq library chemistry"),
        preamble(sciatac.SCI15, complete=True, caveat=""),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 and Read 2 sequence 51 bases from opposite ends of a '
        'tagmented genomic fragment. Mapped fragments identify accessible '
        'chromatin. The combined Tn5 and PCR barcode pairs group fragments '
        'from the same candidate nucleus. Index 1 starts with the Tn5 i7 barcode '
        'before crossing 27 fixed bases to the PCR i7 barcode. The inferred '
        'Index 2 path starts with PCR i5 and crosses 21 fixed bases to the '
        'Tn5 i5 barcode.</p>',
        sp.diagram(plan.library, plan.primers,
                   caption="Representative early 8-base PCR-index library with "
                           "conditional Index 2 entry from the flow-cell P5 oligo"),
        '<p>The example uses the standard Nextera PCR barcode layout from the first '
        'three experiments. The 2015 supplement and the Adey 2014 and Amini 2014 '
        'methods it cites print no Index 2 primer and do not state the index-read '
        'cycle counts. The drawing therefore starts Index 2 at the flow-cell P5 oligo, '
        'as in the MiSeq forward-strand workflow (inferred). Later experiments used '
        '10-base PCR barcodes.</p>',
        AnnotationSlot.INTRO,
        '<h2>From indexed tagmentation to the recovered library</h2>',
        '<p>Indexed tagmentation adds the first-well barcode pair. Nuclei are '
        'then pooled and redistributed. Gap fill prepares the ends, and '
        'second-well PCR adds the other barcode pair. The pooled PCR products '
        'are recovered by column cleanup.</p>',
        workflow_panel(route, caption="One tagmented fragment through both indexing rounds"),
        '<details><summary>Full preparation, diagnostic aliquots and other material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Oligo orders, delegated chemistry and source correction</summary>',
        two_oligos(sciatac.SCI15),
        info('Amini et al. 2014 supplies the Tn5 architecture and delegated '
             'Tn5 release, gap fill and PCR mix. The '
             '<a href="https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fng.3119/MediaObjects/41588_2014_BFng3119_MOESM2_ESM.xlsx">corrected Supplementary Table 4</a> '
             'restores the first five indexed Tn5 oligos. The 2015 supplement does '
             'not list which Tn5 and PCR index members each experiment used. Adey et al. and Amini et al. supply the '
             'referenced custom sequencing setup.'),
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<details><summary>Read table and detailed sequencing-primer placement</summary>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, read_length_basis=plan.read_length_basis),
        PrimerBindingSection("sequencing_library", "Sequencing", "MiSeq v2 custom readout",
                             show_read_content=False),
        '</details></div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")

