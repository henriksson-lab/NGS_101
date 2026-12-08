#!/usr/bin/env python3
"""Build the default DMS-seq workflow and readout."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from seqprimers import read_spec, read_spec_table
from batch_page import oligo_rows
from chemdraw import MolecularState, Workflow, panel, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "dms-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan, = graph.sequencing.values()
    rna = graph.materials["rna_size_recovered"].state
    workflow = Workflow(MolecularState("Recovered 60–70 nt RNA fragments", tuple(rna.rows())),
                        track_graph=False)
    for material, title in (
        ("repair_product", "The RNA 3′ ends are dephosphorylated"),
        ("ligate_product", "Linker-1 joins the RNA 3′ end"),
        ("rt_product", "RT produces stop-defined cDNA alongside the tagged RNA"),
        ("recovered_stop_cdna", "The gel-selected fraction retains the stopped cDNA"),
        ("circle_product", "The selected cDNA closes into a circle"),
        ("library_library", "INFERRED — adapter-bearing PCR daughters"),
    ):
        workflow.react(title, graph.materials[material].state.rows())
    return "\n".join([
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>',
        info('Reverse-transcription stops in the selected yeast library report DMS accessibility. '
             '<a href="https://doi.org/10.1038/nature12894">Rouskin et al., Nature (2014)</a>.'),
        '<h2>Sequencing readout</h2>',
        read_spec_table([
            read_spec("Read 1", None, "Stop-derived sequence, followed by linker read-through on short inserts", "include"),
        ], "In-vivo yeast replicate 1 on HiSeq 2000. All 4,096 sampled deposited reads are 50 bases."),
        '<p>Read 1 follows the lower strand’s 5′→3′ sequence from the stop-derived end toward '
        'the linker. In <a href="https://www.ebi.ac.uk/ena/browser/view/SRR815612">SRR815612</a>, '
        'reads extending through the linker also show a sequence that matches part of P7.</p>',
        panel(graph.materials["library_submitted"].state.rows(),
              caption="INFERRED — sequenced interval in one PCR daughter"),
        sequencing_limitation(plan),
        '<h2>Library preparation</h2>',
        '<p class="caveat">The final published Methods and Figure 1a support 60–70 nt RNA '
        'and cDNA extensions 25–45 nt above the RT primer. The associated manuscript gives '
        '60–80 nt and 25–50 nt. The diagram follows the final article.</p>',
        workflow_panel(workflow),
        '<details><summary>Full yeast preparation and acquisition workflow</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "library_submitted")),
        '</details>',
        '<details><summary>Other material outcomes</summary>',
        '<p>The RNA–linker template is still present alongside the first-strand DNA at reverse '
        'transcription. The selected gel band recovers the cDNA. PCR copies that circularized '
        'template. The later fate of the original circles remains open.</p>',
        panel(graph.materials["pcr_original_circles"].state.rows(),
              caption="Possible original circles after PCR"),
        '</details>',
        '<details><summary>Linker order and research notes</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
