#!/usr/bin/env python3
"""Build the default DMS-seq workflow and readout."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from seqprimers import read_spec, read_spec_table
from batch_page import oligo_rows
from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "dms-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan, = graph.sequencing.values()
    workflow = workflow_from_protocol_graph(
        graph, "library_library", stop_steps={"rna_size_precipitate"},
        omit_unchanged={"ligation_gel_elute", "ligation_gel_precipitate", "recover_stop_cdna"},
    )
    return "\n".join([
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>',
        info('Reverse-transcription stops in the selected yeast library report DMS accessibility. '
             '<a href="https://doi.org/10.1038/nature12894">Rouskin et al., Nature (2014)</a>.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>In the archived in-vivo yeast replicate, a single 50-base stored read '
        'starts at the end created by a reverse-transcription stop and reads toward the '
        'linker. The mapped stop reports accessibility of nearby RNA adenines and cytosines. '
        'Instrument cycles and index acquisition remain open.</p>',
        panel(graph.materials["library_submitted"].state.rows(),
              caption="INFERRED — sequenced interval in one PCR daughter"),
        '<details><summary>Deposited read lengths and linker read-through</summary>',
        read_spec_table([
            read_spec("Read 1", None, "Stop-derived sequence, followed by linker read-through on short inserts", "include"),
        ], "The SRR815612 archive reports one fixed 50-base stored read on HiSeq 2000."),
        '<p>Read 1 follows the lower strand’s 5′→3′ sequence from the stop-derived end toward '
        'the linker. In <a href="https://www.ebi.ac.uk/ena/browser/view/SRR815612">SRR815612</a>, '
        'reads extending through the linker also show a sequence that matches part of P7.</p>',
        sequencing_limitation(plan),
        '</details>',
        '<h2>From the recovered RNA fragment to a library of cDNA stops</h2>',
        '<p>The linker-tagged RNA and the new cDNA leave reverse transcription together. '
        'The gel band retains the stopped cDNA. That strand closes into a circle and supplies '
        'the stop-derived interval of the final PCR duplex.</p>',
        '<p class="caveat">The final published Methods and Figure 1a support 60–70 nt RNA '
        'and cDNA extensions 25–45 nt above the RT primer. The associated manuscript gives '
        '60–80 nt and 25–50 nt. The diagram follows the final article.</p>',
        workflow_panel(workflow),
        '<details><summary>Full yeast preparation and acquisition workflow</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "library_submitted")),
        '</details>',
        '<details><summary>RNA outside the selected gel band and original cDNA circles</summary>',
        panel(graph.materials["cdna_size_excluded"].state.rows(),
              caption="RNA–DNA-linker template outside the selected cDNA fraction"),
        '<p>PCR copies the circularized cDNA. The later fate of the original circles remains open.</p>',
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
