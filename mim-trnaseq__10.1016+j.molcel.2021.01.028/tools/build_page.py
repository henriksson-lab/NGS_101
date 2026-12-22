#!/usr/bin/env python3
"""Build the native mim-tRNAseq readout and retained library route."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "mim-trnaseq.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    plan = graph.sequencing["loaded_library"]
    library = plan.library
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        sp.diagram(library, plan.primers, caption=M.FINAL_CAPTION),
        info("The ten-base ligation-adapter segment identifies the sample in read "
             "processing. The six-base PCR index belongs to a separate physical site. "
             "Recovered tRNA sequence and its substitution patterns inform analysis "
             "of native tRNA and modified positions."),
        '<h2>From the barcoded tRNA 3′ end to the indexed cDNA library</h2>',
        info("The representative I1 adapter joins the tRNA 3′ end. Primer-dependent "
             "TGIRT copies the adapter and tRNA. Size-selected cDNA circularizes "
             "before PCR. The displayed first-copy contact follows a continuous DNA "
             "interval within the circle; its nonnucleotide spacer remains in the physical template."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("adapted_trna", "native_trna"),
            ("full_length_cdna", "clean_trna"),
            ("excised_cdna", "full_length_cdna"),
            ("circular_cdna", "sized_cdna"),
            ("amplified", "pcr_aliquot"),
            ("library_gel_band", "post_pcr_eluate"),
        )),
        '<details><summary>Sequencing-primer sites on the I1 library</summary>',
        sp.section(library, plan.primers, required_roles=plan.required_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   unplaced_reads=plan.unplaced_reads, unassigned_roles=plan.unassigned_roles),
        '</details>',
        '<details><summary>I1 adapter and primer orders, spacer and variant scope</summary><seq>',
        *oligo_rows(M.oligos()), '</seq>', info(M.CAVEAT), '</details>',
        '<details><summary>Conditional PCR contact on the circular cDNA</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
