#!/usr/bin/env python3
"""Build the CapTrap-seq readout and retained molecular workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "captrap-seq.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    ont = graph.sequencing["loaded_ont_library"]
    pacbio = graph.sequencing["loaded_pacbio_library"]
    readout = sp.read_spec_table((
        sp.ReadContent(ont.acquired_roles[0], "not fixed",
                       "Basecalled transcript cDNA from MinION R9.4", sp.READ_USES["include"]),
        sp.ReadContent(pacbio.acquired_roles[0], "unassigned",
                       "SMRTbell cDNA from Sequel I or II", sp.READ_USES["include"]),
    ), "The two platforms use separately prepared aliquots of the shared LA-PCR cDNA.")
    parts = [head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
             f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
             f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
             '<h2 id="sequencing-readout">Sequencing readout</h2>', readout,
             info("Both platforms read enriched transcript cDNA. The shared cDNA contains "
                  "an eight-base UMI introduced next to the linker at the cap-derived end. "
                  "The platform drawings show the retained cDNA interval."),
             '<h3>MinION R9.4 library</h3>',
             panel(graph.materials["library"].state.rows(),
                   caption="Retained cDNA interval; historical motor-adapter geometry remains open"),
             sequencing_limitation(ont),
             '<h3>Sequel I or II library</h3>',
             panel(graph.materials["pacbio_library"].state.rows(),
                   caption="Retained cDNA interval within the inferred SMRTbell library class"),
             sequencing_limitation(pacbio),
             '<h2>From cap-complete hybrids to long-read libraries</h2>', info(M.SUMMARY),
             info("The linker pairing fixes the inferred strand directions. Native cDNA "
                  "terminal bases remain open."),
             protocol_graph_panels(graph, collapse_precursors=True, first_view=(
                 ("rna_cdna_hybrid", "rna"),
                 ("captured_hybrids", "biotinylated_hybrids"),
                 ("five_linked_cdna", "concentrated_released_cdna"),
                 ("doubly_linked_cdna", "concentrated_first_linker"),
                 ("processed_linkers", "recover_second_linker_kept"),
                 ("ds_cdna", "recover_processed_linkers_kept"),
                 ("la_pcr_product_1", "first_la_pcr_input"),
                 ("library", "enriched_cdna"),
                 ("pacbio_library", "pacbio_cdna_aliquot"),
             )),
             render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
             '<details><summary>CapTrap-seq oligo orders</summary><seq>',
             *oligo_rows(M.oligos()), '</seq></details>',
             '<details><summary>MinION and Sequel library preparation provenance</summary>',
             info(M.SEQUENCING_ENDING), '</details>', '</div>']
    return "\n".join(parts)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
