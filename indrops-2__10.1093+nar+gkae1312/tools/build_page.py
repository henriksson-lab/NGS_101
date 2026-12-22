#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "indrops-2.html"


def render() -> str:
    graph = chem.protocol_graph()
    ivt_readout = SequencingReadout(
        "ivt_loaded", caption="Inferred indexed IVT library before addition of the separate PhiX control",
        reads=(
            SourceRead("Read 1", 54, "Cell barcode blocks, linker and UMI", "extract"),
            SourceRead("Index 1 (i7)", 8, "Six-base sample index and two additional cycles", "demultiplex"),
            SourceRead("Read 2", "58 or more", "PE2-N6 priming hexamer followed by transcript sequence", "include"),
        ),
    )
    ts_readout = SequencingReadout(
        "ts_loading_prep", caption="Inferred indexed template-switching library",
        reads=(
            SourceRead("Read 1", 28, "Cell barcode at cycles 1–8 and 13–20, linker at 9–12 "
                       "and UMI at 21–28", "extract"),
            SourceRead("Index 1 (i7)", 8, "Six-base sample index and two additional cycles", "demultiplex"),
            SourceRead("Read 2", "35–92", "Transcript sequence", "include"),
        ),
    )
    return assemble_page(graph, (
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<p>The v1 beads feed a T7 IVT route. The v2 beads are used in a separate '
        'template-switching route with cDNA amplification and adapter ligation. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '<h2>V1 beads and T7 IVT</h2>',
        '<p>T7 transcribes barcode-bearing RNA. PE2-N6 copies a fragment back into '
        'DNA and supplies its Read 2 arm. PE1 completes the Read 1 arm from the '
        'copied bead handle, and PE2-Ind supplies the sample index and P7 arm.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "ivt_loaded", stop_steps={"choose_branch"}, omit_unchanged={
                "ivt_break_emulsion", "ivt_filter_cdna", "ivt_recovery",
                "allocate_ivt_qc", "recover_ivt_fragments",
                "recover_ivt_cdna", "ivt_allocate_final_qc", "ivt_dilute_for_sequencing",
            }), cls="long", caption="Droplet RNA to the indexed IVT library"),
        '<h2>V2 beads and template switching</h2>',
        '<p>cDNA with a bead barcode and copied TSO site is amplified before it is '
        'fragmented. The barcode-end fragment gains a Read 2 contact by adapter '
        'ligation. PE2-ind copies the joined strand, and the forward primer adds '
        'P5 using the bead-derived handle.</p>',
        info("The Methods and corrected Table S1 give different v2 bead stubs and poly(dT) "
             "lengths. The main Methods and Supplementary Protocol 2 also give different "
             "cDNA amplification and cleanup settings."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "ts_loading_prep", stop_steps={"choose_branch"}, omit_unchanged={
                "ts_break_emulsion", "ts_filter_cdna", "ts_pre_pcr_cleanup",
                "ts_cdna_cleanup", "ts_allocate_cdna_qc", "ts_ligation_cleanup",
                "ts_allocate_index", "ts_allocate_final_qc", "ts_dilute_for_sequencing",
            }), cls="long", caption="Droplet RNA to the indexed template-switching library"),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<h3>IVT · HiSeq 2500 reference</h3>', ivt_readout.render_library(graph),
        '<h3>Template switching · v2 beads</h3>', ts_readout.render_library(graph),
        '</section>',
        '<details><summary>Bead preparation, branch workups and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Oligo orders, PCR contacts and source discrepancies</summary>',
        info(chem.CAVEAT), AnnotationSlot.INTRO, AnnotationSlot.SEQUENCING,
        AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', *oligo_rows(chem.oligos()), '</seq>', '</details>',
        '</main>',
    ), collapse_detail_views=False)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
