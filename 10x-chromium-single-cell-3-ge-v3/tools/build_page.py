#!/usr/bin/env python3
from __future__ import annotations
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import tenx_v3 as V
import seqprimers as sp
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, PrimerBindingSection, assemble_page
from chemdraw import Scene,annotation_rows,oligo,panel,protocol_graph_panels
from page import head,info
OUT=HERE.parent/"10x-3prime-v3.html"
def render():
    lib = V.final_library()
    cdna = V.amplified_cdna()
    graph = V.protocol_graph()
    plan = graph.sequencing["library"]
    return assemble_page(graph, [head("10x Chromium 3' Gene Expression v3 chemistry"),'<main class="wrap" data-protocol-complete="true">','<h1>10x Chromium Single Cell 3&#39; Gene Expression v3</h1>',info('Primary chemistry source: <a href="https://www.10xgenomics.com/support">10x Genomics User Guide CG000183 Rev A</a>.'),
      '<p class="research-notes"><a href="01_10x-3prime-v3.html">Research notes</a></p>',
      '<h2 id="sequencing-readout">Sequencing readout</h2>',
      '<p>The recommended 28-cycle Read 1 records the 16-base cell barcode '
      'followed by the 12-base UMI. Read 2 sequences transcript cDNA from '
      'the opposite end. The eight-cycle i7 read identifies the sample.</p>',
      sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                            plan.acquired_roles, read_length_basis=plan.read_length_basis),
      panel([*Scene.duplex(list(plan.library), label="v3 library").rows(), *annotation_rows(plan.library)],
            cls="long", caption="The barcode-bearing end enters Read 1. Indexing PCR completes the opposite Read 2 arm."),
      AnnotationSlot.INTRO,
      '<h2>From the barcoded bead to a sequenceable transcript fragment</h2>',
      '<p>The poly(dT) bead oligo supplies the identifiers when RNA is copied. '
      'Template switching adds the opposite amplification handle. '
      'Fragmentation and adapter ligation create the precursor for index PCR, '
      'which retains the barcode-bearing fragments.</p>',
      protocol_graph_panels(graph, collapse_precursors=True, first_view=(
          ("switched", "occupied"), ("amplified", "preamp_first_copy"),
          ("tailed", "cdna_for_library"), ("adapted", "fragment_size_selection_kept"),
          ("index_pcr_product", "ligation_spri_kept"),
          ("size_selected_library", "index_pcr_product"),
      )),
      '<details><summary>Oligo orders and supporting molecular views</summary>',
      '<h2>Key oligos</h2><seq>'+oligo("gel-bead oligo",V.bead_oligo())+oligo("template-switch oligo",V.tso(),mods="3' rGrGrG")+'</seq>'+info('The same gel beads also carry a second printed primer, Nextera Read 1 (Read 1N) &middot; barcode &middot; UMI &middot; Capture Sequence 1, which CG000183 Rev A Appendix p. 54 labels &ldquo;Primer not used for 3&#8242; Gene Expression&rdquo;; it is not drawn in this workflow.')+'<seq>'+oligo("Capture Seq 1 gel-bead oligo (unused here)",V.capture_seq1_bead_oligo())+'</seq>'+info('Bead cleanups and SPRIselect ratios in the workflow (Silane; 0.6X; 0.6X/0.8X; 0.8X; 0.6X/0.8X) follow CG000183 Rev A Steps 2.1, 2.3, 3.2, 3.4 and 3.6.'),
      '<h2>Library construction</h2><h3>(1) Capture and barcode mRNA during GEM reverse transcription</h3>'+panel(V.capture_scene().rows(),cls="small",caption="Each molecule receives a 16-base cell barcode and 12-base UMI."),
      '<h3>(2) Template-switch, break GEMs, and amplify cDNA</h3>'+panel(V.switch_scene().rows(),cls="small",caption="The TSO supplies the second amplification handle.")+panel([*Scene.duplex(list(cdna),label="amplified cDNA").rows(),*annotation_rows(cdna)],cls="small",caption="Amplified cDNA retains barcode and UMI at the transcript's 3' end."),
      '<h3>(3) Fragment, end-repair, A-tail, and ligate the Read 2 adapter</h3>'+panel(V.adapter_scene().rows(),cls="small",caption="The source-listed adapter has a 12-bp stem and 3'-T ligation overhang."),
      '<h3>(4) Select the barcode-bearing end by sample-index PCR</h3>'+panel([*Scene.duplex(list(lib),label="library").rows(),*annotation_rows(lib)],cls="small",caption="Final single-index v3 library. PCR restores the complete Read 2 arm."),
      '</details>',
      '<details><summary>Detailed sequencing-primer placement</summary>',
      PrimerBindingSection("library", "Library sequencing", "Sequencing primers and reads",
          "For the recommended paired-end, single-index recipe, Read 1 carries the cell barcode and UMI.",
          show_read_content=False), '</details>',
      '<details><summary>Reusable full-length cDNA intermediate</summary>',
      HandoffSection(), '</details></main>'])
def main(): OUT.write_text(render(),encoding="utf-8"); print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
if __name__=="__main__": main()
