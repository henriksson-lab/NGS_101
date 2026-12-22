#!/usr/bin/env python3
from __future__ import annotations
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import tenx_5p_v3 as V
import seqprimers as sp
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations
from chemdraw import Scene,annotation_rows,oligo,panel,protocol_graph_panels
from page import head,info
OUT=HERE.parent/"10x-5prime-v3.html"
def render():
    lib=V.final_library(); cdna=V.amplified_cdna(); graph=V.protocol_graph()
    plan=graph.sequencing["library"]
    return "\n".join([head("10x GEM-X 5' Gene Expression v3 chemistry"),'<div class="wrap" data-protocol-complete="true">','<h1>10x Chromium GEM-X Single Cell 5&#39; Gene Expression v3</h1>',info('Primary chemistry source: <a href="https://www.10xgenomics.com/support/universal-five-prime-gene-expression/documentation/steps/library-prep/chromium-gem-x-single-cell-5-v3-gene-expression-user-guide">10x Genomics User Guide CG000733 Rev A</a>.'),
      '<p><a href="01_10x-5p-ge-v3.html">Research notes</a></p>',
      handoff_section(graph),
      '<h2>Sequencing readout</h2>',
      sp.read_content_table(lib, plan.primers, plan.read_lengths, plan.read_uses,
                            plan.acquired_roles, read_length_basis=plan.read_length_basis),
      info(plan.limitation),
      panel([*Scene.duplex(list(lib),label="library").rows(),*annotation_rows(lib)],
            cls="long",caption="CG000733 Rev A dual-index 5′ expression library."),
      '<p>Read 1 starts at the bead-derived end and reads the cell barcode and UMI. '
      'Read 2 enters the 5′ transcript-derived cDNA from the opposite end. '
      'The two 10-base indexes identify the sample.</p>',
      '<h2>From template switching to the indexed cDNA library</h2>',
      '<p>Template switching adds the cell barcode and UMI to the transcript’s '
      '5′ end. Fragmentation and end preparation produce ligatable cDNA. '
      'Index PCR selects molecules that retain the barcode-bearing end.</p>',
      '<p>CG000733 does not print the strands of Poly-dT RT Primer B (PN-2001110) or '
      'Ligation Mix PN-2001109. The page draws the predecessor Poly-dT RT Primer '
      '(PN-2000007) and Read 2 half adaptor (PN-2000094) printed in the CG000331 Rev E '
      'appendix, marked inferred. The adaptor&#39;s 33-base strand matches the bases after '
      'the insert in the CG000733 final library.</p>',
      protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                            first_view=(("switched", "occupied"),
                                        ("tailed", "fragmentation_aliquot"),
                                        ("adapted", "sized_fragments"),
                                        ("indexed", "ligated"))),
      '<details><summary>Oligo orders, supporting molecular diagrams and primer sites</summary>',
      '<div class="caveat"><b>Intermediate oligos.</b> The gel-bead TSO and complete final library follow CG000733. 10x does not print the current-kit RT Primer B (PN-2001110) or Ligation Mix (PN-2001109) strands; the drawn sequences are the predecessor PN-2000007 RT primer and PN-2000094 adaptor from the <a href="https://cdn.10xgenomics.com/image/upload/v1660261285/support-documents/CG000331_ChromiumNextGEMSingleCell5-v2_UserGuide_RevE.pdf">CG000331 Rev E appendix</a> (p. 73), inferred for the current part numbers. Its kit contents list cDNA Primers PN-2000089 (p. 9); the same part number has forward and reverse sequences in the <a href="https://cdn.10xgenomics.com/image/upload/v1660261285/support-documents/CG000331_ChromiumNextGEMSingleCell5-v2_UserGuide_RevE.pdf">earlier CG000331 Rev E guide</a> (p. 73). Assigning those sequences to GEM-X v3 depends on the part number denoting the same formulation across guides; CG000733 does not print their bases. Dotted regions and steps labelled <b>INFERRED</b> use these predecessor sequences.</div>',
      render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
      '<h2>Key oligo</h2><seq>'+oligo("barcoded GEM-X gel-bead TSO",V.bead_tso(),mods="bead; 3' rGrGrG")+'</seq>',
      '<h2>Catalog-linked cDNA primers</h2><p>Same PN-2000089 in the current kit and predecessor guide; this is a catalog-based assignment.</p><seq>'+''.join(oligo(p.name,list(p)) for p in V.cdna_primers())+'</seq>',
      '<h2>Library construction</h2><h3>(1) INFERRED &mdash; prime reverse transcription from the mRNA poly(A) tail</h3>'+panel(V.capture_scene().rows(),cls="small",caption="INFERRED — the predecessor Poly-dT RT Primer PN-2000007 (CG000331 Rev E p. 73); 10x does not print current Poly-dT RT Primer B PN-2001110."),
      '<h3>(2) INFERRED &mdash; template-switch onto the barcoded gel-bead oligo</h3>'+panel(V.switch_scene().rows(),cls="small",caption="INFERRED — the source-listed bead TSO writes the cell barcode and UMI at the transcript 5' end; dotted bases belong to the predecessor-based RT-primer side.")+panel([*Scene.duplex(list(cdna),label="amplified cDNA").rows(),*annotation_rows(cdna)],cls="small",caption="INFERRED — the bead-derived end is source-listed; the far cDNA end copies the predecessor RT primer (inferred)."),
      '<h3>(3) Fragment, end-repair, A-tail, and ligate adapters</h3><p>Fragmentation and end repair/A-tailing run in one Fragmentation Mix on 25% of the purified cDNA; the workflow above also shows the source bead cleanups and both double-sided SPRIselect 0.6X/0.8X size selections with their discarded fractions. The workflow above draws the predecessor PN-2000094 half adaptor (33-nt Read 2 strand with a 13-nt complement ending in a 3′ T) as the inferred content of Ligation Mix PN-2001109; its T overhang pairs with the dA tail.</p>',
      '<h3>(4) Add dual sample indexes by PCR</h3><p>CG000733 Rev A §2.4 (p. 52) points to §3.5 for cycle selection. For the manual GEX workflow, use the cycle table in §5.5 (p. 81), which refers back to the cDNA yield from §2.4. The actual cycle count depends on the measured cDNA.</p>',
      '<h3>TT Set A indexing primers</h3>',
      info(f'The current guide calls for plate PN-3000431. The <a href="{V.TT_GUIDE}">'
           'CG000399 Rev B appendix</a> prints both primer families for that plate. '
           'The chosen well defines the two index sequences.'),
      '<seq>', *(oligo(primer.name, primer.segments) for primer in V.tt_index_primers()), '</seq>',
      sp.section(lib, plan.primers, required_roles=plan.required_roles,
                 show_read_content=False, read_length_basis=plan.read_length_basis),
      '</details></div>'])

def main(): OUT.write_text(render(),encoding="utf-8"); print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
if __name__=="__main__": main()
