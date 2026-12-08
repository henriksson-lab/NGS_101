#!/usr/bin/env python3
from __future__ import annotations
import html,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import tenx_csp as C
import seqprimers as sp
from chemdraw import Scene, annotation_rows, duplex_rows, oligo, panel, protocol_graph_panels
from page import head,info,table
from protocol_views import HandoffSection, assemble_page
OUT=HERE.parent/"10x-3prime-v3-cell-surface-protein.html"
def primer_placement(plan):
    lib = plan.library
    rows=[]
    for p in plan.primers:
        h=sp.locate(lib,p)
        if h is None: raise ValueError(f"{p.name} has no site")
        rows.append((html.escape(p.role),html.escape(p.name),html.escape(", ".join(h.covers)),f"<code>{html.escape(h.reads)}</code>&hellip;"))
    return "".join((
        sp.diagram(lib, plan.primers),
        table(("Read", "Primer", "Primer site", "First bases"), rows),
        table(("Cycles in the recommended recipe", "Content"),
              C.read_layout(lib, plan.primers, plan.read_lengths), scroll=False),
    ))


def render():
    product = C.amplified_feature()
    graph = C.protocol_graph()
    plan = graph.sequencing["library"]
    return assemble_page(graph, (
      head("10x 3' v3 Cell Surface Protein chemistry"),
      '<div class="wrap" data-protocol-complete="true">',
      '<h1>10x Chromium Single Cell 3&#39; v3 &mdash; Cell Surface Protein</h1>',
      info(graph.authority),
      '<p class="research-notes"><a href="01_10x-3p-feature-barcoding.html">Research notes</a></p>',
      '<h2 id="sequencing-readout">Sequencing readout</h2>',
      info('In the feature library, Read 1 records the cell barcode and UMI. '
           'Read 2 begins with 10 diversity bases followed by the feature barcode. '
           'Index 1 identifies the sample. ' + plan.limitation),
      sp.read_content_table(
          plan.library, plan.primers, plan.read_lengths, read_uses=plan.read_uses,
          acquired_roles=plan.acquired_roles, unassigned_roles=plan.unassigned_roles,
          read_length_basis=plan.read_length_basis),
      panel(duplex_rows(plan.library, label="library"),
            caption="Representative single-index Cell Surface Protein library from CG000185 Rev B Step 4.1"),
      '<p>The parallel 3′ Gene Expression library uses Read 2 for transcript sequence. '
      'It is finished and indexed separately before optional pooling. The guide recommends '
      'the same cycles for both libraries.</p>',
      '<h2>How the antibody tag acquires cell identity</h2>',
      '<p>A barcoded antibody binds a cell-surface protein. The GEM bead primer copies '
      'the antibody tag while adding the cell barcode and UMI. The co-amplified '
      'short feature product is separated from transcript cDNA before feature index PCR.</p>',
      protocol_graph_panels(graph, cls="long", collapse_precursors=True, first_view=(
          ("bound_cells", "cells"),
          ("copied", "occupied"),
          ("feature_pcr_product", "recovered"),
          ("selected", "feature_pcr_product"),
          ("index_pcr_product", "index_template"),
      )),
      '<details><summary>Parallel gene-expression library and optional sequencing pool</summary>',
      HandoffSection(), '</details>',
      '<details><summary>Oligo orders and supporting molecular views</summary>',
      '<h2>Key oligos</h2><seq>'+oligo("Capture Sequence 1 gel-bead primer",C.bead_primer(),mods="bead")+oligo("antibody Feature Barcode oligo",C.antibody_oligo(),mods="5' antibody conjugate")+'</seq>',
      '<h3>Capture Sequence 1 contact inside the GEM</h3>'+panel(C.capture_scene().rows(),cls="small",caption="The antibody tag pairs with the bead primer. Extension copies the feature barcode and Read 2 handle."),
      '<h3>Short feature cDNA recovered after size separation</h3>'+panel([*Scene.duplex(list(product),label="feature cDNA").rows(),*annotation_rows(product)],cls="small",caption="Feature cDNA Primers 2 (PN-2000097) amplify between Partial Read 1N and Partial Read 2; a 0.6X SPRIselect leaves this short product in the supernatant, which is recovered with 2.0X SPRIselect."),
      '</details>',
      '<details><summary>Detailed sequencing-primer placement</summary>',
      primer_placement(plan), '</details>', '</div>'))
def main(): OUT.write_text(render(),encoding="utf-8"); print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
if __name__=="__main__": main()
