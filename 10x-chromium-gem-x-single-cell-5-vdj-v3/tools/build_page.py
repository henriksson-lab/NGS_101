#!/usr/bin/env python3
"""Build the sparse 10x GEM-X 5' V(D)J v3 schematic."""
from __future__ import annotations

import html
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
AUDIT_TOOLS = HERE.parents[1] / "10x-chromium-single-cell-5-vdj" / "tools"
sys.path[:0] = [str(HERE), str(AUDIT_TOOLS), str(HERE.parents[1] / "lib")]

import seqprimers as sp
from chemdraw import (MolecularState, Segment, Workflow, duplex_rows, oligo, panel,
                      protocol_graph_panels, workflow_panel)
from page import head, info, table
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations
from vdj_common import VDJ_FORWARD
from vdj_v3 import ADAPTER_CAVEAT, CHEM as C, RT_PRIMER_CAVEAT, protocol_graph

OUT = HERE.parent / "10x-5prime-vdj-v3.html"


def sequencing(graph) -> str:
    plan = graph.sequencing["library"]
    lib = plan.library
    rows = []
    for primer in plan.primers:
        hit = sp.locate(lib, primer)
        if hit is None:
            raise ValueError(f"{primer.name} has no site")
        rows.append((html.escape(primer.role), html.escape(primer.name),
                     html.escape(", ".join(hit.covers)),
                     f"<code>{html.escape(hit.reads)}</code>&hellip;"))
    return table(("Read", "Primer", "Primer site", "First bases"), rows)


def render() -> str:
    amplicon = C.vdj_amplicon()
    lib = C.final_library()
    graph = protocol_graph()
    plan = graph.sequencing["library"]
    cdna = Workflow(MolecularState("Template-switched first-strand cDNA",
                                  tuple(graph.materials["switched"].state.rows())))
    cdna.pcr("Amplify full-length cDNA", graph.steps["cdna_pcr"].geometry,
             duplex_rows(C.cdna_template()), name="amplified full-length cDNA")
    nested = Workflow(MolecularState("Full-length cDNA selected for V(D)J enrichment",
                                     tuple(duplex_rows(C.vdj_template()))))
    nested.pcr("Outer V(D)J PCR (Mix 1)", C.vdj_pcr(inner=False),
               duplex_rows(C.vdj_template(inner=True)), name="outer V(D)J amplicon")
    nested.pcr("Inner V(D)J PCR (Mix 2)", C.vdj_pcr(inner=True),
               duplex_rows(amplicon), name="nested V(D)J amplicon")
    indexed = Workflow(MolecularState("Adapter-ligated barcode-bearing fragment",
                                      tuple(duplex_rows(C.pre_index_library()))))
    indexed.pcr("Dual-index PCR", C.index_pcr(), duplex_rows(lib),
                name="cluster-ready V(D)J library")
    return "\n".join([
        head("10x GEM-X Single Cell 5' V(D)J v3 chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>10x Chromium GEM-X Single Cell 5&#39; V(D)J v3</h1>',
        info('Primary source: <a href="https://www.10xgenomics.com/support">10x Genomics '
             'User Guide CG000734 Rev A</a>.'),
        '<h2>Sequencing readout</h2>',
        '<p>The CG000734 Rev A recipe reads the cell barcode in Read 1 cycles 1–16 and '
        'the UMI in cycles 17–28. Read 2 enters the V(D)J insert from the opposite, '
        'fragmented end. The i7 and i5 reads identify the library.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, read_length_basis=plan.read_length_basis),
        sp.diagram(plan.library, plan.primers, caption="Representative indexed V(D)J library"),
        info(plan.limitation),
        '<h2>How the reads are built</h2>',
        '<p>Template switching adds the cell barcode and UMI. Nested PCR enriches receptor '
        'cDNA through constant-region primer contacts. Fragmentation and adaptor ligation '
        'create a variable Read 2 start, and dual-index PCR selects fragments that still '
        'carry the barcode end.</p>',
        info('The GEM-X guide names different reagent parts for RT Primer B and the '
             'Read 2 ligation mix. The drawn RT primer and half adaptor are inferred from '
             'the v2 oligos. The Primer B-derived cDNA PCR contact remains unassigned.'),
        protocol_graph_panels(
            graph, cls="long", collapse_precursors=True,
            first_view=(("switched", "occupied"),
                        ("inner_vdj_pcr_product", "switched"),
                        ("adapted", "vdj_production_input"),
                        ("index_pcr_product", "cleaned_adapted")),
        ),
        '<details><summary>Oligo orders, supporting molecular diagrams and primer sites</summary>',
        info(html.escape(RT_PRIMER_CAVEAT)),
        info(html.escape(ADAPTER_CAVEAT)),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '<h2>Key oligos</h2><seq>',
        oligo("gel-bead barcoded TSO", C.gel_bead_segments()[:-1], three="rGrGrG-3'"),
        oligo("Poly-dT RT Primer B (inferred from v2 PN-2000007)", C.polydt_segments()),
        oligo("V(D)J universal forward primer", [Segment("", VDJ_FORWARD)]),
        oligo("TT i5 primer", C.index_p5_segments()),
        oligo("TT i7 primer", C.index_p7_segments()), '</seq>',
        '<h2>Library construction</h2>',
        '<h3>(1) Reverse-transcribe poly(A) RNA and template-switch onto the barcoded TSO</h3>',
        panel(C.capture_scene().rows(), cls="small",
              caption="INFERRED — RT primer sequence: Poly-dT RT Primer B is drawn with the "
                      "v2 PN-2000007 sequence because CG000734 does not print its own."),
        panel(C.template_switch_scene().rows(), cls="long",
              caption="The GEM-X TSO installs the cell barcode, 12-base UMI and Read 1 handle."),
        '<h3>(2) Amplify full-length cDNA</h3>',
        workflow_panel(cdna, caption="cDNA amplification: incoming single strand and declared duplex product; "
                       "RT Primer B-derived binding end remains unassigned"),
        info('CG000734 Rev A names cDNA Primers PN-2000089, the same part as v2; the '
             'drawn primer sequences are printed under that PN in CG000331 Rev E Appendix p.72. '
             'Their identity does not establish the unassigned Primer B-derived reverse binding site; '
             'the expected amplified duplex is not used as proof of its own pre-PCR geometry.'),
        '<h3>(3) Enrich V(D)J with outer and inner constant-region pools</h3>',
        workflow_panel(nested, caption="Nested V(D)J PCR primer binding and products"),
        info('The v3 guide names the v2-labelled enrichment mixes by part number and its '
             'image-only Additional Sequences page (CG000734 Rev A Appendix p.113) prints '
             'the universal forward primer and every outer and inner reverse primer; they '
             'are identical to CG000331 Rev E pp.73&ndash;74. The guides place the pools in '
             'constant regions but do not identify the exact transcript '
             'coordinate for each oligo. The shared forward primer lands exactly on the '
             'partial Read 1 handle. Individual pool sequences are retained in the research note.'),
        '<h3>(4) Fragment, end-repair, A-tail and ligate the Read 2 adaptor</h3>',
        panel(C.adapter_scene().rows(), cls="small",
              caption="INFERRED — Read 2 adaptor: CG000734 premixes it in Ligation Mix "
                      "PN-2001109; the v2 PN-2000094 half adaptor (12-base stem, 3'-T "
                      "overhang) is drawn."),
        '<h3>(5) Select the barcode-bearing fragment by dual-index PCR</h3>',
        workflow_panel(indexed, caption="Dual-index primer binding and selected product"),
        info('Only fragments retaining the Read 1/barcode end acquire P5; Read 2 starts at '
             'variable fragmentation points across V(D)J.'),
        sequencing(graph), '</details></div>',
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
