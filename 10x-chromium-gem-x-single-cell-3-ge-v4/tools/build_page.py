#!/usr/bin/env python3
from __future__ import annotations
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import tenx_v4 as V
import seqprimers as sp
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations, sequencing_limitation
from chemdraw import Scene, annotation_rows, duplex_rows, oligo, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info

OUT = HERE.parent / "10x-3prime-v4.html"


def render():
    graph = V.protocol_graph()
    plan = graph.sequencing["ge_sequencing_pool"]
    cdna = V.amplified_cdna()
    first_copy, later_sites = V.preamp_geometry(cdna, *V.cdna_primers())
    title = "10x Chromium GEM-X Single Cell 3′ Gene Expression v4"
    return "\n".join((
        head(title), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{title}</h1>', '<p><a href="01_10x-3prime-v4.html">Research notes</a></p>',
        info('<a href="https://www.10xgenomics.com/support/universal-three-prime-gene-expression/documentation/steps/library-prep/chromium-gem-x-single-cell-3-v4-gene-expression-user-guide">10x Genomics User Guide CG000731</a>.'),
        '<h2>Sequencing readout</h2>',
        sp.read_content_table(plan.library, plan.primers, acquired_roles=plan.acquired_roles,
                              read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                              read_length_basis=plan.read_length_basis),
        sequencing_limitation(plan),
        panel(duplex_rows(plan.library, label="GEM-X v4 library"), cls="long",
              caption="Final library from CG000731. Read 1 enters the cell barcode and UMI. "
                      "Read 2 enters the transcript from the opposite end."),
        '<h2>From GEM capture to a dual-indexed transcript library</h2>',
        info("The gel bead supplies the documented cell barcode and UMI. The exact current-kit "
             "TSO B order remains open."),
        info("Fragmentation, end repair and A-tailing are in one mix. INFERRED — CG000731 does "
             "not print the oligos in Ligation Mix PN-2001109. The drawn Read 2 half adaptor is "
             "the predecessor Adaptor Oligos PN-2000094 printed in CG000315 Rev F; its long "
             "strand matches the bases after the dA junction in the CG000731 final library. "
             "Its identity with the current mix and its 5′ terminal groups are not stated."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "indexed",
            omit_unchanged={"recover", "dynabeads_cleanup", "cdna_cleanup", "allocate_cdna",
                            "ligation_cleanup"}), cls="long",
            caption="From cells and gel beads to the indexed cDNA library"),
        '<details><summary>Complete preparation, quality checks and other materials</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), handoff_section(graph), '</details>',
        '<details><summary>Oligo orders, cDNA amplification contacts and sequencing primers</summary>',
        '<h3>Gel-bead and cDNA primer orders</h3>',
        '<seq>', oligo("GEM-X gel-bead oligo", V.bead_oligo()), '</seq>',
        info('CG000731 lists cDNA Primers PN-2000089. The '
             '<a href="https://cdn.10xgenomics.com/image/upload/v1660261285/support-documents/CG000315_ChromiumNextGEMSingleCell3__GeneExpression_v3.1_DualIndex__RevF.pdf">earlier CG000315 Rev F guide</a> '
             'prints the sequences for that part number. Formulation equivalence across guides remains open.'),
        '<seq>', *(oligo(primer.name, list(primer)) for primer in V.cdna_primers()), '</seq>',
        panel(first_copy.rows(), cls="small",
              caption="INFERRED — the catalog-linked reverse primer makes the first DNA copy."),
        panel(later_sites.rows(), cls="small",
              caption="INFERRED — both catalog-linked primers face inward on the derived duplex."),
        panel([*Scene.duplex(list(cdna), label="amplified cDNA").rows(), *annotation_rows(cdna)],
              cls="small", caption="INFERRED — amplified cDNA retains the gel-bead end and the conditional TSO-derived end."),
        '<h3>Read 2 half adaptor (inferred)</h3>',
        info('CG000731 names Ligation Mix PN-2001109 without printing its oligos. The earlier '
             'CG000315 Rev F guide (Appendix, Protocol Step 3.3) prints Adaptor Oligos PN-2000094; '
             'its use here is inferred. 5′ phosphorylation is not stated.'),
        '<seq>', oligo("PN-2000094 long strand (inferred)", V.adaptor_long()),
        oligo("PN-2000094 short strand (inferred)", V.adaptor_short()), '</seq>',
        '<h3>TT Set A indexing primers</h3>',
        info(f'The current guide calls for plate PN-3000431. The <a href="{V.TT_GUIDE}">'
             'CG000399 Rev B appendix</a> prints both primer families for that plate. '
             'The chosen well defines the two index sequences.'),
        '<seq>', *(oligo(primer.name, primer.segments) for primer in V.tt_index_primers()), '</seq>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   show_read_content=False, read_length_basis=plan.read_length_basis),
        *(render_annotations(graph, slot, collapse_detail_views=True) for slot in AnnotationSlot),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
