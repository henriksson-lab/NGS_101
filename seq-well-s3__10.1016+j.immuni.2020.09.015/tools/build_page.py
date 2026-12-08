#!/usr/bin/env python3
"""Build the diagram-centric Seq-Well S3 chemistry page."""
from __future__ import annotations

import html
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import seqprimers as sp
import seqwell_s3 as S
from chemdraw import duplex_rows, oligo, panel, protocol_graph_panels
from page import head, info, table
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "seq-well-s3.html"


def oligos() -> str:
    rows = [
        oligo("Seq-Well bead oligo", list(S.bead_oligo()), five="bead-|-5'-"),
        oligo("Template-switching oligo", S.tso_oligo()),
        oligo("S3 randomer", S.randomer()),
        oligo("SMART PCR primer", [S.seg("SMART handle", S.rt.SMART_HANDLE, "tso")]),
        oligo("P5-SMART hybrid", list(S.p5_primer()),
              three="-3' (terminal *A*C bonds)"),
        oligo("Custom Read 1 primer", [S.seg("spacer", S.P5_SPACER),
                                        S.seg("SMART handle", S.rt.SMART_HANDLE, "tso"),
                                        S.seg("AC", S.BEAD_SUFFIX)]),
        oligo("N7xx library-PCR primer", list(S.n7xx_primer())),
    ]
    return "<h2>Key oligos</h2><seq>" + "".join(rows) + "</seq>"


def construction(graph) -> str:
    return ('<h2>From bead-barcoded cDNA to the S3 library</h2>'
            + info("After the bead oligo copies RNA, exonuclease treatment digests unextended "
                   "oligos and alkali removes the RNA. A randomer gives the bead-bound "
                   "cDNA a handle-bearing second strand. SMART amplification, tagmentation "
                   "and selective PCR retain the barcode-bearing end and add the N700 index.")
            + info("The oligo table prints nine randomer-tail positions and Figure S1A "
                   "calls the tail an octamer. The diagram follows the printed oligo. "
                   "Differences in TE concentration, KAPA stock strength and Nextera volumes "
                   "are recorded below.")
            + protocol_graph_panels(graph, collapse_precursors=True, first_view=(
                ("switched_cdna", "captured_rna"),
                ("random_primed_cdna", "switched_cdna"),
                ("amplified_cdna", "washed_s3_duplex"),
                ("library", "wta_for_tagmentation"),
            )))


def sequencing(graph) -> str:
    plan = graph.sequencing["configured_nextseq_library"]
    lib = plan.library
    rows = []
    for primer in plan.primers:
        hit = sp.locate(lib, primer)
        rows.append((html.escape(primer.role), html.escape(primer.name),
                     html.escape(", ".join(hit.covers)),
                     f"<code>{html.escape(hit.reads)}</code>&hellip;"))
    return f'''<h2 id="sequencing-readout">Sequencing</h2>
{info('Read 1 reports the 12-nt cell barcode and 8-nt UMI; Index 1 reports the N700 sample index; Read 2 reports cDNA from the Tn5 end. The selected NextSeq library has a common P5 arm; technical Index 2 acquisition was not established.')}
{info(html.escape(plan.limitation))}
{sp.read_content_table(lib, plan.primers, plan.read_lengths,
    acquired_roles=plan.acquired_roles, unassigned_roles=plan.unassigned_roles,
    read_length_basis=plan.read_length_basis, read_uses=plan.read_uses)}
{panel(duplex_rows(lib, label="Seq-Well S3 library"),
       caption="Bead-derived barcode and UMI next to the custom Read 1 arm; the selected N700 member remains unassigned")}
<details><summary>Sequencing-primer placement</summary>
{sp.diagram(lib, plan.primers)}
{table(("Read", "Primer", "Primer site", "First bases"), rows)}
</details>'''


def main() -> None:
    graph = S.protocol_graph().require_publishable()
    page = assemble_page(graph, [head("Seq-Well S3 library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>Seq-Well S3 &mdash; randomly primed second-strand capture</h1>',
        info('Defining source: <a href="https://doi.org/10.1016/j.immuni.2020.09.015">Hughes et al., <i>Immunity</i> (2020)</a>.'),
        '<p class="research-notes"><a href="01_seq-well-s3.html">Research notes</a></p>',
        sequencing(graph), construction(graph),
        '<details><summary>Randomer, TE wash, KAPA mix and Nextera source differences</summary>',
        AnnotationSlot.INTRO, '</details>',
        '<details><summary>S3 randomer docking and recommended sequencing settings</summary>',
        info('The <a href="https://shaleklab.com/wp-content/uploads/2024/02/Hughes.et_.al_.Master.Protocol.pdf">author Seq-Well S3 Master Protocol</a> provides the ordered exonuclease, NaOH and second-strand steps. The randomer figure shows an inferred productive register.'),
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Oligo orders</summary>', oligos(), '</details></div>'])
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
