#!/usr/bin/env python3
"""Build the diagram-centric Microwell-seq chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import microwell_seq as M
import seqprimers as sp
from chemdraw import annotation_rows, oligo, panel, strand_row, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "microwell-seq.html"


def oligos() -> str:
    rows = [
        oligo("Final seqA split-pool bead oligo", list(M.bead_oligo()), five="bead-|-5'-"),
        *(oligo(f"Split-pool {o.name.removeprefix('Table S1 ')} (Table S1)", list(o))
          for o in M.barcode_oligo_sets()),
        oligo("Template-switching oligo", M.tso_oligo()),
        oligo("TSO-PCR primer", [M.seg("SMART handle", M.rt.SMART_HANDLE, "tso")]),
        oligo("P5 bead-end-selective primer", [M.seg("P5", M.il.P5, "p5"),
                                                M.seg("spacer", M.P5_SPACER),
                                                M.seg("SMART handle", M.rt.SMART_HANDLE, "tso"),
                                                M.seg("AC", "AC")], three="-*A*C-3'"),
        oligo("N701 library-PCR primer", list(M.p7_primer(M.I7_OLIGO_INDEX))),
    ]
    return "<h2>Key oligos</h2><seq>" + "".join(rows) + "</seq>"


def construction() -> str:
    bead = M.bead_oligo()
    lib = M.final_library()
    return f'''<h2>Library construction</h2>
<h3>(1) Build the bead barcode by three split-pool extension rounds</h3>
{panel([strand_row(bead), *annotation_rows(bead)], cls="small",
       caption="The seqA bead carries three 6-nt barcode blocks, two fixed 15-nt linkers, a 6-nt UMI and T30.")}
<h3>(2) Capture microwell RNA, reverse-transcribe and template-switch</h3>
{panel(M.rt_scene().rows(), cls="small",
       caption="Collected beads are pooled for reverse transcription; the TSO installs the second SMART handle.")}
<h3>(3) Single-primer WTA</h3>
{panel([strand_row(bead), *annotation_rows(bead)], cls="small",
       caption="TSO-PCR amplifies SMART-handle-flanked cDNA before library construction.")}
<h3>(4) INFERRED &mdash; single-insertion-sequence tagmentation and bead-end-selective PCR</h3>
{panel([*M.final_scene().rows(), *annotation_rows(lib)], cls="small",
       caption="INFERRED — STAR Methods: a customized TruePrep V2 (Vazyme) transposase carrying two identical insertion sequences, with the kit N5xx primers replaced by the Table S2 P5 primer so only bead-end fragments amplify; other fragments self-loop. The insertion-sequence bases are not printed: dotted s7/ME and P7-side regions follow the N7xx primer.")}'''



def main() -> None:
    graph = M.protocol_graph()
    plan = graph.sequencing["hiseq_library"]
    page = assemble_page(graph, (
        head("Microwell-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>Microwell-seq &mdash; split-pool-barcoded bead capture</h1>',
        info('Defining source: <a href="https://doi.org/10.1016/j.cell.2018.02.001">Han et al., <i>Cell</i> (2018)</a>.'),
        '<p><a href="01_microwell-seq.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        sp.read_content_table(
            plan.library, plan.primers, plan.read_lengths, plan.read_uses,
            plan.acquired_roles, unassigned_roles=plan.unassigned_roles,
        ),
        panel(M.final_scene().rows(), cls="long",
              caption="INFERRED — published seqA bead end with the modeled opposite adapter"),
        '<p>Read 1 needs at least 54 cycles to cover the seqA barcode blocks and '
        'UMI. Read 2 reports cDNA. Table S2 prints an eight-base sample index; '
        'the published run leaves acquired cycles and index acquisition open. '
        'GEO sample records name HiSeq 2500. The separate lab protocol names NextSeq 500.</p>',
        '<h2>From the barcoded bead to the selected cDNA fragment</h2>',
        '<p>Bead-primed copying gives each transcript the three bead barcode blocks '
        'and UMI. Template switching adds the opposite SMART handle for '
        'whole-transcriptome amplification. Tagmentation and the selective P5 '
        'primer retain the bead-bearing fragment. The s7/ME region is inferred '
        'from the N7xx primer.</p>',
        protocol_graph_panels(
            graph, cls="long", collapse_precursors=True,
            first_view=(("switched_cdna", "rna"),
                        ("tagged_cdna", "purified_wta"),
                        ("indexed_mixture", "tagged_cdna")),
        ),
        '<details><summary>Published and lab variants, oligo orders and primer sites</summary>',
        '<div class="caveat"><b>Sources and library-adaptor boundary.</b> Reagents, conditions and step order come from the <i>Cell</i> STAR Methods (with the 2018 correction, which changes only the bead supplier and the lysis-buffer Tris concentration); oligos from the Key Resources Table and Supplementary Tables S1/S2. The WTA drawing shows an inferred copy of the published TSO with the switch register kept symbolic. The STAR Methods use a customized TruePrep V2 (Vazyme) transposase \u201cthat carries two identical insertion sequences\u201d but do not print them, so the s7/ME end is inferred from the N7xx primer and drawn dotted. The Guo lab\'s undated web protocol at bis.zju.edu.cn/MCA describes a different implementation (Nextera XT, Exo I 45 min, 14 WTA cycles, 13\u201315 library cycles, NextSeq 500); the model follows the published Methods (Exo I 60 min, 4 + 10\u201314 WTA cycles, 14 library cycles, HiSeq). Table S2 also prints a seqB bead and Read 1 primer ending \u2026GAGTAC (no extra GT); the page draws seqA.</div>',
        AnnotationSlot.AFTER_WORKFLOW, oligos(),
        sp.section(plan.library, plan.primers, required_roles=plan.acquired_roles,
                   unassigned_roles=plan.unassigned_roles, show_read_content=False),
        '</details></div>',
    ), collapse_detail_views=True)
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
