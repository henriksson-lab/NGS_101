#!/usr/bin/env python3
"""Build the diagram-centric s3-ATAC chemistry page."""
from __future__ import annotations

import html
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import s3atac as S
import seqprimers as sp
from chemdraw import Scene, annotation_rows, oligo, panel, protocol_graph_panels, strand_row
from page import head, info, table

OUT = HERE.parent / "s3-atac.html"


def key_oligos() -> str:
    rows = [
        oligo("Indexed U-ME transposon strand", S.tn5_transfer()),
        oligo("Mosaic-end bottom strand", S.tn5_bottom(), mods="/5Phos/"),
        oligo("A14-ME adapter-switching oligo", S.switching_oligo(),
              mods="ME positions " + ", ".join(map(str, S.LNA_ME_POSITIONS)) + " are LNA",
              three="/3InvdT/-3'"),
        oligo("i7 PCR primer", S.i7_pcr_primer()),
        oligo("i5 PCR primer", S.i5_pcr_primer()),
    ]
    return "<h2>Key oligos</h2>\n<seq>\n" + "\n".join(rows) + "\n</seq>"


def single_strand(con, caption: str) -> str:
    return panel([strand_row(con), *annotation_rows(con)], cls="small", caption=caption)


def construction(graph) -> str:
    return '<h2>Library construction</h2>\n'+protocol_graph_panels(
        graph, cls="long", first_view=(("submitted_library", "released_tagged_dna"),))


def sequencing(plan) -> str:
    lib = plan.library
    landing_rows = []
    for primer, hit in S.primer_landings(lib):
        landing_rows.append((html.escape(primer.role), html.escape(primer.name),
                             html.escape(", ".join(hit.covers)),
                             f"<code>{html.escape(hit.reads)}</code>&hellip;"))
    layout_rows = [(cycles, content) for cycles, content in S.read2_layout()]
    return f'''{sp.diagram(lib, plan.primers)}
{table(("Read", "Standard primer", "Primer site", "First bases"), landing_rows)}
<h3>Read 2 before genomic DNA</h3>
{table(("Cycles", "Content"), layout_rows, scroll=False)}

'''


def render() -> str:
    graph = S.protocol_graph()
    plan = graph.sequencing["submitted_library"]
    return "\n".join([
        head("s3-ATAC library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>s3-ATAC &mdash; symmetrical-strand single-cell chromatin accessibility</h1>',
        info('Defining source: <a href="https://doi.org/10.1038/s41587-021-00962-z">Mulqueen et al., <i>Nature Biotechnology</i> (2021)</a>.'),
        info('Source discrepancy: published Supplementary Table 5 is headed “Oligonucleotides used for PCR, i7 Molecule side,” the same wording as Table 4. Table 5 rows are named PCR_A..H_i5_A..H and carry P5/i5/s5 arms, while Table 4 rows carry P7/i7/Read 2 arms. The model therefore treats Table 5 as the i5 primer set. The authors have not confirmed whether its heading was a copy error.'),
        '<h2>Sequencing readout</h2>',
        info('Cell identity is the i5, i7 and Tn5 barcode combination. The paper reports '
             'an 85/10/10/85 cycle mask for the NextSeq 500 and selected NovaSeq S2 runs. '
             'Processing extracts the inline barcode from the start of Read 2 before genomic alignment.'),
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              acquired_roles=plan.acquired_roles, unplaced_reads=plan.unplaced_reads,
                              acquisition_unspecified=plan.acquisition_unspecified,
                              unassigned_roles=plan.unassigned_roles,
                              read_length_basis=plan.read_length_basis),
        construction(graph),
        '<details><summary>Oligo orders and sequencing-primer placement</summary>',
        key_oligos(), sequencing(plan), '</details>', '</div>'
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
