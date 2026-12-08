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
    return protocol_graph_panels(graph, collapse_precursors=True, first_view=(
        ("tagmented_fragments", "nuclei"), ("sorted_tagged_nuclei", "tagmented_fragments"),
        ("switched", "released_tagged_dna"), ("library", "quenched_switched_dna"),
    ))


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
        head("s3-ATAC library chemistry"), '<main class="wrap" data-protocol-complete="true">',
        '<h1>s3-ATAC &mdash; symmetrical-strand single-cell chromatin accessibility</h1>',
        info('Defining source: <a href="https://doi.org/10.1038/s41587-021-00962-z">Mulqueen et al., <i>Nature Biotechnology</i> (2021)</a>.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The i5, i7 and inline Tn5 fields together identify the cell. '
        'In the representative library, Read 1 starts in genomic DNA. '
        'Read 2 starts with the eight-base Tn5 barcode and enters genomic '
        'DNA at cycle 29. The paper reports an 85/10/10/85 cycle mask for '
        'the NextSeq 500 and selected NovaSeq S2 runs.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              acquired_roles=plan.acquired_roles, unplaced_reads=plan.unplaced_reads,
                              acquisition_unspecified=plan.acquisition_unspecified,
                              unassigned_roles=plan.unassigned_roles,
                              read_length_basis=plan.read_length_basis),
        panel(Scene.duplex(list(plan.library), label="representative library").rows(), cls="long",
              caption="Nextera Read 1 end and a TruSeq Read 2 end carrying the inline Tn5 barcode."),
        '<p>Supplementary Table 5 shares Table 4’s i7 heading. Its row names '
        'and P5-side sequences identify the Table 5 oligos as the i5 set.</p>',
        '<h2>From the symmetrical tagmentation product to the indexed library</h2>',
        '<p>The starting Tn5 ends carry the same adapter design. A dU stops '
        'the first fill-in at the mosaic-end boundary, enabling adapter switching. '
        'The new s5 site enables the first i5 copy and the final indexed PCR.</p>',
        construction(graph),
        '<details><summary>Oligo orders and sequencing-primer placement</summary>',
        key_oligos(), sequencing(plan),
        '<p>Table 5 lists PCR_A..H_i5_A..H with P5/i5/s5 arms. Table 4 lists '
        'P7/i7/Read 2 arms. The authors have not confirmed whether the Table 5 '
        'heading was a copy error.</p>',
        '</details></main>'
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
