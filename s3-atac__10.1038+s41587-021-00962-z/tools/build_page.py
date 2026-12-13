#!/usr/bin/env python3
"""Build the diagram-centric s3-ATAC chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import s3atac as S
from chemdraw import oligo, protocol_graph_panels
from page import head, info, table
from protocol_views import SequencingReadout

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


def construction(graph) -> str:
    return protocol_graph_panels(graph, collapse_precursors=True, first_view=(
        ("tagmented_fragments", "nuclei"), ("sorted_tagged_nuclei", "tagmented_fragments"),
        ("switched", "released_tagged_dna"), ("library", "quenched_switched_dna"),
    ))


def read2_cycles() -> str:
    layout_rows = [(cycles, content) for cycles, content in S.read2_layout()]
    return f'''<h3>Read 2 before genomic DNA</h3>
{table(("Cycles", "Content"), layout_rows, scroll=False)}

'''


def render() -> str:
    graph = S.protocol_graph()
    return "\n".join([
        head("s3-ATAC library chemistry"), '<main class="wrap" data-protocol-complete="true">',
        '<h1>s3-ATAC &mdash; symmetrical-strand single-cell chromatin accessibility</h1>',
        info('Defining source: <a href="https://doi.org/10.1038/s41587-021-00962-z">Mulqueen et al., <i>Nature Biotechnology</i> (2021)</a>.'),
        '<h2>From the symmetrical tagmentation product to the indexed library</h2>',
        '<p>The starting Tn5 ends carry the same adapter design. A dU stops '
        'the first fill-in at the mosaic-end boundary, enabling adapter switching. '
        'The new s5 site enables the first i5 copy and the final indexed PCR.</p>',
        construction(graph),
        SequencingReadout(
            "submitted_library",
            note="The i5, i7 and inline Tn5 fields together identify the cell. "
                 "Read 1 starts in genomic DNA. Read 2 starts with the eight-base "
                 "Tn5 barcode and enters genomic DNA at cycle 29.",
            caption="Nextera Read 1 end and a TruSeq Read 2 end carrying the inline Tn5 barcode.",
            after_html="<p>Supplementary Table 5 shares Table 4’s i7 heading. Its row names "
                       "and P5-side sequences identify the Table 5 oligos as the i5 set.</p>",
        ).render(graph),
        '<details><summary>Oligo orders and Read 2 cycle breakdown</summary>',
        key_oligos(), read2_cycles(),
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
