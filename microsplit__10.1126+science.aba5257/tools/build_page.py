#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import microsplit_graph as M
import seqprimers as sp
import splitseq as S
from chemdraw import Segment, oligo, protocol_graph_panels
from page import head, info

OUT = HERE.parent / "microsplit.html"
REFERENCE_CYCLES = {"Read 1": 74, "Read 2": 86, "Index 1 (i7)": 6}
REFERENCE_USES = {"Read 1": "include", "Read 2": "extract", "Index 1 (i7)": "demultiplex"}


def oligo_orders() -> str:
    rows = [
        oligo("Round-1 anchored dT primer", S.round1("microSPLiT"), mods="/5Phos/"),
        oligo("Round1_49 random-hexamer primer", M.hexamer_round1(), mods="/5Phos/"),
        oligo("Round-2 barcode oligo", S.round2(), mods="/5Phos/"),
        oligo("Round-3 barcode oligo", S.round3(), mods="/5Biosg/"),
        oligo("BC_0127 template-switch oligo",
              [Segment("DNA portion", S.TSO_BODY), Segment("3′ tail", "rGrG+G", placeholder=True)]),
    ]
    for code, sequence in (*M.SPLINTS.values(), *M.BLOCKERS.values(),
                           ("BC_0062", S.MICRO_PREAMP_FWD),
                           ("BC_0108", S.MICRO_PREAMP_REV),
                           ("BC_0243", M.BC_0243_TOP), ("BC_0244", M.BC_0244_BOTTOM),
                           ("BC_0027", S.MICRO_LIBRARY_FWD),
                           ("BC_0076 / TSBC07", S.MICRO_LIBRARY_REV)):
        rows.append(oligo(code, [Segment(code, sequence)]))
    return "<seq>" + "".join(rows) + "</seq>"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["selected_library"]
    return "\n".join([
        head("microSPLiT library chemistry"),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>microSPLiT &mdash; single-cell RNA indexing</h1>',
        info('<a href="https://doi.org/10.1126/science.aba5257">Kuchina et al. (2021)</a>. '
             'The illustrated native route follows <i>Bacillus subtilis</i> PY79 cDNA.'),
        '<h2>Sequencing readout</h2>',
        '<p>Read 1 covers transcript sequence. Read 2 starts with the UMI and reads '
        'the three cell barcodes across the intervening linker sequences. The i7 '
        'index identifies the sublibrary.</p>',
        '<p class="caveat">The 2019 preprint reports 74 bases for Read 1, 86 for Read 2 '
        'and 6 for the index. The <a href="https://doi.org/10.1038/s41596-024-01007-w">'
        '2024 procedure</a> recommends this layout with 74 or more bases for Read 1. '
        'The 2021 publication’s run cycles remain unverified.</p>',
        sp.read_content_table(plan.library, plan.primers, REFERENCE_CYCLES, REFERENCE_USES),
        sp.diagram(plan.library, plan.primers,
                   caption="INFERRED — retained barcode intervals and representative TSBC07 library"),
        '<h2>How the reads acquire their barcodes</h2>',
        '<p>After polyadenylation, reverse transcription and two splinted ligations '
        'add the cell identifiers. The finishing view follows the captured, amplified '
        'cDNA through fragmentation, adapter ligation, sample indexing and size selection.</p>',
        protocol_graph_panels(graph, first_view=(
            ("round3_cdna", "polyadenylated_cells"), ("selected_library", "amplified_cdna"),
        )),
        '<p class="caveat">The mirrored 2021 Table S3 marks BC_0243’s terminal C*T '
        'as phosphorothioated. The 2019 and 2024 tables print the same bases without '
        'the mark. The model uses the 2021 annotation. The original publisher '
        'attachment remains inaccessible for direct comparison.</p>',
        '<details><summary>Oligo orders and source revisions</summary>',
        oligo_orders(),
        '<p><a href="01_microsplit.html">Research notes</a></p>',
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
