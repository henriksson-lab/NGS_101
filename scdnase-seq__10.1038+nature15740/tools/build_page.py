#!/usr/bin/env python3
"""Build the diagram-centric scDNase-seq chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scdnase_seq as S
from chemdraw import oligo, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import PrimerBindingSection, render_annotations
from seqprimers import diagram, read_content_table

OUT = HERE.parent / "scdnase-seq.html"


def sequencing(graph) -> str:
    return PrimerBindingSection(
        terminal="library",
        title="Sequencing",
        heading="Reference Multiplexing-kit primer sites",
        show_read_content=False,
    ).render(graph)


def render() -> str:
    graph = S.protocol_graph()
    plan = graph.sequencing["library"]
    return "\n".join([
        head("scDNase-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>scDNase-seq (Pico-Seq) &mdash; DNase-accessible DNA from one cell</h1>',
        info('Defining source: <a href="https://doi.org/10.1038/nature15740">Jin et al., <i>Nature</i> (2015)</a>.'),
        '<h2>Sequencing readout</h2>',
        '<p>Read 1 maps DNase-accessible genomic DNA. The selected '
        '<a href="https://www.ebi.ac.uk/ena/browser/view/SRR2057611">mouse ES cell deposit</a> '
        'is single-end on HiSeq 2000 and averages 50 deposited bases per read. '
        'The general Methods report HiSeq 2500. The kit library shown here encodes a six-base i7 '
        'cell index. The study does not report its cycle counts or whether the i7 index was read.</p>',
        read_content_table(
            plan.library, plan.primers, plan.read_lengths, plan.read_uses,
            plan.required_roles, unassigned_roles=plan.unassigned_roles,
            read_length_basis=plan.read_length_basis,
        ),
        diagram(plan.library, (S.SEQ_PRIMERS[0],),
                caption="INFERRED — kit 1005709 library and Read 1 direction"),
        '<details><summary>Conditional sequencing primer sites</summary>',
        sequencing(graph), '</details>',
        '<h2>How the library is built</h2>',
        '<p>DNase I releases accessible genomic fragments from the cell. The inferred '
        'kit-end model shows how the fragments acquire a ligation-compatible end '
        'and the read arms. Index PCR and two gel selections favor short target DNA. '
        'The circular carrier is introduced during digest recovery; its later '
        'contribution to the library remains unresolved.</p>',
        protocol_graph_panels(
            graph, cls="long", collapse_precursors=True,
            first_view=(("digested_fragments", "cell"),
                        ("selected_amplicons", "recovered_dna"),
                        ("library", "selected_amplicons")),
        ),
        '<details><summary>Kit oligo orders and PCR contacts</summary>',
        '<p>The <a href="https://manualzz.com/doc/10606272/illumina-pe-930-1002--pe-102-1001--pe-102-1002-dna-sequen...">'
        'Illumina kit 1005709 guide</a> lists two InPE primers and a distinct six-base index primer '
        'for one PCR. The page draws the study\u2019s first PCR with all three, as inferred kit chemistry; '
        'the Methods name only the index primers and do not print which index each cell received.</p>',
        '<seq>',
        oligo("Y-adapter, 3'-T strand", S.adapter_bottom()),
        oligo("Y-adapter, phosphorylated strand", S.adapter_top(), mods="/5Phos/"),
        oligo("PCR Primer InPE 1.0", S.p5_primer()),
        oligo("PCR Primer InPE 2.0", S.p7_preindex_primer()),
        oligo("PCR Primer Index 1–12 family", S.indexed_p7_primer()),
        '</seq>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details></div>',
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
