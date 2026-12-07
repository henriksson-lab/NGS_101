#!/usr/bin/env python3
"""Build the diagram-centric scMNase-seq chemistry page."""
from __future__ import annotations

import html
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scmnase_seq as S
import seqprimers as sp
from chemdraw import Scene, annotation_rows, oligo, panel, protocol_graph_panels
from protocol_views import render_annotations, sequencing_limitation
from protocol_graph import AnnotationSlot
from page import head, info, table

OUT = HERE.parent / "scmnase-seq.html"


def sequencing(plan, lib) -> str:
    rows = []
    for primer in S.SEQ_PRIMERS:
        hit = sp.locate(lib, primer)
        if hit is None:
            raise ValueError(f"{primer.name} has no site")
        rows.append((html.escape(primer.role), html.escape(primer.name),
                     html.escape(", ".join(hit.covers)),
                     f"<code>{html.escape(hit.reads)}</code>&hellip;"))
    read_specs = tuple(
        sp.read_spec(role, plan.read_lengths.get(role), "MNase-protected genomic fragment",
                     plan.read_uses[role])
        for role in plan.acquired_roles
    )
    return "".join([
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(read_specs),
        sequencing_limitation(plan),
        '<details><summary>Conditional TruSeq primer sites</summary>',
        sp.diagram(lib, S.SEQ_PRIMERS),
        table(("Read", "Primer", "Primer site", "First bases"), rows),
        '</details>',
    ])


def render() -> str:
    graph = S.protocol_graph()
    lib = graph.materials["library"].state
    return "\n".join([
        head("scMNase-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>scMNase-seq &mdash; MNase-protected DNA from one cell</h1>',
        info('Paired-end HiSeq 2500 reads map MNase-protected DNA fragments. '
             '<a href="https://doi.org/10.1038/s41586-018-0567-3">Lai et al., <i>Nature</i> (2018)</a>.'),
        '<p class="caveat">The ligation diagram uses an inferred Illumina 1005709 adapter. '
        'The study’s exact adapter stock, index and run lengths remain unassigned.</p>',
        '<h2>Library preparation</h2>',
        protocol_graph_panels(graph, cls="long"),
        sequencing(graph.sequencing["submitted_library"], lib),
        '<details><summary>Adapter sources and full oligo orders</summary>',
        '<p>The supplementary method cites '
        '<a href="https://doi.org/10.1016/j.cell.2007.05.009">Barski et al.</a> for Solexa '
        'ligation after dA tailing. The deposited mESC sample '
        '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2906179">GSM2906179</a> '
        'cites <a href="https://doi.org/10.1038/nature15740">Jin et al.</a>, whose Illumina '
        'library method refers to <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC3805781/">Hu et al.</a> '
        'Hu names kit 1005709. The <a href="' + S.MULTIPLEX_OLIGO_URL +
        '">Illumina oligo table</a> supplies both full strands.</p>',
        '<seq>',
        oligo("Kit 1005709 universal adapter, 3′ dT strand", S.adapter_bottom()),
        oligo("Kit 1005709 universal adapter, 5′-phosphorylated strand", S.adapter_top(), mods="/5Phos/"),
        oligo("PCR Primer 1.0 reference", S.p5_primer()),
        oligo("Indexed multiplexing primer reference", S.indexed_p7_primer()),
        '</seq>',
        '<p><a href="01_scmnase-seq.html">Research notes</a></p>',
        '</details>',
        '<details><summary>Additional molecular diagrams</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        panel([*Scene.duplex(list(lib), label="library",
                             unpaired=("i7 reverse complement'",)).rows(), *annotation_rows(lib)],
              cls="small", caption="INFERRED — PCR-completed scMNase-seq library. "
              "The example i7 index identifies the cell."),
        '</details>',
        '</div>',
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
