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
from protocol_views import sequencing_limitation
from page import head, info, table

OUT = HERE.parent / "scmnase-seq.html"


def sequencing(plan) -> str:
    lib = plan.library
    rows = []
    for primer in S.SEQ_PRIMERS:
        hit = sp.locate(lib, primer)
        if hit is None:
            raise ValueError(f"{primer.name} has no site")
        rows.append((html.escape(primer.role), html.escape(primer.name),
                     html.escape(", ".join(hit.covers)),
                     f"<code>{html.escape(hit.reads)}</code>&hellip;"))
    return "".join([
        '<h2>Sequencing</h2>',
        sequencing_limitation(plan),
        '<h3>Conditional TruSeq primer reference</h3>',
        sp.diagram(lib, S.SEQ_PRIMERS),
        table(("Read", "Primer", "Primer site", "First bases"), rows),
        sp.read_spec_table(tuple(sp.read_spec(role, plan.read_lengths.get(role), "MNase-protected genomic fragment",
                                                  plan.read_uses[role]) for role in plan.acquired_roles)),
    ])


def render() -> str:
    lib = S.final_library()
    graph = S.protocol_graph()
    return "\n".join([
        head("scMNase-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>scMNase-seq &mdash; MNase-protected DNA from one cell</h1>',
        info('Defining source: <a href="https://doi.org/10.1038/s41586-018-0567-3">Lai et al., <i>Nature</i> (2018)</a>.'),
        '<div class="caveat"><b>Adapter sequence.</b> The article supplement cites Barski et al. for universal-adapter ligation. Barski describes dA-tailing before ligation, supporting an inferred complementary 3′ dT adapter end. The deposited NIH3T3 sample GSM2906179 instead cites Jin et al. 2015, which describes Illumina-kit library preparation. Dotted adapter arm sequences are illustrative TruSeq references. The study oligo identities and index length remain unassigned.</div>',
        '<h2>Inferred key oligos</h2><seq>',
        oligo("Y-adapter, 3'-T strand", S.adapter_bottom()),
        oligo("Y-adapter, phosphorylated strand", S.adapter_top(), mods="/5Phos/"),
        oligo("PCR Primer 1.0", S.p5_primer()),
        oligo("indexed multiplexing primer", S.indexed_p7_primer()),
        '</seq>',
        info('Supplementary Methods pp. 2–3: stop MNase with SDS/EGTA, digest with proteinase K, then phenol–chloroform extraction and ethanol precipitation before adapter ligation. Index PCR uses 23 cycles, followed by 160–300 bp E-gel selection and paired-end HiSeq 2500 sequencing. The graph includes these source-described recovery steps; no carrier is introduced from the separate scDNase protocol.'),
        '<h2>Reaction workflow</h2>', protocol_graph_panels(graph, cls="long"),
        '<h2>Molecular details</h2>',
        '<h3>(1) Digest one lysed cell with micrococcal nuclease</h3>',
        panel(S.digested_fragment_scene().rows(), cls="small",
              caption="MNase removes exposed linker DNA and leaves protected genomic fragments."),
        '<h3>(2) INFERRED &mdash; end-repair and add one 3-prime A at each end</h3>',
        panel(S.a_tailed_fragment_scene().rows(), cls="small",
              caption="INFERRED — the dA-tail intermediate follows the cited Barski end preparation."),
        '<h3>(3) INFERRED &mdash; ligate the forked adapter</h3>',
        panel(S.adapter_scene().rows(), cls="small",
              caption="INFERRED — the illustrative TruSeq fork has a 12-bp stem. The ligation model assigns only the inferred 3′ dT donor end."),
        '<h3>(4) Amplify with indexed primers and size-select</h3>',
        panel([*Scene.duplex(list(lib), label="library",unpaired=("i7 reverse complement'",)).rows(), *annotation_rows(lib)],
              cls="small", caption="INFERRED — PCR-completed scMNase-seq library, P5 to P7'. The i7 sample index identifies the cell."),
        sequencing(graph.sequencing["library"]),
        '</div>',
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
