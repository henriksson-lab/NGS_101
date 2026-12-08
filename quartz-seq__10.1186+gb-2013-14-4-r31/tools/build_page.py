#!/usr/bin/env python3
"""Build the diagram-centric Quartz-Seq chemistry page."""
from __future__ import annotations

import html
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import quartz_seq as Q
import seqprimers as sp
from chemdraw import Segment, duplex_rows, oligo, panel, protocol_graph_panels
from page import head, info, table


OUT = HERE.parent / "quartz-seq.html"


def seg(name, top, tag=None, **kw):
    return Segment(name=name, top=top, tag=tag, **kw)


def oligos() -> str:
    rows = [
        oligo("RT primer", Q.rt_primer()),
        oligo("Tagging primer", Q.tagging_primer()),
        oligo("Suppression primer", [seg("G", "G"), seg("M handle", Q.M, "tso")],
              mods="/5Amine/"),
        oligo("TRSU adapter strand", [seg("P5 + Read 1", Q.TRSU, "p5+r1")],
              three="-3' (terminal phosphorothioate)"),
        oligo("TRSI-2 adapter strand", [seg("Index 1 primer", Q.TRSI2[:33], "r2"),
                                         seg("i7", Q.TRSI2_INDEX, "cbc"),
                                         seg("P7 reverse complement", Q.TRSI2[-24:], "p7")],
              mods="/5Phos/", three="-3' (terminal phosphorothioate)"),
    ]
    return "<h2>Key oligos</h2>\n<seq>\n" + "\n".join(rows) + "\n</seq>"



def sequencing(graph) -> str:
    plan = graph.sequencing["submitted_library"]
    lib = plan.library
    rows = []
    for primer, hit in Q.primer_landings():
        rows.append((html.escape(primer.role), html.escape(primer.name),
                     html.escape(", ".join(hit.covers)),
                     f"<code>{html.escape(hit.reads)}</code>&hellip;"))
    return f'''<h2 id="sequencing-readout">Sequencing</h2>
{info('The 50-base mates read cDNA. The six-base sample index identifies the library tube and its source cell. Acquired index-cycle count remains unassigned.')}
{sp.read_content_table(lib, plan.primers, plan.read_lengths, read_uses=plan.read_uses,
    acquired_roles=plan.acquired_roles)}
{panel(duplex_rows(lib, label="original Quartz-Seq library"),
       caption="The original TRSU/TRSI-2 library with the six-base sample index and cDNA insert")}
<details><summary>Sequencing-primer placement</summary>
{sp.diagram(lib, plan.primers)}
{table(("Read", "Primer", "Primer site", "First bases"), rows)}
</details>
'''


def main() -> None:
    graph = Q.protocol_graph().require_publishable()
    construction = ('<h2>From poly(A)-tagged cDNA to an indexed library</h2>'
                    + info("Anchored reverse transcription copies the RNA. RNase H and TdT "
                           "act in the same tailing mixture, and the added cDNA poly(dA) tail "
                           "allows the tagging primer to copy the other strand. Suppression PCR "
                           "enriches the whole-transcript cDNA, which is sheared and given indexed "
                           "library ends.")
                    + protocol_graph_panels(graph, collapse_precursors=True, first_view=(
                        ("first", "primed_rna"),
                        ("wta_1", "primer_digested"),
                        ("fragmented", "shear_input"),
                        ("repaired", "fragment_cleanup_retained"),
                        ("tailed_fragments", "repair_cleanup_retained"),
                        ("ligated", "a_tail_cleanup_retained"),
                        ("amplified_library", "ligation_cleanup_2_retained"),
                    )))
    page = "\n".join([head("Quartz-Seq library chemistry"),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>Quartz-Seq &mdash; poly(A)-tagging whole-transcript amplification</h1>',
        info('Defining source: <a href="https://doi.org/10.1186/gb-2013-14-4-r31">Sasagawa et al., <i>Genome Biology</i> (2013)</a>.'),
        '<p class="research-notes"><a href="01_quartz-seq.html">Research notes</a></p>',
        sequencing(graph), construction,
        '<details><summary>Oligo orders</summary>', oligos(), '</details></div>'])
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
