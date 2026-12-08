#!/usr/bin/env python3
"""Build the NEBNext Ultra II USER-adaptor schematic."""
from __future__ import annotations
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "lib"))

import nebnext_user as N
import seqprimers as sp
from chemdraw import (annotation_rows, oligo, panel, protocol_graph_panels,
                      revcomp, strand_row, workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "nebnext-ultra-ii-user.html"


def render() -> str:
    hp = N.hairpin_oligo()
    graph = N.protocol_graph()
    plan, = graph.sequencing.values()
    lib = plan.library
    workflow = workflow_from_protocol_graph(
        graph, "library_after_qc",
        omit_unchanged=frozenset({"ligation_cleanup", "pcr_cleanup", "allocate_bioanalyzer_qc"}),
    )
    return "\n".join([head("NEBNext Ultra II DNA library prep — USER adaptor"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>NEBNext Ultra II DNA Library Prep &mdash; USER-cleavable adaptor</h1>',
        '<p class="research-notes"><a href="01_nebnext-ultra-ii-user.html">Research notes</a></p>',
        info('Commercial workflow: NEBNext Ultra II DNA Library Prep E7645/E7103 with the non-indexed E7600 USER-cleavable hairpin and Set 1 dual-index PCR primers.'),
        '<h2>Sequencing readout</h2>',
        '<p>In a paired-end run, <strong>Read 1 and Read 2</strong> enter opposite ends of the DNA insert. '
        '<strong>Index 1 (i7) and Index 2 (i5)</strong> identify the sample in a dual-index run. '
        f'The example i701 reads <code>{N.I7_READ}</code>. The E7600 guide lists '
        f'<code>{N.I5}</code> and <code>{revcomp(N.I5)}</code> for i501 in its forward-strand '
        'and reverse-complement workflows, respectively.</p>',
        sp.diagram(lib, plan.primers, caption="PCR-completed library with representative i501 and i701 indexes."),
        '<p>The diagram shows compatible primer directions. Read lengths and the i5 '
        'orientation depend on the sequencing run.</p>',
        '<details><summary>Primer sites and compatible read starts</summary>',
        sp.section(lib, plan.primers,
                   acquisition_unspecified=plan.acquisition_unspecified),
        '</details>',
        '<h2>How the library is made</h2>',
        info('INFERRED — the precursor is drawn as blunt and the intermediate as dA-tailed '
             'within the combined End Prep reaction. The intermediate timing and 5′ groups remain unresolved. '
             'One PCR primer site requires a copied arm. The complete founding-cycle duplex remains unresolved.'),
        workflow_panel(workflow, cls="long", caption="Fragmented double-stranded DNA to dual-index library"),
        '<details><summary>Full preparation, cleanup branches and material outcomes</summary>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '<details><summary>USER-cleavable adaptor and primer contact references</summary>',
        '<p>The <a href="https://www.neb.com/faqs/can-i-use-this-nebnext-kit-with-adaptors-and-primers-from-other-vendors-than-neb">vendor compatibility FAQ</a> also permits testing other T-overhang adaptors. Full-length indexed UMI adaptors use their own configuration.</p>',
        '<seq>' + oligo("NEBNext Adaptor", list(hp), mods="/5Phos/", three="-3′; * = phosphorothioate bond before the terminal T") + '</seq>',
        panel([strand_row(hp), *annotation_rows(hp)], cls="long", caption="One 65-nt oligo: a verified 12-bp stem, 40-nt loop with dU, and phosphorothioate-protected 3′ dT overhang."),
        N.HAIRPIN_TOPOLOGY.folded_panel(
            "The same 65-nt adaptor folded base by base. The paired 12-nt arms form the "
            "stem; the 40-nt dU-containing interval is the loop, and the terminal 3′ T "
            "remains outside the stem as the ligating overhang."),
        '</details>', '</div>'])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__": main()
