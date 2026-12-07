#!/usr/bin/env python3
"""Build the NEBNext Ultra II USER-adaptor schematic."""
from __future__ import annotations
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "lib"))

import nebnext_user as N
import seqprimers as sp
from chemdraw import (Scene, annotation_rows, oligo, panel,
                      protocol_graph_panels, strand_row)
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations, sequencing_limitation

OUT = HERE.parent / "nebnext-ultra-ii-user.html"


def render() -> str:
    hp = N.hairpin_oligo()
    graph = N.protocol_graph()
    plan, = graph.sequencing.values()
    lib = plan.library
    return "\n".join([head("NEBNext Ultra II DNA library prep — USER adaptor"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>NEBNext Ultra II DNA Library Prep &mdash; USER-cleavable adaptor</h1>',
        '<p class="research-notes"><a href="01_nebnext-ultra-ii-user.html">Research notes</a></p>',
        info('Commercial workflow: NEBNext Ultra II DNA Library Prep E7645/E7103 with the non-indexed E7600 USER-cleavable hairpin and Set 1 dual-index PCR primers.'),
        '<h2>Sequencing readout</h2>',
        panel([*Scene.duplex(list(lib), label="retained library").rows(), *annotation_rows(lib)],
              cls="long", caption="PCR-completed library with the representative Set 1 dual index."),
        sequencing_limitation(plan),
        sp.section(lib, plan.primers,
                   acquisition_unspecified=plan.acquisition_unspecified,
                   intro="The standard primer footprints show compatible read starts. "
                         "The example i7 oligo index CGAGTAAT is read as ATTACTCG."),
        info('INFERRED — the precursor is drawn as blunt and the intermediate as dA-tailed '
             'within the combined End Prep reaction. The phased intermediate and 5′ groups remain unresolved.'),
        '<h2>How the library is made</h2>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("pcr_cleanup_kept", "tailed_dna"),)),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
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
