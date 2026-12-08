#!/usr/bin/env python3
"""Build the oxBS and matched bisulfite schematic."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import HandoffSection, assemble_page

OUT = HERE.parent / "oxbs-seq.html"


def render() -> str:
    spec = chem.SPEC
    graph = spec.protocol_graph()
    endpoints = []
    for title, library, caption in (
        ("2013 oxBS reference endpoint", spec.FINAL_LIBRARY, spec.FINAL_CAPTION),
        *spec.EXTRA_MOLECULAR_STATES,
    ):
        unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
        endpoints.extend((f"<h3>{title}</h3>",
                          panel(duplex_rows(library, label="library", unpaired=unpaired),
                                cls="long", caption=caption)))
    return assemble_page(graph, (
        head(spec.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{spec.TITLE}</h1>', info(spec.SOURCE),
        '<p>The displayed libraries follow the published 2013 sonicated TruSeq '
        'reference. The defining 2012 oxRRBS library construction has a separate '
        'source scope.</p>',
        f'<p class="research-notes"><a href="{spec.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Both libraries report unmodified C as T and 5mC as C. Original '
        '5hmC reports C in ordinary BS and T in oxBS. Compare C calls between '
        'the matched libraries to estimate 5hmC.</p>',
        sp.read_spec_table(spec.READ_SPECS),
        info(spec.SEQUENCING_ENDING),
        '<p>The 2013 reference shows inferred TruSeq dT and insert dA junction bases. '
        'The complete historical strand orders remain open.</p>',
        *endpoints, AnnotationSlot.INTRO,
        '<h2>From the shared adapter-ligated DNA to the two readouts</h2>',
        '<p>Split the adapted DNA before oxidation. In the oxBS aliquot, '
        'oxidation converts 5hmC to 5fC. The ordinary BS aliquot goes '
        'directly to bisulfite. Each library carries its own conversion outcome '
        'into PCR.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("adapted_dna", "control_mix"), ("ox_aliquot", "step9_purified"),
            ("oxidized_dna", "water_exchanged"),
            ("oxbs_bisulfite_incubated", "oxidized_eluate"),
            ("oxbs_epitect_desulfonated", "oxbs_epitect_bound"),
            ("oxbs_amplified", "oxbs_pcr_input"),
            ("bs_bisulfite_incubated", "bs_aliquot"),
            ("bs_epitect_desulfonated", "bs_epitect_bound"),
            ("bs_amplified", "bs_pcr_input"),
        )),
        '<details><summary>Historical library roles and source interpretation</summary>',
        info(spec.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, HandoffSection(),
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
