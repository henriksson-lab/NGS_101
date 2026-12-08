#!/usr/bin/env python3
"""Build the 2019 bulk CUT&Tag first-reading page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import cut_tag as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import handoff_section, sequencing_limitation

OUT = HERE.parent / "cut-tag.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["submitted_pool"]
    endpoint = plan.library
    unpaired = tuple(part.name + "'" for part in endpoint if part.is_role_token())
    topology = "\n".join(f'<h3>{title}</h3>{markup}' for title, markup in M.TOPOLOGY_PANELS)
    return "\n".join((
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>In original bulk CUT&amp;Tag, paired reads locate the genomic fragments '
        'tagged near the chromatin target recognized by the antibody.</p>',
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        info(M.SEQUENCING_ENDING),
        sp.read_spec_table(M.READ_SPECS),
        panel(duplex_rows(endpoint, label="A/B endpoint", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        '<p>Read 1 and Read 2 enter the genomic insert from opposite ends. The bulk '
        'PCR uses a shared i5-side primer and a sample-specific i7-side primer. The '
        'diagram shows one source-allowed i7 family. Exact bulk run-primer sites '
        'and index acquisition remain open.</p>',
        '</section>',
        '<h2>Retained molecular route</h2>',
        '<p>Antibody-tethered pA–Tn5 transfers the adapter ends near the target. '
        'After DNA recovery, gap filling makes the depicted A/B ends amplifiable '
        'and PCR adds the outer library regions.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("gapped_ab", "targeted_cells"),
                                          ("amplified_library", "recovered_dna"))),
        '<p>The published article uses AMPure for DNA recovery before PCR. The '
        'March 2019 protocol v1 instead uses organic extraction and ethanol '
        'precipitation for that recovery.</p>',
        '<details><summary>Candidate i7 contact, oligo orders and source limits</summary>',
        topology, '<h3>Oligo orders</h3><seq>', *oligo_rows(M.oligos()), '</seq>',
        info(M.CAVEAT), sequencing_limitation(plan), handoff_section(graph),
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
