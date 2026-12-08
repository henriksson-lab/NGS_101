#!/usr/bin/env python3
"""Build the 2019 bulk CUT&Tag first-reading page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import cut_tag as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import (duplex_rows, panel, protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_views import deposited_read_layouts, handoff_section, sequencing_limitation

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
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        '<p><strong>Read 1 and Read 2</strong> map opposite ends of genomic fragments '
        'tagged near the antibody-bound chromatin target. The i7 side carries the '
        'sample index and the i5 side is shared. Native index acquisition and '
        'sequencing-primer positions remain open.</p>',
        '<p>The K562 H3K27me3 bulk example deposits two 25-base mates. '
        'The nominal 100-base spot in ENA differs from the deposited read statistics.</p>',
        panel(duplex_rows(endpoint, label="A/B endpoint", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        '</section>',
        '<h2>Retained molecular route</h2>',
        '<p>Antibody-tethered pA–Tn5 transfers the adapter ends near the target. '
        'After DNA recovery, gap filling makes the depicted A/B ends amplifiable '
        'and PCR adds the outer library regions.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "amplified_library", stop_steps=frozenset({"target_chromatin"}),
            omit_unchanged=frozenset({"stop_tagmentation"})),
            caption="From antibody-targeted chromatin to the indexed A/B library"),
        '<p>The published article uses AMPure for DNA recovery before PCR. The '
        'March 2019 protocol v1 instead uses organic extraction and ethanol '
        'precipitation for that recovery.</p>',
        '<details><summary>Full tagmentation, library preparation and other outcomes</summary>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True), '</details>',
        '<details><summary>Read settings and sample index</summary>',
        info(M.SEQUENCING_ENDING), sp.read_spec_table(M.READ_SPECS), deposited_read_layouts(plan),
        '<p><a href="https://www.ebi.ac.uk/ena/browser/api/xml/SRR8383504">ENA</a> specifies a '
        '100-base spot and mate starts at bases 1 and 26. The SRA record for the same run '
        'reports both deposited mates as 25 bases with zero standard deviation. These statistics '
        'give the deposited spans. The physical cycle mask remains unassigned.</p>', '</details>',
        '<details><summary>Candidate i7 contact, oligo orders and source limits</summary>',
        topology, '<h3>Oligo orders</h3><seq>', *oligo_rows(M.oligos()), '</seq>',
        info(M.CAVEAT), sequencing_limitation(plan), handoff_section(graph),
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
