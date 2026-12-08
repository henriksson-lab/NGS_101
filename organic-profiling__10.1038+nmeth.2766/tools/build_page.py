#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_views import handoff_section

OUT = HERE.parent / "organic-profiling.html"


def render() -> str:
    graph = M.protocol_graph()
    native = graph.materials["ip_library"].state
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>The selected native yeast workflow uses the 80 mM salt branch. '
        'Affinity purification enriches DNA protected from MNase by the '
        'bound factor and associated chromatin.</p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Both mates face inward from opposite ends of each protected genomic '
        'fragment. The mapped endpoints report fragment position and span. '
        'The matched total-digest input provides a comparison for the '
        'affinity-purified footprint signal.</p>',
        panel(native.rows(omit=("other",)), cls="long",
              caption="2014 yeast affinity-purified library. The regional TruSeq "
                      "stem is inferred and the distal primer and index regions remain unassigned."),
        '<p>The published yeast method specifies 25 cycles per mate on HiSeq 2000. '
        'The matched Reb1 archive record SRR824704 reports an average of '
        '48 bases per paired spot. '
        'The native index acquisition and exact primer landing remain unassigned.</p>',
        '<h2>From protected chromatin fragments to the affinity-purified library</h2>',
        '<p>MNase cuts exposed DNA. The combined soluble fractions supply both '
        'the affinity-purified material and its matched input. Purified '
        'factor-associated DNA receives library ends before PCR.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "ip_library", stop_steps=frozenset({"solubilize"}),
            omit_unchanged=frozenset({"ip_repair_phenol", "ip_repair_s300", "ip_tail_phenol",
                                      "ip_tail_s300", "ip_postligation_beads", "ip_postpcr_beads"})),
            caption="From pooled soluble chromatin through affinity capture to the protected DNA library"),
        '<details><summary>Matched total-digest input library</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "input_library", stop_steps=frozenset({"solubilize"}),
            omit_unchanged=frozenset({"input_repair_phenol", "input_repair_s300", "input_tail_phenol",
                                      "input_tail_s300", "input_postligation_beads", "input_postpcr_beads"})),
            caption="From the independent total digest aliquot to its sequencing library"),
        '</details>',
        '<details><summary>Full MNase digestion, library preparation and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Paired-end run settings</summary>', sp.read_spec_table(M.READ_SPECS), '</details>',
        '<details><summary>Later Orsi oligo orders and historical source scope</summary>',
        M.ORSI_ADAPTER_REFERENCE,
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        info(M.CAVEAT), handoff_section(graph),
        '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
