#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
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
        sp.read_spec_table(M.READ_SPECS),
        panel(native.rows(omit=("other",)), cls="long",
              caption="2014 yeast affinity-purified library. The regional TruSeq "
                      "stem is inferred and the distal primer and index regions remain unassigned."),
        '<p>The published yeast method specifies 25 cycles per mate on HiSeq 2000. '
        'The matched Reb1 archive record SRR824704 reports an average of '
        '48 bases per paired spot. '
        'The native index acquisition and exact primer landing remain unassigned.</p>',
        '<h2>From native chromatin to protected fragments</h2>',
        '<p>MNase cuts exposed DNA. The combined soluble fractions supply both '
        'the affinity-purified material and its matched input. Purified '
        'factor-associated DNA receives library ends before PCR.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("digested_chromatin", "native_nuclei"),
            ("capture_input", "soluble_complexes"),
            ("immunoprecipitate", "capture_input"),
            ("ip_repaired", "native_ip_dna"),
            ("ip_tailed", "ip_repair_s300_kept"),
            ("ip_adapted", "ip_tail_s300_kept"),
            ("ip_amplified", "ip_postligation_beads_kept"),
        )),
        M.ORSI_ADAPTER_REFERENCE,
        '<details><summary>Later Orsi oligo orders and historical source scope</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        info(M.CAVEAT), handoff_section(graph),
        '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
