#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import Scene, panel, protocol_graph_panels
from page import head, info
from protocol_views import handoff_section

OUT = HERE.parent / "disco.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    final = Scene()
    final.strand("bead end to Tn5 end", plan.library.segments,
                 label="regional bead-end library order")
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The author protocol recommends 20 bases for Read 1 with the custom '
        'SeqB primer and 50 bases for Read 2 on NextSeq. Read 1 covers the '
        'bead-derived cell barcode and UMI. Read 2 enters cDNA from the Tn5 end. '
        'The exact barcode/UMI split and the sample-index acquisition remain open.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, unassigned_roles=plan.unassigned_roles,
                              read_length_basis=plan.read_length_basis),
        panel(final.rows(), cls="long",
              caption="The known P5 SMART end places SeqB before the bead-derived identifiers. "
                      "The opposite primer placement and exact Tn5/i7 bases remain unassigned."),
        '<h2>From one paired cell and bead to the selected RNA library</h2>',
        '<p>The capture bead contributes the cell barcode and UMI during '
        'reverse transcription. Template switching adds the opposite PCR '
        'handle. SMART amplification and tagmentation are followed by selection '
        'of fragments that retain the bead end.</p>',
        '<p>The bench and journal descriptions differ in P5 SMART primer lettering '
        'and final cleanup. This view follows the author bench protocol.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("occupied_droplet", "cells_and_beads"), ("captured_beads", "occupied_droplet"),
            ("switched_cdna", "captured_beads"), ("amplified_cdna", "first_pcr_copy"),
            ("tagmented", "purified_cdna"), ("indexed_pcr", "library_extended"),
        )),
        '<details><summary>Oligo orders, SeqB placement and source scope</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(plan.library, plan.primers, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths, unassigned_roles=plan.unassigned_roles,
                   read_length_basis=plan.read_length_basis, show_read_content=False),
        info(M.CAVEAT), info(M.SEQUENCING_UNAVAILABLE), handoff_section(graph),
        '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
