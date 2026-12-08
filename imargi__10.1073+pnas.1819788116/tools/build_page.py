#!/usr/bin/env python3
"""Build the native iMARGI workflow and readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page, sequencing_limitation

OUT = HERE.parent / "imargi.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    plan, = graph.sequencing.values()
    library = plan.library
    unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
    note, discrepancies = M.CAVEAT.split('Published citation discrepancy:', 1)
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.SEQUENCING_ENDING),
        sequencing_limitation(plan),
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        '<h2>From the RNA–DNA contact to the indexed chimera</h2>', info(M.SUMMARY),
        info("The iMARGI-specific protocol prints a linker phosphorothioate absent from the "
             "original MARGI printed oligo. This model follows the iMARGI oligo. The dATP "
             "and High-Fidelity PCR mix assignments follow the detailed reaction tables."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("contact_chimera", "rna_3oh"),
            ("cdna_chimera", "biotin_removed"),
            ("released_ssdna", "washed_phos"),
            ("relinearized_ssdna", "purified_ssdna"),
            ("amplified_library", "production_aliquot"),
            ("library", "purified_pcr"),
        )),
        '<details><summary>Linker, dATP and PCR source conflicts</summary>',
        info(f'Published citation discrepancy:{discrepancies}'), info(note), '</details>',
        '<details><summary>iMARGI linker, cut oligo and PCR primer orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
