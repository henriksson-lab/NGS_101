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
        '<p><strong>Read 1</strong> identifies the RNA end after trimming two linker bases. '
        '<strong>Read 2</strong> identifies the nearby genomic DNA end after checking for '
        'the expected CT. The library carries a six-base index. Index acquisition is unassigned.</p>',
        sequencing_limitation(plan),
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        '<h2>From the recovered contact strand to the indexed library</h2>',
        '<p>The linker joins RNA to nearby DNA. Reverse transcription copies the RNA side, '
        'and the single strand released from the affinity beads carries both parts of the contact. '
        'The workflow follows that strand through circularization, opening and indexing.</p>',
        info("The iMARGI-specific protocol prints a linker phosphorothioate absent from the "
             "original MARGI printed oligo. This model follows the iMARGI oligo. The dATP "
             "and High-Fidelity PCR mix assignments follow the detailed reaction tables."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("library", "purified_ssdna"),
        )),
        '<details><summary>Read lengths, index status and processing</summary>',
        sp.read_spec_table(M.READ_SPECS, M.SEQUENCING_ENDING), '</details>',
        '<details><summary>Linker, dATP and PCR source conflicts</summary>',
        info(f'Published citation discrepancy:{discrepancies}'), info(note), '</details>',
        '<details><summary>iMARGI linker, cut oligo and PCR primer orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
