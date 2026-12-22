#!/usr/bin/env python3
"""Build the native iMARGI workflow and readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import SequencingReadout, SourceRead, assemble_page


OUT = HERE.parent / "imargi.html"


def render() -> str:
    graph = M.protocol_graph()
    note, discrepancies = M.CAVEAT.split('Published citation discrepancy:', 1)
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>The linker joins RNA to nearby DNA in the nucleus. Reverse transcription copies '
        'the RNA, and the recovered contact strand retains both sides. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From the RNA–DNA contact to the indexed library</h2>',
        '<p>The open route uses Wu et al.’s dedicated iMARGI gel workup. The earlier MARGI '
        'method cited in the defining article uses AMPure selection. Both descriptions '
        'use NEBNext universal and indexed PCR primers. The printed linker '
        'phosphorothioate difference is recorded below.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("captured_chimera", "chromatin"),
            ("purified_ssdna", "captured_chimera"),
            ("production_aliquot", "purified_ssdna"),
            ("library", "production_aliquot"),
        )),
        SequencingReadout(
            "library", caption=M.FINAL_CAPTION,
            note=("The paper reports 2 × 100 cycles on HiSeq 4000. Read 1 starts with "
                  "two random linker bases, which are trimmed before RNA alignment. "
                  "The model shows the AluI-cut class that yields the expected CT at "
                  "the start of Read 2."),
            reads=tuple(SourceRead(role, count, M.READ_CONTENT[role], M.READ_USES[role])
                        for role, count in M.READ_LENGTHS.items()),
        ),
        '<details><summary>Linker, dATP and PCR source differences</summary>',
        info(f'Published citation discrepancy:{discrepancies}'), info(note), '</details>',
        '<details><summary>iMARGI linker, cut oligo and PCR primer orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
