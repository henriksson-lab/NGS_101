#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import snmc_seq2 as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import (duplex_rows, panel, protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_views import handoff_section, sequencing_limitation

OUT = HERE.parent / "snmc-seq2.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    library = plan.library
    unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From one nucleus to the indexed methylome library</h2>',
        '<p>Bisulfite treatment creates uracil at converted sites. The RP-H '
        'primer creates a copy and adds the inline cell barcode before pooling. '
        'Adaptase adds a variable 3′ tail and an adapter stub before indexing PCR. '
        'Three SPRI cleanups recover the indexed product. The purified column pools '
        'are normalized and combined for sequencing.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "library", stop_steps=frozenset({"release_dna"}),
            omit_unchanged=frozenset({"recover_bs", "purify_primed", "wash_priming_beads",
                                      "transfer_priming_eluate"})),
            caption="From released nuclear DNA to the normalized sequencing pool"),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p><strong>Read 1 and Read 2</strong> map copies of bisulfite-treated DNA. '
        'Unmodified C is copied as T, while 5mC and 5hmC are read as C. '
        'The inline RP-H barcode and two 10-base index codes identify the nucleus. '
        'The synthetic Adaptase tail lies at the start of Read 2. '
        'The tail sequence and length vary. INFERRED — the adapter stub is drawn as the '
        'standard TruSeq Read 2 site, because Read 2 begins on the tail and the printed P7 '
        'primer matches that site; Swift does not print the stub.</p>',
        panel(duplex_rows(library, label="representative indexed library", unpaired=unpaired),
              cls="long", caption=M.FINAL_CAPTION),
        sp.read_spec_table(M.READ_SPECS),
        sequencing_limitation(plan),
        '</section>',
        '<details><summary>Full nuclear preparation, library recovery and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Oligo orders, representative indexes and Adaptase limits</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        info(M.CAVEAT), handoff_section(graph),
        '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
