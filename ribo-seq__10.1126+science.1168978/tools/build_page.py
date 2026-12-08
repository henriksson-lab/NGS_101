#!/usr/bin/env python3
"""Build the original poly(A)-tail ribosome-footprint library."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import ribo_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import (duplex_rows, panel, protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info

OUT = HERE.parent / "ribo-seq.html"


def render(protocol) -> str:
    graph = protocol.protocol_graph().require_publishable()
    plan = graph.sequencing["ga2_configured_library"]
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return "\n".join((
        head(protocol.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{protocol.TITLE}</h1>', info(protocol.SOURCE),
        f'<p class="research-notes"><a href="{protocol.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1</strong> maps the ribosome-protected RNA in RNA-sense orientation. '
        'The added poly(A) tract follows the insert. Genomic A bases next to that tract can '
        'make the fragment end ambiguous.</p>',
        panel(duplex_rows(library, label="2009 footprint library", unpaired=unpaired),
              caption=protocol.FINAL_CAPTION),
        info("The two recorded supplement primer orders differ by one A. Only the "
             "oNTI202 order fully matches the calculated site. The loaded primer remains open."),
        '<h2>From a protected RNA footprint to the original poly(A)-tail library</h2>',
        info("Monosome-associated RNA yields protected footprints. The original workflow "
             "adds poly(A) before reverse transcription. The cDNA forms a circle, which "
             "is opened at the abasic spacer. The relinearized DNA supplies the template "
             "for amplification and final band recovery."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "library", stop_steps=frozenset({"select"}),
            omit_unchanged=frozenset({"neutralize_cdna", "recover_reopened_cdna"})),
            caption="From the selected footprint to the size-selected library"),
        '<details><summary>Full footprint selection, library preparation and other outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Read settings, alignment and length interpretation</summary>',
        sp.read_spec_table(protocol.READ_SPECS), info(protocol.SEQUENCING_ENDING), '</details>',
        '<details><summary>Alternate printed sequencing primer on the library</summary>',
        sp.diagram(library, (protocol.ALTERNATE_READ_PRIMER,),
                   caption="INFERRED — the alternate supplement order matches the representative library. The loaded primer remains unresolved."),
        '</details>',
        '<details><summary>Original oligo orders and later linker workflow scope</summary><seq>',
        *oligo_rows(protocol.oligos()), '</seq>', info(protocol.CAVEAT), '</details>',
        '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(M), encoding="utf-8")
    print(f"wrote {OUT}")
