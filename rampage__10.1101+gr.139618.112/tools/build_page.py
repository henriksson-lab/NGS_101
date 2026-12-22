#!/usr/bin/env python3
"""Build original RAMPAGE library chemistry and readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import rampage as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import (duplex_rows, panel, protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_views import deposited_read_layouts, sequencing_limitation

OUT = HERE.parent / "rampage.html"


def render(protocol) -> str:
    graph = protocol.protocol_graph().require_publishable()
    plan = graph.sequencing["loaded_library"]
    library = plan.library
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return "\n".join((
        head(protocol.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{protocol.TITLE}</h1>', info(protocol.SOURCE),
        f'<p class="research-notes"><a href="{protocol.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1</strong> identifies the six-base inline library barcode and maps '
        'the transcription start. <strong>Read 2</strong> maps the downstream transcript and '
        'starts with a random-primer 15-mer used with alignment coordinates to classify duplicates.</p>',
        panel(duplex_rows(library, label="library", unpaired=unpaired), caption=protocol.FINAL_CAPTION),
        sequencing_limitation(plan),
        '<p>The template-switch oligo supplies the inline barcode. The defining study lists which of the 40 barcodes each sample used in Supplemental Table S1, which could not be obtained, so the drawing shows a barcode placeholder.</p>',
        '<h2>From a capped RNA 5′ end to a paired-end library</h2>',
        '<p>Template switching assigns the library barcode at the RNA 5′ end. Cap trapping '
        'enriches for cDNA copies that reach that end. The recovered cDNA then acquires the '
        'sequencing arms during PCR.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "library", stop_steps=frozenset({"prepare_rt_priming_mix"}),
            omit_unchanged=frozenset({"pool", "quench_periodate", "oxidation_cleanup",
                                      "rnase_cleanup", "cleanup_released_cdna"})),
            caption="From RT-primed RNA through cap trapping to the selected library"),
        '<details><summary>Full cap trapping, library preparation and other outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Read settings and processing</summary>',
        info(protocol.SEQUENCING_INTRO),
        sp.read_content_table(library, plan.primers, plan.read_lengths,
                              plan.read_uses, plan.acquired_roles),
        deposited_read_layouts(plan, "4–5 hour Drosophila embryo sample"), '</details>',
        '<details><summary>RAMPAGE primer orders and inline barcode provenance</summary><seq>',
        *oligo_rows(protocol.oligos()), '</seq>', info(protocol.CAVEAT), '</details>',
        '<details><summary>Custom Read 1 and SBS8 primer contacts</summary>',
        sp.section(library, plan.primers, required_roles=plan.required_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                   show_read_content=False),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(M), encoding="utf-8")
    print(f"wrote {OUT}")
