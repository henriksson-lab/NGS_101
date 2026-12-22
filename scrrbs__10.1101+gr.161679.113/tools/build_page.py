#!/usr/bin/env python3
"""Build original mouse single-cell RRBS production and readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scrrbs as M
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_views import SequencingReadout, SourceRead, assemble_page
from protocol_graph import AnnotationSlot

OUT = HERE.parent / "scrrbs.html"


def render() -> str:
    graph = M.protocol_graph()
    readout = SequencingReadout(
        "qc_released_library",
        caption="Inferred TruSeq-class duplex and CAGATC index for GSE47343 mESC Single Cell5",
        note="The full distal arms are visible in short archived molecules. Longer archived "
             "molecules preserve both primer-region starts. The reported gel target was "
             "200–500 bp. These observations leave the PAGE recovery boundary open.",
        reads=(
            SourceRead("Read 1", None, "One end of the converted fragment. Mouse reads supply "
                       "genomic methylation calls. Lambda reads estimate conversion.", "include"),
            SourceRead("Read 2", None, "The opposite end of the same fragment.", "include"),
        ),
    )
    route = workflow_from_protocol_graph(
        graph, "qc_released_library", stop_steps={"mspi_digest"},
        omit_unchanged={"between_rounds", "allocate_final_qc", "release_library_after_qc",
                        "recover_selected_library"},
    )
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p><a href="{M.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From the MspI fragment to the selected library</h2>',
        '<p>MspI defines the fragment boundaries. Filled, dA-tailed ends receive the '
        'premethylated adapters. Bisulfite changes unprotected cytosines in the insert. '
        'Uracil in the recovered originals yields thymine in ordinary PCR daughters. '
        'Native PAGE supplies the reported library size selection.</p>',
        workflow_panel(route, cls="long", caption="Retained single-cell mouse RRBS production"),
        readout.render(graph),
        '<details><summary>Complete preparation, sizing and quantification</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Original PCR limits and separate 2015 primer orders</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
