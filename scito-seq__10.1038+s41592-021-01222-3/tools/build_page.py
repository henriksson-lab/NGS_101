#!/usr/bin/env python3
"""Build the original SCITO-seq feature-library first reading."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations

OUT = HERE.parent / "scito-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    library = graph.materials["feature_library"].state
    return "\n".join((
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<p>Droplet and staining-pool barcodes together assign antibody tags to a cell. '
        'The same tag read identifies the antibody, and the UMI distinguishes copies.</p>',
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        sp.read_spec_table(chem.READ_SPECS),
        panel(duplex_rows(library, label="feature library"), cls="long",
              caption="INFERRED — original 10x 3′ v3 feature library. Read 1 enters "
                      "the droplet barcode and UMI. Read 2 approaches the joint "
                      "antibody/staining-pool barcode from the other arm. The i7 "
                      "index demultiplexes samples. Exact study primer sites and "
                      "selected barcode sequences remain open."),
        '<p>The reported NovaSeq 6000 acquisition uses 28/8/98 cycles in '
        'Read 1, i7 and Read 2 order. The original paper also describes '
        'separate RNA co-measurement variants.</p>',
        '</section>', '<h2>Retained molecular route</h2>',
        '<p>The antibody splint carries the joint antibody and staining-pool '
        'identifier into the droplet. The feature-capture contact lets the bead '
        'primer copy that tag, adding its own droplet barcode and UMI. '
        'Preamplification and index PCR complete the selected feature library.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("feature_library", "cell_pools"),)),
        '<details><summary>Antibody splint assembly and removal of free oligos</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "antibody_tags", stop_steps={"conjugate_handles"}),
            caption="From conjugated antibody handles to purified splinted tags"),
        '</details>',
        '<details><summary>Conserved feature-primer contacts and vendor source scope</summary>',
        info(chem.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
