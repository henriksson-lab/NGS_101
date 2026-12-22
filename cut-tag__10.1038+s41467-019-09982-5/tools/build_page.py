#!/usr/bin/env python3
"""Build the 2019 bulk CUT&Tag first-reading page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import cut_tag as M
from batch_page import oligo_rows
from chemdraw import (protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_views import SequencingReadout, SourceRead, handoff_section

OUT = HERE.parent / "cut-tag.html"


def render() -> str:
    graph = M.protocol_graph()
    return "\n".join((
        head(M.TITLE),
        '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p><a href="{M.NOTES}">Research note</a> · <a href="#sequencing-readout">Readout</a></p>',
        '<h2>Retained molecular route</h2>',
        '<p>Antibody-tethered pA–Tn5 transfers the adapter ends near the target. '
        'Gap filling copies the two staggered ends. Primers then add P5 and P7 during PCR, '
        'and AMPure selection recovers the amplified DNA.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "library", stop_steps=frozenset({"target_chromatin"}),
            omit_unchanged=frozenset({"stop_tagmentation"})),
            caption="From antibody-targeted chromatin to the retained A/B library"),
        '<p>The published article uses AMPure for DNA recovery before PCR. The '
        'March 2019 protocol v1 uses organic extraction and ethanol precipitation at that step.</p>',
        SequencingReadout('submitted_pool',
            note='Read 1 and Read 2 enter opposite ends of the genomic insert. The drawing shows '
                 'compatible Nextera footprints and one shared i5 primer for the bulk library. '
                 'The i7 primer supplies the sample index.',
            caption=M.FINAL_CAPTION,
            reads=(SourceRead('Read 1', 'Run-specific', 'Target-proximal genomic DNA from the A end.', 'include'),
                   SourceRead('Read 2', 'Run-specific', 'Target-proximal genomic DNA from the B end.', 'include'))).render(graph),
        '<details><summary>Full tagmentation, library preparation and other outcomes</summary>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True), '</details>',
        '<details><summary>Adapter orders, sample-index families and archive settings</summary>',
        '<h3>Loaded Tn5 oligos</h3><seq>', *oligo_rows(M.oligos()), '</seq>',
        info(M.CAVEAT),
        '<p><a href="https://www.ebi.ac.uk/ena/browser/api/xml/SRR8383504">ENA</a> specifies a '
        '100-base spot and mate starts at bases 1 and 26. The SRA record for the same run '
        'reports both deposited mates as 25 bases with zero standard deviation. These statistics '
        'give the deposited spans.</p>', handoff_section(graph),
        '</details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
