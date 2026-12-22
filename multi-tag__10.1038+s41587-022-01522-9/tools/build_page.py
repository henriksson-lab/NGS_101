#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, handoff_section, render_annotations

OUT = HERE.parent / "multi-tag.html"


def render() -> str:
    graph = chem.protocol_graph()
    graph.require_publishable()
    readout = SequencingReadout(
        "library", caption=chem.FINAL_CAPTION,
        note="The target barcode identifies the histone mark. The well barcode and "
             "the two ICELL8 primer barcodes identify the cell.",
        reads=tuple(SourceRead(role, length, chem.READ_CONTENT[role], "include")
                    for role, length in chem.READ_LENGTHS.items()),
    )
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '<h2>From the first target barcode to the ICELL8-indexed library</h2>',
        '<p>Separate tagmentations mark H3K4me2 and H3K36me3. H3K27me3 enters '
        'during the final tagmentation that also installs the i7 well identifier. '
        'The pooled nuclei are redistributed into ICELL8 microwells, where '
        'extension and PCR add two primer barcodes. The pooled PCR products '
        'are cleaned before sequencing.</p>',
        info('The first PCR view carries a conditional adapter-compatible precursor. '
             'Native gap completion and pairing on the mixture of target molecules remain open.'),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("target1_tagment_out", "target1_bindwash_out"),
            ("target2_tagment_out", "target2_bindwash_out"),
            ("well_tag_out", "well_wash_out"),
            ("release_out", "dispense_out"),
            ("amplified", "neutralize_out"),
            ("cleanup2_out", "cleanup1_out"),
        )),
        readout.render(graph),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<details><summary>Target, well and microwell oligo orders</summary><seq>',
        *oligo_rows(chem.oligos()), '</seq></details>',
        '<details><summary>Native template and cited microwell evidence</summary>',
        info(chem.CAVEAT), handoff_section(graph),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
