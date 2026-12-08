#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
import stlfr_chem
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels, strand_row, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "stlfr.html"


def render() -> str:
    graph = chem.protocol_graph()
    tag_contact, bead_contact = graph.materials["captured"].state.strands["bridge"].segs
    capture = workflow_from_protocol_graph(
        graph, "barcoded", stop_steps=frozenset({"tagment"}),
    )
    finish = workflow_from_protocol_graph(
        graph, "library", stop_steps=frozenset({"bind_ssb"}),
        omit_unchanged=frozenset({
            "branch_magnetic_recovery", "branch_high_salt", "wash_branch", "pcr_cleanup",
        }),
    )
    return "\n".join([
        head(chem.TITLE),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>stLFR &mdash; linked reads from long genomic DNA</h1>',
        info('<a href="https://doi.org/10.1101/gr.245126.118">Wang et al. (2019)</a> · '
             '<a href="https://doi.org/10.1038/protex.2018.116">Cheng et al. (2018)</a>'),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(chem.READ_SPECS, 'Reported BGISEQ-500 output for stLFR-1–4.'),
        '<p>The drawing follows the single-transposon route used for stLFR-1–3. '
        'Three 10-base bead codes link short reads from captured long molecules. '
        'A bead barcode can label more than one long DNA molecule.</p>',
        panel([strand_row(stlfr_chem.barcode_read(), "top")],
              caption="Reported 42-position co-barcode field"),
        '<p class="caveat">The original protocol’s demultiplexing input includes the '
        '42-position string after Read 1. The later author software describes '
        '42- and 54-position strings associated with Read 2. '
        'Wang et al. Supplemental Table S2 lists 254 total cycles for stLFR-1–4. '
        'Physical cycle placement and native circle primer sites remain open.</p>',
        '<h2>How the reads acquire their co-barcode</h2>',
        f'<p>The workbook RNA bridge pairs with {len(bead_contact)} bases of the bead adapter and '
        f'{len(tag_contact)} bases of the transferred transposon tag, aligning the two DNA ends '
        'at the nick that ligation seals.</p>',
        workflow_panel(capture, caption="Tagged genomic DNA gains a bead co-barcode"),
        '<p>After adapter digestion and bead recovery, the retained fragments '
        'gain the second PCR handle by branch ligation. The amplified copies are '
        'circularized and their rolling-circle products are loaded as nanoballs.</p>',
        workflow_panel(finish, caption="Barcoded fragments to loaded DNA nanoballs"),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<details><summary>Full bead processing and nanoball preparation</summary>',
        protocol_graph_panels(graph),
        '</details>',
        '<details><summary>Source oligos and the PCR2 daughter strand</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
