#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import handoff_section, render_annotations

OUT = HERE.parent / "multi-cut-tag.html"


def render() -> str:
    graph = M.protocol_graph()
    bulk = graph.sequencing["bulk_sequencing_library"]
    single = graph.sequencing["single_cell_library"]
    single_library = graph.materials["single_cell_library"].state
    single_content = {
        "Read 1": "A-side antibody code, adapter-derived sequence, genomic DNA",
        "Index 1 (i7)": "Sample index",
        "Index 2 (i5)": "10x cell barcode",
        "Read 2": "B-side antibody code, adapter-derived sequence, genomic DNA",
    }
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>In both branches, each 72-base genomic read starts with an '
        'eight-base antibody code. The genomic sequence follows the barcode, '
        'connector and mosaic-end region. Index 1 identifies the sample. '
        'Index 2 carries a second sample index in bulk and a '
        '16-base cell barcode in single-cell libraries.</p>',
        '<h3>Bulk library</h3>',
        sp.read_content_table(bulk.library, bulk.primers, bulk.read_lengths,
                              bulk.read_uses, bulk.acquired_roles),
        panel(duplex_rows(bulk.library, label="representative bulk A/B library"), cls="long",
              caption=M.FINAL_CAPTION),
        '<h3>Single-cell library</h3>',
        sp.read_spec_table([
            sp.read_spec(role, single.read_lengths[role], single_content[role],
                         single.read_uses[role])
            for role in single.acquired_roles
        ], single.limitation + " The paper does not show where the custom Table S1 sequencing primers land on the 10x-extended single-cell molecule."),
        panel(duplex_rows(single_library, label="representative single-cell molecule"), cls="long",
              caption="Conditional A-to-B product with an added 10x cell barcode. "
                      "Selected barcode members and exact single-cell read sites remain open."),
        '<h2>From antibody-coded fragments to the two libraries</h2>',
        '<p>Antibody-tethered transposition leaves a target code at each '
        'end. Bulk PCR adds sample indexes. In the single-cell route, the '
        'Chromium GEM adds a separate cell barcode before sample-index PCR.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("target_coded_fragments", "targeted_nuclei"),
            ("bulk_amplified", "extracted_dna"),
            ("cell_barcoded", "single_cell_branch"),
            ("single_cell_amplified", "sc_index_second_copy"),
            ("single_cell_library", "single_cell_amplified"),
        )),
        '<details><summary>Oligo orders, bulk primer placement and source scope</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(bulk.library, bulk.primers, required_roles=bulk.required_roles,
                   read_lengths=bulk.read_lengths, read_uses=bulk.read_uses,
                   show_read_content=False),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        info(M.CAVEAT), handoff_section(graph),
        '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
