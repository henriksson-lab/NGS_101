#!/usr/bin/env python3
"""Build original CAGE chemistry and the custom single-read layout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import cage as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "cage.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    plan, = graph.sequencing.values()
    reads = sp.read_spec_table((
        sp.read_spec("Read 1", plan.read_lengths["Read 1"],
                     "Three-base sample barcode, EcoP15I site and 27-base transcript 5′ tag",
                     "extract_then_include"),
    ), "Selected HiSeq 2000 single-read run. Step 61 also offers a 36-cycle GAIIx run.")
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>', reads,
        panel(duplex_rows(plan.library, label="library"), cls="long", caption=M.FINAL_CAPTION),
        '<p>The custom CAGE primer reads the transcript cap-proximal tag. '
        'TagDust removes linker artifacts before alignment and tag-start counting.</p>',
        '<h2>From the RNA cap to a barcoded 27-base tag</h2>', info(M.SUMMARY),
        info("The linker diagrams use Table 1 barcode AGA. The reported N6:GN5 mixture "
             "differs between the Introduction and Box 1. Both linker classes are shown. "
             "Tag recovery follows the CAGE-specific 96-base product and elution in Steps 57–58."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("captured", "capped_rna"),
            ("linked", "captured"),
            ("duplex", "second_linker_eluate"),
            ("cap_tag", "post_phosphatase_eluate"),
            ("bead_tags", "cap_tag"),
            ("bulk_1_pcr_product", "bulk_template_1"),
        )),
        '<details><summary>Linker ratio, barcode labels and QIAquick source differences</summary>',
        info(M.CAVEAT), AnnotationSlot.INTRO, '</details>',
        '<details><summary>CAGE oligo orders and custom sequencing primer placement</summary>',
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                   show_read_content=False, intro=plan.limitation),
        '</details>',
        '<details><summary>EcoP15I tag window and cycle-test aliquot</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
