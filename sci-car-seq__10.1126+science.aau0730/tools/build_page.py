#!/usr/bin/env python3
"""Build the native retained-mixture sci-CAR branches and readouts."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import sci_car as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "sci-car-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    readouts = []
    references = []
    for heading, library, _, evidence, _ in M.FINAL_LIBRARIES:
        plan, = (plan for plan in graph.sequencing.values() if plan.library == library)
        if heading == "RNA library":
            caption = "RNA duplex with an inferred cDNA-end mosaic end"
            note = "The RNA PCR-index lengths on the physical library remain unassigned."
        else:
            caption = "ATAC duplex with inferred internal transposon sequence"
            note = M.READ_SPECS_NOTE
        readouts.extend((
            f'<h3>{heading}</h3>',
            sp.read_spec_table(M.READ_SPECS[heading], note),
            panel(duplex_rows(plan.library, label="library",
                              unpaired=tuple(segment.name + "'" for segment in plan.library
                                             if segment.is_role_token())),
                  caption=caption),
        ))
        references.append(sp.section(
            library, plan.primers, heading=heading, intro=evidence, required_roles=plan.required_roles,
            show_read_content=False))
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The cultured-cell route yields separate transcript and accessibility libraries. '
        'The RT barcode and Tn5 barcode refer to the same first-plate well. '
        'The PCR indexes identify the downstream FACS well.</p>',
        *readouts,
        '<h2>How RNA and accessible DNA acquire the two well identifiers</h2>',
        '<p>Nuclear RT labels RNA and separately indexed Tn5 labels accessible DNA. '
        'After sorting, double-strand synthesis makes the cDNA substrate. The mixed '
        'preparation is divided into separate aliquots for cDNA tagmentation and '
        'modality-specific PCR.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tagged", "nucleus"),
            ("double_stranded", "redistributed"),
            ("tagged_rna", "rna_branch"),
            ("rna_amplified", "rna_gap_filled"),
            ("atac_amplified", "atac_gap_filled"),
            ("atac_library", "atac_recovered"),
        )),
        '<details><summary>Primer placement, adapter evidence and source variants</summary>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        AnnotationSlot.AFTER_WORKFLOW,
        *references, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
