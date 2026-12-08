#!/usr/bin/env python3
"""Build branch-qualified TEA-seq workflow and acquired readouts."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import tea_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "tea-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    readouts = []
    primer_maps = []
    for heading, library, _, caption, intro in M.FINAL_LIBRARIES:
        plan, = (plan for plan in graph.sequencing.values() if plan.library == library)
        specs = M.READ_SPECS.get(heading)
        readout = sp.read_spec_table(specs, plan.limitation) if specs else (
            sp.read_content_table(library, plan.primers, plan.read_lengths, plan.read_uses,
                                  plan.acquired_roles) + info(plan.limitation))
        unpaired = tuple(s.name + "'" for s in library if s.is_role_token())
        readouts.extend((
            f'<h3>{heading}</h3>',
            readout,
            panel(duplex_rows(library, label="library", unpaired=unpaired),
                  cls="long", caption=caption),
        ))
        if plan.primers:
            primer_maps.extend((f'<h3>{heading}</h3>',
                                sp.section(library, plan.primers, intro=intro,
                                           required_roles=plan.required_roles, show_read_content=False)))
        if library is M.RNA:
            readouts.append(info(M.GEX_PREFIX_NOTE))
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The three libraries share a NovaSeq run. Their masks retain different portions '
        'of those reads. In ATAC, forward Index 2 reads the cell barcode. In RNA and antibody '
        'libraries, Read 1 supplies the cell barcode and UMI.</p>',
        *readouts,
        '<h2>From the shared cell barcode to three libraries</h2>',
        '<p>Bead primers label the transcript cDNA, accessible DNA and antibody-tag cDNA in the same GEM. '
        'Preamplification produces the ATAC indexing input. Size selection separates the transcript '
        'and antibody-tag products for their own library reactions.</p>',
        info(M.PREAMP_AND_CLEANUP_NOTE),
        '<p>INFERRED — the ATAC first view checks Primer B against the copied bead-derived P5 region. '
        'The distal ATAC contact and the selected index primer remain unresolved.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("barcoded_pool", "occupied"),
            ("atac_indexed_products", "atac_branch"),
            ("copied_tags", "expanded_cdna_pool"),
            ("adt_indexed_products", "copied_tags"),
            ("rna_tailed", "rna_preparation_aliquot"),
            ("rna_adapted", "rna_ligation_input"),
            ("rna_indexed_products", "rna_index_input"),
        )),
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Source guides, sequencing primer maps and oligo orders</summary>',
        info(M.LIBRARY_EVIDENCE), *primer_maps, '<seq>', *oligo_rows(M.oligos()),
        '</seq></details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
