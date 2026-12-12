#!/usr/bin/env python3
from html import escape
from itertools import groupby
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info, table
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations
import seqprimers as sp

OUT = HERE.parent / "redeem.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    plans = {plan.library.name: plan for plan in graph.sequencing.values()}
    return "\n".join((
        head(chem.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', f'<p><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<h2>Enrich mitochondrial fragments from the indexed ATAC library</h2>',
        info("Four independent capture wells use different probe sets. After the individual "
             "on-bead PCRs, the four products are pooled. The printed probe inventories differ "
             "between supplements. The model uses Supplementary Data 1 for the sequences."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "mt_library", stop_steps={"split_atac_library"}), cls="long"),
        '<details><summary>Human mtDNA capture probes and example contact</summary>',
        f'<p>The four human probe pools are listed in worksheet order from '
        f'<a href="{chem.PROBE_WORKBOOK}">Supplementary Data 1 (XLSX)</a>. '
        'The Supplementary Methods describe the probes as biotinylated. '
        'The workbook records the base sequences.</p>',
        *(
            '\n'.join((
                f'<details><summary>{escape(sheet)}</summary>',
                table(("Probe", "Sequence (5′→3′)"),
                      ((escape(row["probe"]), f'<code>{escape(row["sequence"])}</code>')
                       for row in probes)),
                '</details>',
            ))
            for sheet, probes in groupby(chem.HUMAN_CAPTURE_PROBES, key=lambda row: row["sheet"])
        ),
        '<h3>Example contact in pool 1</h3>',
        panel(chem.v1_probe_contact().rows(), cls="long",
              caption="Inferred contact with a strand containing the full complementary interval. "
                      "The library fragment ends, probe attachment site and recovery of this "
                      "particular fragment remain open."),
        '</details>',
        '<details><summary>ATAC indexing before mitochondrial capture</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "atac_library", stop_steps={"split_branches"}), cls="long"), '</details>',
        '<details><summary>Independent RNA library</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "rna_library", stop_steps={"split_branches"}), cls="long"), '</details>',
        '<details><summary>Complete preparation, capture wells and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Probe and guide revision evidence</summary>',
        info(chem.CAVEAT),
        *(render_annotations(graph, slot, collapse_detail_views=True)
          for slot in AnnotationSlot if slot != AnnotationSlot.SEQUENCING),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<h3>Enriched mtDNA library</h3>',
        sp.read_spec_table(chem.READ_SPECS["Enriched mtDNA library"],
                           "The two mapped fragment ends and the cell barcode group mitochondrial "
                           "reads for genotyping. The grouping uses genomic coordinates."),
        panel(duplex_rows(chem.MT_LIBRARY, label="enriched mtDNA"), cls="long",
              caption="Rev A library architecture with the ReDeeM sample index retained after capture."),
        '<h3>ATAC library</h3>',
        sp.read_spec_table(chem.READ_SPECS["ATAC library"],
                           "Reads report accessible DNA from the indexed library before capture."),
        '<h3>RNA library</h3>',
        sp.read_spec_table(chem.READ_SPECS["RNA library"],
                           "The publications give conflicting schedules. The physical RNA library "
                           "has 10-base sample-index regions. Acquired RNA index cycles remain open."),
        info("The Supplementary Methods give 149/8/24/149 for all three libraries. The "
             "supplementary protocol gives 150/8/24/150 for ATAC and mtDNA and 28/10/10/90 "
             "for RNA. The read tables use the Supplementary Methods for ATAC and mtDNA."),
        render_annotations(graph, AnnotationSlot.SEQUENCING, collapse_detail_views=True),
        '<details><summary>Library structures, primer contacts and oligo orders</summary>',
        *(
            '\n'.join((
                f'<h3>{heading}</h3>',
                panel(duplex_rows(library, label=heading), cls="long", caption=caption)
                if library is not chem.MT_LIBRARY else '',
                sp.section(library, primers, intro=intro,
                           required_roles=plans[library.name].required_roles,
                           read_lengths=plans[library.name].read_lengths or None,
                           show_read_content=False,
                           acquisition_unspecified=plans[library.name].acquisition_unspecified),
            ))
            for heading, library, primers, caption, intro in chem.FINAL_LIBRARIES
        ),
        '<seq>', *oligo_rows(chem.oligos()), '</seq>', '</details>',
        '</section>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
