#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_views import SequencingReadout, SourceRead, handoff_section, render_annotations
from protocol_graph import AnnotationSlot

M = chem.SPEC
OUT = HERE.parent / "hybrid-bag-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From the gel-bound copies to the sequenced library</h2>',
        '<p>Both kinds of copy stay in the gel during the split-pool rounds. '
        'NlaIII creates the first ligation site, Bst extension adds the second '
        'tag, and PCR adds the third barcode. The selected tagmented fragments '
        'retain Adapter3 on one side and transfer N7 onto the opposite cut end. '
        'P5-Adapter3 copies the N7-bearing strand. N70x then adds the i7 index and P7 during PCR.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("copies", "bag"), ("round1_product", "exo_treated"),
            ("round2_product", "round1_product"), ("amplified", "round3_well_input"),
            ("tagmented", "tagment_input"), ("index_pcr_product", "neutralized_tagmented"),
        )),
        '<details><summary>Oligo orders, reciprocal N7 contact and source scope</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '<seq>', *oligo_rows(M.oligos()), '</seq>',
        info(M.CAVEAT),
        f'<p><a href="{chem.NEXTERA_URL}">Illumina Nextera adapter-sequence table</a></p>',
        handoff_section(graph),
        '</details>',
        SequencingReadout(
            "library",
            caption="Inferred Adapter3/N7 library using N701 as one workbook example",
            note="The three BAG barcode fields identify the gel containing one nucleus. "
                 "The four post-CATG varietal bases can come from the template-switch oligo "
                 "for a cDNA cut at its CATG site. Their origin in the cDNA reads is unresolved.",
            reads=(SourceRead("Read 1", 150,
                              "BAG barcodes and varietal tags, Adapter3 through CATG, then insert",
                              "extract_then_include"),
                   SourceRead("Read 2", 150, "From the random Tn5 end into the insert", "include")),
        ).render(graph),
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
