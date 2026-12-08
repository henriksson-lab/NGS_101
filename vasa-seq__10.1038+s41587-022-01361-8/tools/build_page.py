#!/usr/bin/env python3
"""Build the VASA-seq readout and molecular workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import seqprimers as sp
import vasa as V
from chemdraw import (annotation_rows, oligo, panel, protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info

OUT = HERE.parent / "vasa-seq.html"


def oligos() -> str:
    i5 = V.drop_i5_primer("N" * V.INDEX_LEN)
    i7 = V.drop_i7_primer("N" * V.INDEX_LEN)
    rows = [
        oligo("RA3", [V.seg("RA3", V.RA3, "r2")], mods="5rApp / 3SpC3"),
        oligo("RTP", V.rtp_segments()),
        oligo("VD_ILMN8_i5", list(i5)),
        oligo("VD_ILMN8_i7", list(i7)),
    ]
    return ("<details><summary>RA3, RTP and VASA-drop index-primer orders</summary><seq>"
            + "\n".join(rows) + "</seq></details>")


def render() -> str:
    graph = V.protocol_graph().require_publishable()
    parts = [head("VASA-seq library chemistry"),
             '<div class="wrap" data-protocol-complete="true">',
             '<h1>VASA-seq — total RNA by fragmentation and poly(A) tailing</h1>',
             '<p class="research-notes"><a href="01_vasa-seq.html">Research notes</a></p>',
             info('Defining source: <a href="https://doi.org/10.1038/s41587-022-01361-8">'
                  'Salmen et al., Nature Biotechnology (2022)</a>.'),
             '<h2 id="sequencing-readout">Read layout</h2>',
             '<p><strong>VASA-plate.</strong> Read 1 carries the fragment identifier (UFI) and '
             'cell barcode. Read 2 maps the RNA fragment. Index 1 identifies the plate sample.</p>',
             '<p><strong>VASA-drop.</strong> Read 1 maps the RNA fragment. Read 2 carries the UFI '
             'and second cell barcode. Index 1 carries the first cell barcode and i7. '
             'Index 2 supplies the i5 sample index used for demultiplexing.</p>']
    captions = {
        "plate": "INFERRED — VASA-plate library with source-reported identifiers and unresolved PCR arms",
        "drop": "INFERRED — VASA-drop PCR-derived ends and source-reported identifiers; "
                "the ligation-to-PCR junction is unverified",
    }
    read_layouts = tuple(V.read_layouts(graph))
    for fmt, _, _ in read_layouts:
        library = graph.materials[f"{fmt}_pcr_cleanup_2_library"].state
        parts.extend((f"<h3>VASA-{fmt}</h3>",
                      panel([*V.schematic_duplex(library).rows(), *annotation_rows(library)],
                            cls="small", caption=captions[fmt])))
        if fmt == "drop":
            parts.append(info("Supplementary Table 12 labels the RA3/RTP pair as VASA-drop. "
                              "Neither strand of that pair provides the 3′ landing site of "
                              "the printed VD_ILMN8_i5 primer. Table 14 separately cites a plate "
                              "RA3/RTP design. The drop diagram follows the reported read "
                              "boundaries and PCR-derived ends. Its upstream junction remains open."))
    parts.extend((
        '<h2>From tailed RNA fragments to the VASA-plate library</h2>',
        info("Poly(A) tails let capture oligos assign a cell barcode and UFI to each RNA "
             "fragment. Double-stranded cDNA templates yield antisense RNA by T7 transcription. "
             "The retained material loses the rRNA fraction before aRNA adapter ligation, "
             "reverse transcription and format-specific index PCR."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("polya_rna", "total_rna"),
            ("plate_ivt_template", "plate_rna"),
            ("plate_arna", "plate_aqueous_ivt_template"),
            ("plate_depleted", "plate_depletion_input"),
            ("plate_second_cdna", "plate_ra3_input"),
            ("plate_library", "plate_pcr_aliquot"),
        )),
        '<details><summary>VASA-drop library from the captured antisense RNA</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'drop_library', stop_steps=frozenset({'drop_ivt'})),
            caption='From the released antisense RNA to the VASA-drop library'),
        '</details>',
        '<details><summary>VASA-plate and VASA-drop read settings</summary>',
        *(f'<h3>VASA-{fmt}</h3>' + sp.read_spec_table(
            [sp.read_spec(*row) for row in rows], limitation) for fmt, rows, limitation in read_layouts),
        '</details>',
        '<details><summary>Capture oligo sources and final-primer placement limits</summary>',
        info('The VASA-plate Methods cite original CEL-seq and '
             '<a href="https://doi.org/10.1016/j.cels.2016.09.002">SORT-seq</a> for PE1/PE2. '
             'SORT-seq identifies the TruSeq Small RNA primer family. The VASA-plate primer '
             'orders, selected index member and sites on RNA-depleted cDNA remain unresolved.'),
        info('The published <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176588">'
             'GSE176588 cell-ID map</a> assigns 384 eight-base plate barcodes. The cited '
             'capture oligos and the VASA-drop linker retain unresolved bases.'),
        sp.unavailable_diagram(graph.materials["plate_library"].state,
                               "the VASA-plate library-primer sequences are not printed"),
        sp.unavailable_diagram(graph.materials["drop_library"].state,
                               "the complete VASA-drop primer landing sites are not published"),
        '</details>', oligos(), '</div>'))
    return "\n".join(parts)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
