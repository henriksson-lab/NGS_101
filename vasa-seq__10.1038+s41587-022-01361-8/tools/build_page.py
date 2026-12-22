#!/usr/bin/env python3
"""Build the VASA-seq readout and molecular workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import vasa as V
from chemdraw import (oligo, protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_views import SequencingReadout, SourceRead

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
             '<p>The plate and droplet preparations use distinct capture oligos and indexing reactions.</p>']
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
        '<h2>From the released antisense RNA to the VASA-drop library</h2>',
        info(V.DROP_LIMIT),
        workflow_panel(workflow_from_protocol_graph(
            graph, 'drop_pcr_cleanup_2_library', stop_steps=frozenset({'drop_ivt'})),
            caption='VASA-drop library preparation after IVT'),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
    ))
    captions = {
        "plate": "Inferred VASA-plate library using the cited TruSeq Small RNA primer family.",
        "drop": "Reported VASA-drop identifier order with inferred P5 and P7 termini. The i5-to-insert junction remains open.",
    }
    for fmt, rows, _ in V.read_layouts(graph):
        parts.extend((
            f'<h3>VASA-{fmt}</h3>',
            SequencingReadout(
                f"{fmt}_pcr_cleanup_2_library", caption=captions[fmt],
                reads=tuple(SourceRead(*row) for row in rows),
            ).render_library(graph),
        ))
    parts.extend((
        '</section>',
        '<details><summary>Capture oligo sources</summary>',
        info('The VASA-plate Methods cite original CEL-seq and '
             '<a href="https://doi.org/10.1016/j.cels.2016.09.002">SORT-seq</a> for PE1/PE2. '
             'SORT-seq identifies the TruSeq Small RNA primer family. The VASA-plate diagram '
             'uses the inferred common arms of that family.'),
        info('The published <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176588">'
             'GSE176588 cell-ID map</a> assigns 384 eight-base plate barcodes. The cited '
             'plate capture oligo retains unresolved bases.'),
        info('The VASA-drop i7 contact matches the shared tail printed in Table 12 and '
             'the bead tract in <a href="https://elifesciences.org/articles/54818#s4">'
             'an independent inDrops v3 preparation</a>. The complete bead order remains open.'),
        '</details>', oligos(), '</div>'))
    return "\n".join(parts)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
