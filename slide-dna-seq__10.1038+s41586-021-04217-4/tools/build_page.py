#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import slide_dna_seq as P
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info

OUT=H.parent/"slide-dna-seq.html"


def render() -> str:
    graph = P.protocol_graph()
    plan = graph.sequencing["loaded_spatial_dna_library"]
    return "\n".join([
        head(P.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{P.TITLE}</h1>', info(P.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<p>Both mates sequence tissue genomic DNA. Index 1 identifies the sample. '
        f'Index 2 carries the two seven-base bead barcode blocks at cycles {P.SPATIAL_BARCODE_CYCLES}. '
        'The barcode links the paired fragment to a position on the already '
        'sequenced bead array.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, read_length_basis=plan.read_length_basis),
        sp.diagram(plan.library, plan.primers, caption=P.FINAL_CAPTION),
        '<p>Instrument Index 2 is called R2 in the study’s demultiplexed inputs, '
        'where the second genomic mate is R3. In the processed paired files, '
        'R2 refers to the second genomic mate.</p>',
        '<h2>How the reads are built</h2>',
        '<p>Custom tagmentation supplies the two genomic read arms. '
        'Photocleavage releases the spatial barcode from a nearby bead, '
        'and splint-assisted ligation joins it to the genomic fragment. '
        'Extension and PCR assemble the indexed library.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("spatial_dna", "exposed_dna"), ("library", "spatial_pcr_input")),
        ),
        '<details><summary>Oligo orders, run details and source limits</summary><seq>',
        *oligo_rows(P.oligos()), '</seq>',
        info(P.CAVEAT), info(P.SEQUENCING_INTRO), info(plan.limitation),
        '</details>',
        f'<p class="research-notes"><a href="{P.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
