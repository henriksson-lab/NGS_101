#!/usr/bin/env python3
"""Build the paired genomic and transcriptomic readout page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import handoff_section

OUT = HERE.parent / "scdam-t-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    readouts = (
        ("Transcriptome library", "rna_library", "Transcript-derived molecule. "
         "Read 1 carries the cell barcode and UMI. Read 2 supplies the transcript sequence."),
        ("DamID library", "damid_library", "DamID-derived molecule. Read 1 supplies "
         "the barcode, UMI and genomic sequence. The second mate is unused for DamID alignment."),
    )
    parts = [
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        '<h1>scDam&amp;T-seq — 2020 detailed-protocol example</h1>', info(chem.SOURCE),
        '<p>One physical library contains transcript-derived and genomic DNA-derived '
        'molecules from the same cells. Distinct cell barcode sets assign each fragment '
        'to its cell and assay.</p>',
        '<h2>Retained molecular route</h2>',
        '<p>The oligo-dT primer copies cellular RNA and supplies its cell barcode, '
        'UMI and promoter. The forked DamID adapter adds a distinct barcode and a '
        'promoter to DpnI-cut genomic fragments. Pooled T7 transcription copies both '
        'template classes. Their fragments are reverse-transcribed and indexed in one mixture. '
        'Two successive bead cleanups recover the mixed indexed library.</p>',
        '<p>The DNA diagram uses the six-base fork and TGCA–TATG barcode from the '
        'printed 2020 oligos. The surrounding example prose repeats the transcript '
        'barcode, and the 2019 article also describes a four-base fork.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("first_strand", "cell"),
                                          ("tagged", "digested"),
                                          ("arna", "pre_ivt_cleanup_kept"),
                                          ("fragments", "arna_cleanup_kept"),
                                          ("cdna", "rt_aliquot"),
                                          ("damid_duplex_amplified", "damid_ss"),
                                          ("final_cleanup_2_kept", "rna_ss"))),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>The detailed protocol describes 75-base paired reads. Its overview '
        'reverses the transcript mate labels relative to its processing instructions '
        'and the 2019 article. The tables follow the processing instructions and '
        'article. Both diagrams show molecule classes from the same recovered library. '
        'Exact run-primer contacts and index acquisition remain open.</p>',
    ]
    for heading, key, caption in readouts:
        library = graph.sequencing[key].library
        unpaired = tuple(part.name + "'" for part in library if part.is_role_token())
        parts.extend((f'<h3>{heading}</h3>', sp.read_spec_table(chem.READ_SPECS[heading]),
                      panel(duplex_rows(library, label="example", unpaired=unpaired),
                            cls="long", caption=caption)))
    parts.extend((
        '</section>',
        '<details><summary>Readout evidence, source discrepancies and oligo orders</summary>',
        info(chem.CAVEAT), handoff_section(graph),
        '<h3>Oligo orders</h3><seq>', *oligo_rows(chem.oligos()), '</seq>',
        '</details>', '</div>',
    ))
    return "\n".join(parts)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
