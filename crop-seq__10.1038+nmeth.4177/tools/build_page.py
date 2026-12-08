#!/usr/bin/env python3
"""Build the diagram-centric page for the original CROP-seq protocol."""
from __future__ import annotations
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "lib"))
import crop_seq as C
from chemdraw import (Construct, Scene, annotation_rows, oligo, panel,
                      protocol_graph_panels, strand_row)
from page import head, info
from protocol_views import assemble_page, PrimerBindingSection
import seqprimers as sp
OUT = HERE.parent / "crop-seq.html"


def one_strand(con, caption: str) -> str:
    return panel([strand_row(con), *annotation_rows(con)], cls="small", caption=caption)


def vector_trick() -> str:
    viral, provirus = C.transfer_genome().viral_rna(), C.transfer_genome().provirus()
    cassette = Construct(list(C.guide_expression_cassette()), name="guide cassette")
    return f'''<h2>The vector trick</h2>
<h3>(1) Clone each guide between the hU6 promoter and scaffold</h3>
<seq>{oligo("pooled 74-nt Gibson oligo", C.pooled_guide_oligo())}</seq>
{one_strand(cassette, "The 20-nt guide is the only variable region. The 5' homology ends with the added Pol-III +1 G; the 3' homology is the start of the gRNA scaffold.")}
<h3>(2) Package a transfer RNA whose 3′ U3 contains that cassette</h3>
{one_strand(viral, "Packaged transfer RNA, shown as DNA letters. Its incomplete LTR ends are R-U5 and U3-R.")}
<h3>(3) Reverse transcription rebuilds both LTRs from the 3′ U3</h3>
{one_strand(provirus, "Integrated provirus. The model accepts the U3 cassette once and derives both copies; the second guide cassette is not hand-entered.")}
'''


def transcripts() -> str:
    return f'''<h2>Two RNAs from the integrated cassette</h2>
<h3>Pol III: the functional guide</h3>
{one_strand(C.pol3_guide_transcript(), "hU6 produces the non-polyadenylated guide RNA used by Cas9.")}
<h3>Pol II: the guide-identifying transcript</h3>
{one_strand(C.pol2_reporter_transcript(), "The same guide cassette lies inside the polyadenylated puromycin-resistance transcript, so oligo-dT single-cell RNA-seq can capture it.")}
'''


def render() -> str:
    graph = C.protocol_graph()
    plan = graph.sequencing['library']
    library = plan.library
    return assemble_page(graph, [head("CROP-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>CROP-seq &mdash; pooled CRISPR screening with single-cell RNA readout</h1>',
        '<p class="research-notes"><a href="01_crop-seq.html">Research notes</a></p>',
        info('Defining source: <a href="https://doi.org/10.1038/nmeth.4177">Datlinger et al., <i>Nature Methods</i> (2017)</a>. The original implementation uses Drop-seq.'),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table((
            sp.read_spec('Read 1', plan.read_lengths['Read 1'],
                         'Cell barcode and molecular identifier', 'extract'),
            sp.read_spec('Index 1 (i7)', plan.read_lengths['Index 1 (i7)'],
                         'Sample index', 'demultiplex'),
            sp.read_spec('Read 2', plan.read_lengths['Read 2'],
                         'Transcript sequence. Reads from the reporter can identify '
                         'the guide associated with that cell.', 'include'),
        ), 'Reported schedule for the original Drop-seq library. '
           'Read 2 can identify the guide when it spans the guide sequence.'),
        panel([*Scene.duplex(list(library), label="library").rows(), *annotation_rows(library)],
              cls="small", caption="Representative final library from a guide-bearing transcript."),
        '<h2>Select fragments that retain the bead-derived end</h2>',
        protocol_graph_panels(graph, first_view=(('library', 'neutralized_cdna'),)),
        '<details><summary>Integrated cassette and transcript context</summary>',
        vector_trick(), transcripts(),
        '</details>',
        '<details><summary>Sequencing primer footprints</summary>',
        PrimerBindingSection("library", "Sequencing", "Sequencing",
                             show_read_content=False), '</details>', '</div>'])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__": main()
