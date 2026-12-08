#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import sctaps as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "sctaps.html"


def render(protocol=M):
    graph = protocol.protocol_graph()
    plan = graph.sequencing["library"]
    return assemble_page(graph, (
        head(protocol.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{protocol.TITLE}</h1>',
        f'<p class="research-notes"><a href="{protocol.NOTES}">Research notes</a></p>',
        info('Chen et al., <a href="https://doi.org/10.1186/s13059-025-03708-1">Genome Biology (2025)</a>.'),
        '<p>The original scTAPS study used human CD8⁺ T-cell DNA to measure '
        '5mC and 5hmC together.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec("Read 1", plan.read_lengths["Read 1"], "TAPS-converted genomic DNA",
                         plan.read_uses["Read 1"]),
            sp.read_spec("Index 1 (i7)", None, "Starts at the eight-base Tn5 i7 cell barcode",
                         plan.read_uses["Index 1 (i7)"]),
            sp.read_spec("Index 2 (i5)", None, "Starts at the eight-base Tn5 i5 cell barcode",
                         plan.read_uses["Index 2 (i5)"]),
            sp.read_spec("Read 2", plan.read_lengths["Read 2"], "Opposite converted genomic DNA",
                         plan.read_uses["Read 2"]),
        ], "The published NovaSeq layout uses the Table S4 custom primers. Index cycle "
           "counts remain open. The PCR-added sample indices sit further out in the library."),
        panel(duplex_rows(plan.library, label="scTAPS library"), cls="long",
              caption="The mates enter the converted insert from opposite ends. The insert drawing is abbreviated. "
                      "Both 5mC and 5hmC are reported as T."),
        '<h2>How one cell’s barcodes survive base conversion</h2>',
        '<p>Tagmentation installs the cellular barcodes before pooling. Oxidation '
        'and reduction convert the modified bases to dihydrouracil. Library PCR '
        'copies those sites as T and adds the outer sample-index regions.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True, first_view=(
            ("tagged", "lysate"),
            ("gap_filled", "neutralized_fragments"),
            ("reduced_dna", "purified_pool"),
            ("library", "reduced_dna"),
        )),
        '<details><summary>Oligo sources, custom primer positions and read processing</summary>',
        f'<p>{protocol.CAVEAT}</p><p>{protocol.SEQUENCING_INTRO}</p>',
        '<p><a href="https://pmc-oa-opendata.s3.amazonaws.com/PMC12359873.1/13059_2025_3708_MOESM5_ESprotocol.xlsx">'
        'Published oligo workbook, Tables S3–S4</a></p>',
        sp.section(plan.library, plan.primers, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths, read_uses=plan.read_uses, show_read_content=False),
        '</details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
