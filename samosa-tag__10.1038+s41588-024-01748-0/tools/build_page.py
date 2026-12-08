#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import samosa_tag as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import Scene, panel, protocol_graph_panels
from page import head, info

OUT=H.parent/"samosa-tag.html"


def render() -> str:
    graph = M.protocol_graph()
    final = graph.materials["library"].state
    regional = Scene()
    for name, label in (("originalA", "Original genomic strand A"),
                        ("originalB", "Original genomic strand B")):
        strand = final.strands[name]
        regional.strand(name, strand.segs, label=label)
    regional.strand("hairpin", final.strands["lefthairpin"].segs,
                    label="Representative barcoded hairpin at each end")

    return "\n".join([
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>',
        info('Defining source: <a href="https://doi.org/10.1038/s41588-024-01748-0">'
             'Dennis et al., Nature Genetics (2024)</a>, Methods and Supplementary Table 5.'),
        '<h2>Sequencing readout</h2>',
        '<p>Repeated PacBio observations of a closed native DNA template support '
        'sequence and modification calls. EcoGII-added m6dA provides an accessibility '
        'footprint. Native CpG methylation can be called from the same molecule. '
        'The sample barcode is carried in the terminal hairpins.</p>',
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        panel(regional.rows(), cls="long",
              caption="Regional view of the selected closed template. A hairpin "
                      "connects the original strands at each end. Exact genomic "
                      "junctions and which strand enters the first pass remain open."),
        '<h2>How the reads are built</h2>',
        '<p>Methylation marks accessible positions on the original DNA. Hairpin '
        'transfer supplies the sample barcode and the ends needed for circular '
        'sequencing. Gap fill and nick sealing recover closed templates while '
        'retaining both original DNA strands. Exonuclease treatment selects against '
        'susceptible open DNA.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("mark_out", "marking_aliquot"),
                        ("tagged", "tagmentation_aliquot"),
                        ("closed", "size_spri_retained"),
                        ("exo_digest_out", "exoiii_input")),
        ),
        M.HAIRPIN_REFERENCE,
        '<details><summary>Oligo orders, run conditions and source limits</summary><seq>',
        *oligo_rows(M.oligos()), '</seq>',
        info(M.CAVEAT), info(M.LIMIT), '</details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
