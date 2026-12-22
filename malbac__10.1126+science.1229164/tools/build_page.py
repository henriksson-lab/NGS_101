#!/usr/bin/env python3
"""Build the original human MALBAC amplification schematic."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import malbac as M
from chemdraw import oligo, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, assemble_page

OUT = HERE.parent / "malbac.html"
TITLE = "MALBAC — quasi-linear single-cell whole-genome amplification"


def render() -> str:
    graph = M.protocol_graph()
    readout = SequencingReadout(
        "library", caption="INFERRED — TruSeq single-index library, adapter arms read-backed from SRR611492",
        note="The HiSeq 2000 library came from the vendor submission for SW480 single cell 1. "
             "In the first 200,000 deposited spots, short inserts read through into the TruSeq "
             "Read 2 arm and index ATCACG on mate 1 and the TruSeq universal adapter on mate 2; "
             "the obsolete PE Read 2 arm was not seen. The supplement does not name the vendor kit.",
        after_html=(
            '<p>The archive’s nominal 200-base spot descriptor lists starting coordinates 1 and 101.</p>'
            f'<p>The submitted run is named <code>{M.ORIGINAL_RUN_ALIAS}</code>. NCBI lists three original '
            'file entries under two filename groups. The group '
            f'<code>{M.ORIGINAL_FILE_GROUPS[1]}</code> lists both mates, while '
            f'<code>{M.ORIGINAL_FILE_GROUPS[0]}</code> lists mate 2 only. The supplement does not name '
            'the finishing vendor, and the archive reports no index read.</p>'
            '<h3>Later analysis of the deposited reads</h3>'
            '<p>Hou et al. removed the first 35 bases from each mate with Trimmomatic after '
            'downloading five SW480 MALBAC datasets from SRA060929. The reanalysis reports '
            'alignment summaries for those samples. '
            f'<a href="{M.REANALYSIS}">Hou et al., Read processing and mapping</a></p>'
        ),
    )
    oligos = "\n".join([
        oligo("Representative MALBAC random primer", M.random_primer().segments),
        oligo("Representative MALBAC PCR primer", M.pcr_primer().segments),
    ])
    return assemble_page(graph, (
        head(TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p class="research-notes"><a href="01_malbac.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('Defining source: <a href="https://doi.org/10.1126/science.1229164">'
             'Zong et al., Science 2012</a>.'),
        '<p>The study used MALBAC to amplify genomic DNA from individual human SW480 cells.</p>',
        '<h2>How looping limits reuse of a full amplicon</h2>',
        '<p>A random primer adds the common handle to a first copy. The next copy '
        'preserves the first primer’s eight-base interval beside its handle complement. '
        'The full strand melts away from its parent and its complementary handles pair '
        'to make the loop. The handle serves as the PCR priming site after the loop opens.</p>',
        '<p>The supplement reports roughly 500–1500 bp for amplified products and a separate '
        '16-locus qPCR check of amplification uniformity. This is upstream of the vendor’s library preparation.</p>',
        f'<p>The <a href="{M.SOM}">recovered Supplementary Online Material</a> prints the '
        '27-base common handle. The article specifies eight variable 3′ bases for random priming. '
        'The Illumina branch sends the amplified duplex with its MALBAC handles to a vendor for library '
        'preparation. Table S1 describes pre-library restriction removal of the MALBAC primer for '
        'SW480 cells 3–5. The displayed route follows cell 1.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True, first_view=(
            ("semi_amplicon", "genome"),
            ("full_amplicon", "released_semi_amplicon"),
            ("looped_amplicon", "full_amplicon"),
            ("library", "looped_amplicon"),
        )),
        readout.render(graph),
        '<details><summary>Amplification primers and first-copy geometry</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        '<seq>', oligos, '</seq>',
        '</details></div>',
    ), collapse_detail_views=True)


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
