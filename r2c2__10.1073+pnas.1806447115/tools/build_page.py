#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import r2c2 as R
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_views import SequencingReadout, SourceRead, handoff_section

OUT = HERE.parent / "r2c2.html"


def render():
    human = R.protocol_graph()
    sirv = R.protocol_graph(human=False)
    readout = SequencingReadout(
        "human_loaded_library",
        caption="Representative internal interval of a RAD004 B-cell library fragment",
        reads=(SourceRead("Sequencing output", "variable",
                          "A linear strand containing cDNA and splint repeats. The 7-base TSO "
                          "and 8-base Nextera A indexes together identify the B cell.",
                          "extract_then_include"),),
        after_html=(
            '<p>A contemporaneous RAD004 genomic DNA schematic places leaders on opposite '
            'ends of a tagged duplex. The B-cell read follows one strand through the '
            'internal concatemer. The occupied leader and native attachment remain open. '
            f'<a href="{R.RAD_PERIOD_TOPOLOGY}">May 2018 RAD004 schematic</a></p>'
            '<p>C3POa finds tandem copies in the Albacore 2.1.3 base calls. One or more '
            'complete copies seed the cDNA consensus. Complete and partial copies refine it '
            'before C3POa trims at the primer sites and orients the transcript 5′ to 3′.</p>'
            f'<p>The <a href="{R.B_CELL_ARCHIVE_URL}">archive for {R.B_CELL_ARCHIVE_RUN}</a> '
            f'lists four submitted FASTQ files under one accession and {R.B_CELL_ARCHIVE_SPOTS:,} '
            f'stored records. The paper reports {R.B_CELL_REPORTED_READS:,} raw reads across '
            'four R9.5 runs. The source does not explain the count difference.</p>'
        ),
    )
    return "\n".join([
        head(R.TITLE), '<div class="wrap" data-protocol-complete="true" '
        'data-check-reaction-output-sequence="true">',
        f'<h1>{R.TITLE}</h1>',
        info(R.SOURCE),
        '<p>R2C2 generates a transcript consensus from repeated copies of one '
        'cDNA molecule. The native human B-cell run used RAD004.</p>',
        '<h2>How indexed cDNA becomes a tandem-repeat read</h2>',
        protocol_graph_panels(human, cls="long", collapse_precursors=True, first_view=(
            ("circle", "indexed_cdna"),
            ("rca_sample", "rca_selected_aliquot"),
            ("debranched", "retained_branched"),
            ("human_loaded_library", "long_concatemers"),
        )),
        '<details><summary>SIRV E2 ligation workflow and final library reference</summary>',
        handoff_section(sirv), protocol_graph_panels(sirv, cls="long"),
        panel(R.final_rows(), cls="long",
              caption="Debranched tandem repeats receive the paper’s ONT 1D ligation adapters. "
                      "Three repeat units are drawn. Molecular copy number varies."),
        '</details>',
        readout.render(human),
        '<details><summary>Lambda splint sequence and primer evidence</summary>',
        '<p>Table S3 gives both 23-base cDNA overlaps. The C3POa Splint1 reference matches '
        'a 284-base lambda backbone at NC_001416.1:25989–26272. The study describes the '
        'splint as about 200 bases. The diagrams show the inferred joins and abbreviate '
        'the interior of the verified reference span. '
        '<a href="https://github.com/rvolden/C3POa/blob/fe3700369785f62964332483e3533f85916603fb/splint.fasta">'
        'Pinned Splint1 reference</a>.</p>',
        f'<pre style="white-space:pre-wrap;overflow-wrap:anywhere">{R.LAMBDA_SPLINT}</pre>',
        '</details>',
        '<details><summary>Tn5Prime handoff and source limits</summary>',
        handoff_section(human),
        '<p>The universal primer order agrees with the indexed Nextera A prefix in Table S3 '
        'and the oligo named in Vollmers and Cole’s Table 1, SEQ ID 37. The archived RAD004 '
        'guide is a later kit reference. The study revision remains open.</p>',
        '</details>',
        '<p class="research-notes"><a href="01_r2c2.html">Research notes</a></p></div>',
    ])


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
