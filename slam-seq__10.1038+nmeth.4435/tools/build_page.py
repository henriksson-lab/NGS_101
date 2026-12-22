#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import slam_seq as chem
from chemdraw import protocol_graph_panels
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page

OUT = HERE.parent / "slam-seq.html"


def render_page():
    graph = chem.protocol_graph()
    readout = SequencingReadout(
        "library", caption=chem.FINAL_CAPTION,
        note="The HiSeq 2500 run used 50-base single reads, with 100-base reads for the "
             "Fig. 3 transcriptional-output libraries. In RNA-sense Read 1, an alkylated "
             "4sU can appear as C where the reference transcript carries U.",
        reads=(SourceRead("Read 1", "50 or 100", "Transcript 3′ sequence from the random-primer "
                          "side toward the poly(A) tail. Analysis clips adapters, trims 12 bases "
                          "from the 5′ end and removes trailing poly(A).", "include"),),
    )
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Measure pulse-labelled endogenous transcripts in mouse embryonic stem cells. '
        '<a href="https://doi.org/10.1038/nmeth.4435">Herzog et al. (2017)</a>.</p>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From the metabolic pulse to a 3′-end library</h2>',
        '<p>Alkylation modifies the RNA without replacing uridine. During copying, '
        'reverse transcriptase can incorporate G opposite the modified nucleotide. The QuantSeq '
        'FWD oligo(dT) primer introduces the Read 2 side and the random primer supplies the '
        'Read 1 side. PCR completes the ends and introduces the sample index.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("alkylated", "total_rna"),
            ("cdna", "recovered"),
            ("second_strand_duplex", "cdna"),
            ("library", "pcr_eluate"),
        )),
        readout.render(graph),
        '<details><summary>QuantSeq template, primer and index evidence</summary>',
        f'<p>{chem.SOURCE}</p>',
        f'<p>{chem.CAVEAT}</p>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        '</details></main>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
