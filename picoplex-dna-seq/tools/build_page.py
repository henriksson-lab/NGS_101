#!/usr/bin/env python3
from html import escape
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import picoplex_dna_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "picoplex-dna-seq.html"


def render():
    graph = M.protocol_graph()
    spec = M.spec
    library = graph.materials["loaded_library"].state
    return assemble_page(graph, (
        head(spec.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{spec.TITLE}</h1>',
        f'<p class="research-notes"><a href="{spec.NOTES}">Research notes</a></p>',
        info(spec.SOURCE),
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>Preamplification and library indexing</h2>',
        '<p>Quasi-random priming creates copies bearing primer-derived ends. '
        'The two primers from the same well contribute distinct i5 and i7 indexes '
        'during library amplification. The pooled product carries the footprints '
        'targeted by the manual’s recommended KAPA quantification assay.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("preamp_product", "released_dna"),
            ("library", "preamp_product"),
            ("pooled_libraries", "well_a1_pool_aliquot"),
            ("quantified_library", "cleanup_aliquot"),
            ("loaded_library", "quantified_library"),
        )),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        panel(library.rows(), cls="long",
              caption="INFERRED — well A1 example with TruSeq HT arms, read-backed quasi-random bases and inferred P5/P7 termini"),
        f'<p>The kit manual reports quasi-random bases in the first {M.QUASI_RANDOM_CYCLES} cycles of a read. '
        f'It recommends trimming {M.TRIM_BASES} bases for alignment. The A1 example shows physical i5 and i7 '
        'indexes, inferred TruSeq HT adapter arms and outer termini at the P5 and P7 footprint ends. '
        'Read 1 starts in the 11 quasi-random bases after the Read 1 site; a short insert reads through '
        'the copied quasi-random bases into the Read 2-side adapter. Rubicon does not print its primers, '
        'so the arms are inferred from the TruSeq HT index identification and from read-through in the QRP deposit.</p>',
        '<p>The manufacturer recommends at least 5% PhiX for the MiSeq example. '
        'The suggested 16 pM starting concentration applies to a 300 bp average library. '
        'Shorter fragments in the broad size distribution can cluster more efficiently.</p>',
        '<h3>Separate GM12878.QRP benchmark</h3>',
        sp.read_spec_table(spec.READ_SPECS,
                           "Reported QRP acquisition using standard primers on NextSeq 500."),
        '<p>The matched human benchmark used the supplied R300381 indexing primers, '
        'monitored amplification with SYBR Green and stopped at mid-exponential amplification. '
        'The imaged index cycles leave the captured positions around the kit’s eight-base indexes open. '
        f'<a href="{M.QRP_REPORT}">Published QRP methods</a> · '
        f'<a href="{M.QRP_RUN}">Deposited single-read run</a></p>',
        '<p>NCBI SRA lists the original submission as a BAM and separately lists its normalized '
        'archive objects. In the first 424,717 ENA reads, 119 reach AGATCGGAAG; the ten bases before the '
        'adapter-adjacent base are A or C, and the read-through continues as the TruSeq Read 2-side adapter. '
        f'<a href="{escape(M.QRP_ORIGINAL_METADATA, quote=True)}">NCBI SRA submission metadata</a></p>',
        '</section>',
        '<details><summary>KAPA P5 and P7 footprint check</summary>',
        panel(graph.steps["quantify_pool"].geometry.rows(), cls="long",
              caption="Primer contacts for the separate analytical aliquot"),
        '</details>',
        '<details><summary>Index orders, manual discrepancies and run scope</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        '<p>The original Rubicon plate map documents the 48 wells and their index words. '
        f'<a href="{M.RUBICON_PLATE_MAP}">Rubicon QAM-113-001 plate map</a></p>',
        f'<p>{spec.CAVEAT}</p><p>{spec.SEQUENCING_ENDING}</p><seq>',
        *oligo_rows(spec.oligos()),
        '</seq></details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
