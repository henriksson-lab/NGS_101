#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import seqprimers as sp
import teloseq as M
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "telo-seq.html"
protocol_graph = M.protocol_graph


def render():
    graph = protocol_graph()
    library = graph.materials["loaded_library"]
    plan = graph.sequencing[library.id]
    return assemble_page(graph, (
        head(M.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{M.TITLE}</h1>',
        '<p class="research-notes"><a href="01_telo-seq.html">Research notes</a></p>',
        info(M.SOURCE),
        '<p>Telo-seq measures native human telomeres from single DNA molecules.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec("Sequencing output", "variable",
                         "One nanopore DNA strand, read 5′→3′ from the C-rich telomere into the subtelomere",
                         "include"),
        ], plan.limitation),
        panel(library.state.rows(), cls="long",
              caption="Representative telorette-tagged endpoint with the inferred S1–AMII contact."),
        AnnotationSlot.SEQUENCING,
        '<h2>How the chromosome end acquires nanopore motor entry</h2>',
        '<p>The telorette attaches to the native C-rich strand. Its S1 splint presents '
        'the inferred AMII contact. The full historical motor assembly remains open.</p>',
        '<p>Supplementary Table 7 labels two distinct telorettes T3 and omits the label T4. '
        'The diagram uses all six published sequences.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("telorette_ligated", "genomic_dna"),
            ("ecorv_cut", "inactivate_t4_ligase_product"),
            ("distal_tailed", "inactivate_ecorv_product"),
            ("s1_annealed", "ampure_1x_eluate"),
            ("library", "ampure_05x_eluate"),
        )),
        '<details><summary>Oligo orders and the published telorette labels</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        f'<div class="caveat">{M.DISCREPANCY}</div><seq>',
        *oligo_rows(M.oligos()),
        '</seq></details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
