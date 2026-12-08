#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import picoplex_dna_seq as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import annotation_rows, panel, protocol_graph_panels, strand_row
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "picoplex-dna-seq.html"


def render():
    graph = M.protocol_graph()
    spec = M.spec
    library = graph.materials["library"].state
    return assemble_page(graph, (
        head(spec.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{spec.TITLE}</h1>',
        f'<p class="research-notes"><a href="{spec.NOTES}">Research notes</a></p>',
        info(spec.SOURCE),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1 and Read 2</strong> map opposite ends of genomic DNA after '
        'trimming the primer-derived prefix. The physical <strong>i7 and i5</strong> '
        'tags identify the sample library. Acquired index cycles remain unassigned.</p>',
        '<p>The manual describes 11 quasi-random cycles in each mate and instructs '
        'trimming 14 bases for alignment. The identity of the three additional bases '
        'removed remains open.</p>',
        panel([strand_row(library), *annotation_rows(library)], cls="long",
              caption="Representative A1 indexed strand, with inferred index orientation "
                      "and unresolved common handles."),
        '<details><summary>Expected read content and instrument example</summary>',
        sp.read_spec_table([
            sp.read_spec("Read 1", None, "Quasi-random prefix and genomic sequence from one end", "include"),
            sp.read_spec("Index 1 (i7)", None, "Physical eight-base i7 sample index (D701–D706)", "demultiplex"),
            sp.read_spec("Index 2 (i5)", None, "Physical eight-base i5 sample index (D501–D508)", "demultiplex"),
            sp.read_spec("Read 2", None, "Quasi-random prefix and genomic sequence from the opposite end", "include"),
        ], "The guide cites MiSeq v3 as an example. Executed cycles and sequencing primer "
           "contacts remain open."),
        '</details>',
        '<h2>How the preamplified genome acquires both sample indexes</h2>',
        '<p>Quasi-random priming creates copies bearing primer-derived ends. '
        'The two index primers from the same well contribute separate i5 and i7 '
        'windows during library amplification.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("preamp_product", "released_dna"),
            ("library", "preamp_product"),
        )),
        '<details><summary>Index orders, manual discrepancies and run scope</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        f'<p>{spec.CAVEAT}</p><p>{spec.SEQUENCING_ENDING}</p><seq>',
        *oligo_rows(spec.oligos()),
        '</seq></details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
