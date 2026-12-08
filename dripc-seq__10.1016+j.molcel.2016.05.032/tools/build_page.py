#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels, strand_row
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT=H.parent/"dripc-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    return "\n".join([
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<h2>Sequencing readout</h2>',
        '<p>The library reports the RNA that participated in captured RNA:DNA '
        'hybrids. Selection preserves its first-strand cDNA copy for amplification. '
        'The 2016 HiSeq 2000 primer directions and read assignments remain open.</p>',
        sp.read_spec_table(chem.READ_SPECS, chem.READ_SPECS_NOTE),
        panel([strand_row(plan.library, prefix="5'- ", suffix=" -3'")], cls="long",
              caption="Inferred regional view of the 2016 library, oriented along the "
                      "retained first cDNA. Adapter sequences, end junctions and read "
                      "directions remain unresolved."),
        '<h2>How the reads are built</h2>',
        '<p>S9.6 selects hybrids. DNase releases the RNA template by digesting the '
        'DNA. Reverse transcription copies that RNA and second-strand synthesis '
        'marks the opposite DNA with dUTP. The cDNA is then fragmented. '
        'The 2016 adapter construction remains unresolved. UDG acts on the '
        'uracil-containing strand before the first-strand library is amplified.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("captured", "fragments"), ("released_rna", "drip_eluate"),
                        ("marked_duplex", "rt_setup"),
                        ("amplified_library", "udg_input")),
        ),
        '<details><summary>2019 comparison and source limits</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        info(chem.CAVEAT), '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
