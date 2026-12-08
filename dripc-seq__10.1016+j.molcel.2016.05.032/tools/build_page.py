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
from protocol_views import deposited_read_layouts, render_annotations

OUT=H.parent/"dripc-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    archive, = plan.deposited_reads
    (_, length), = archive.reads
    return "\n".join([
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1</strong> reports RNA from captured RNA:DNA hybrids through its '
        f'first-strand cDNA copy. The matched NT2 replicate deposits a single {length}-base read. '
        'The native sequencing primer orientation and index acquisition remain open.</p>',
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
            first_view=(("captured", "extracted"), ("amplified_library", "drip_eluate")),
        ),
        '<details><summary>Archived NT2 read settings and processing limits</summary>',
        sp.read_spec_table(chem.READ_SPECS, chem.READ_SPECS_NOTE),
        deposited_read_layouts(plan), '</details>',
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
