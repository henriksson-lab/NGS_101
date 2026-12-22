#!/usr/bin/env python3
"""Build the Pi-ATAC sequencing readout and molecular workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import pi_atac as P
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, render_annotations

OUT = HERE.parent / "pi-atac-seq.html"


def render() -> str:
    graph = P.protocol_graph()
    terminal = "loaded_sequencing_pool"
    plan = graph.sequencing[terminal]
    reads = tuple(
        SourceRead(role, plan.read_lengths.get(role), content, plan.read_uses[role])
        for role, content in (
            ("Read 1", "One end of the accessible chromatin fragment"),
            ("Read 2", "Opposite end of the same fragment"),
        )
    )
    return "\n".join([
        head("Pi-ATAC-seq library chemistry"), '<main class="wrap" data-protocol-complete="true">',
        '<h1>Pi-ATAC-seq — protein indexing and chromatin accessibility</h1>',
        info('<a href="https://doi.org/10.1038/s41467-018-07115-y">Chen et al., Nature Communications (2018)</a>.'),
        '<p><a href="01_pi-atac-seq.html">Research notes</a></p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From index-sorted cells to the ATAC library</h2>',
        '<p>Bulk tagmentation marks accessible DNA. Index sorting records antibody '
        'fluorescence and deposits a cell in a separate well. Reverse-crosslinking '
        'releases its DNA, and well-specific PCR adds the library indexes before '
        'the wells are pooled and size-selected.</p>',
        '<p>The article and author protocol disagree on reverse-crosslinking, '
        'primer concentration and proteinase K conditions. The reversal label '
        'follows the published article. Neither source states '
        'which values were used for the reported plates.</p>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tagmented_cells", "stained_cells"), ("single_cell_wells", "sorting_cells"),
            ("released_fragments", "single_cell_wells"), ("library", "released_fragments"),
            ("excised_library", "minelute_pool"),
        )),
        SequencingReadout(
            terminal, reads=reads,
            note="Two 75-base HiSeq 4000 mates cover accessible DNA. A well identifier links "
                 "the library to the protein measurements recorded by FACS. The article and "
                 "author protocol do not list which index pair each well received or the "
                 "index-read cycles.",
            caption="INFERRED — Nextera-compatible library built by the Buenrostro 2015 v2_Ad1/v2_Ad2 primer families.",
        ).render(graph),
        '<details><summary>Primer source scope and published condition discrepancies</summary>',
        '<p>The author protocol names Ad1/Ad2 stocks and cites the '
        '<a href="https://doi.org/10.1038/nature14590">Buenrostro scATAC predecessor</a>. '
        'Its Supplementary Table 1 prints the indexed v2_Ad1 and v2_Ad2 families drawn as inferred here; the article’s 96 × 90 adapter combinations fit them.</p>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
