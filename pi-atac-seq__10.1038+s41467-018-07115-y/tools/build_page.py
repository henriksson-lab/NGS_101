#!/usr/bin/env python3
"""Build the Pi-ATAC sequencing readout and molecular workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import pi_atac as P
import seqprimers as sp
from chemdraw import Scene, annotation_rows, panel, protocol_graph_panels
from page import caveat, head, info
from protocol_graph import AnnotationSlot
from protocol_views import PrimerBindingSection, render_annotations

OUT = HERE.parent / "pi-atac-seq.html"


def render() -> str:
    graph = P.protocol_graph()
    terminal = "loaded_sequencing_pool"
    plan = graph.sequencing[terminal]
    lib = plan.library
    reads = tuple(
        sp.read_spec(role, plan.read_lengths.get(role), content, plan.read_uses[role])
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
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Two 75-base HiSeq 4000 mates read opposite ends of each accessible '
        'genomic fragment. A well identifier links the ATAC library to the protein '
        'measurements recorded by FACS for the same cell. The well-to-primer '
        'mapping and index acquisition remain unassigned.</p>',
        sp.read_spec_table(reads),
        panel([*Scene.duplex(list(lib), label="library").rows(), *annotation_rows(lib)],
              cls="long", caption="Inferred Nextera-compatible library from the Ad1/Ad2 comparator."),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From index-sorted cells to the ATAC library</h2>',
        '<p>Bulk tagmentation marks accessible DNA. Index sorting records antibody '
        'fluorescence and deposits a cell in a separate well. Reverse-crosslinking '
        'releases its DNA, and well-specific PCR adds the library indexes before '
        'the wells are pooled and size-selected.</p>',
        '<p>The article and author protocol disagree on reverse-crosslinking, '
        'primer concentration and proteinase K conditions. The reversal label '
        'follows the published article. The exact study conditions remain unresolved '
        'across the two sources.</p>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tagmented_cells", "stained_cells"), ("single_cell_wells", "sorting_cells"),
            ("released_fragments", "single_cell_wells"), ("library", "released_fragments"),
            ("excised_library", "minelute_pool"),
        )),
        '<details><summary>Primer placement and source scope</summary>',
        '<p>The author protocol names Ad1/Ad2 stocks and cites the '
        '<a href="https://doi.org/10.1038/nature14590">Buenrostro scATAC predecessor</a>. '
        'Its Supplementary Table 1 prints the primer family used as the reference for this diagram.</p>',
        PrimerBindingSection(terminal, "Sequencing primer placement", "Conditional Nextera reference").render(graph),
        info(plan.limitation),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '<details><summary>Crosslink reversal and primer-stock discrepancies</summary>',
        caveat('The article lists 20 µl reverse-crosslink buffer, '
               '65 °C overnight, and 25 mM barcoding primer. The '
               '<a href="https://doi.org/10.17504/protocols.io.q6gdzbw">author protocol</a> '
               '(23 October 2018, steps 26, 32, 34) lists 25 µl, 60 °C, and 25 µM Ad1/Ad2. '
               'Its step 25 proteinase K dilution yields 200 µg/ml, while the printed text says '
               '200 µg/µl and the article lists 5 ng/ml.'),
        '</details></main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
