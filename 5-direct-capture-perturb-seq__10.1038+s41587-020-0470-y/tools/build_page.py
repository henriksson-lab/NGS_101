#!/usr/bin/env python3
"""Build the 5-prime direct-capture Perturb-seq schematic."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import direct_capture as C
from chemdraw import oligo, panel, protocol_graph_panels
from page import caveat, head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page, PrimerBindingSection

OUT = HERE.parent / "5-direct-capture-perturb-seq.html"


def render() -> str:
    graph = C.protocol_graph()
    return assemble_page(graph, [
        head("5′ direct-capture Perturb-seq"),
        '<main class="wrap" data-protocol-complete="true">',
        '<h1>5′ direct-capture Perturb-seq</h1>',
        '<p class="research-notes"><a href="01_5p-direct-capture-perturb-seq.html">Research notes</a></p>',
        info('Defining source: <a href="https://doi.org/10.1038/s41587-020-0470-y">Replogle et al., <i>Nature Biotechnology</i> (2020)</a>. This page shows the standard sgRNA-CR1 branch of the 5′ protocol.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 gives the 16-base cell barcode and ten-base UMI. '
        'Index 1 supplies the eight-base sample index. Read 2 crosses the '
        'constant region to identify the guide spacer. Supplementary Note 3 '
        'recommends 98 bases for Read 2. The reported UPR experiments acquired '
        '125 bases. The shared cell barcode relates guide reads to the separate '
        'gene-expression library.</p>',
        panel(C.final_scene().rows(), cls="small",
              caption="Final purified guide library. INFERRED — the bead-derived "
                      "partial Read 1, spacer and switch bases follow the kit architecture."),
        '<h2>From the recovered cDNA to the purified guide library</h2>',
        '<p>The short guide cDNA is recovered from the supernatant. Bead-retained '
        'cDNA feeds the separate gene-expression library. After the guide '
        'library is indexed, cleanup retains library fragments for sequencing.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, annotations=False, first_view=(
            ("guide_fraction", "amplified_guide_cdna"),
            ("purified_library", "library"),
        )),
        '<details><summary>Read table and primer placement</summary>',
        PrimerBindingSection("purified_library", "Sequencing", "Sequencing",
                             intro_html="The modeled layout follows Supplementary Note 3."),
        '</details>',
        '<details><summary>Source scope and oligo provenance</summary>',
        caveat(C.BEAD_CAVEAT),
        AnnotationSlot.INTRO,
        f'<seq>{oligo("oJR160", C.ojr160_segments())}</seq>',
        f'<seq>{oligo("oJR163 (forward)", C.ojr163_segments())}\n\n{oligo("oJR165 (indexed reverse)", C.ojr165_segments())}</seq>',
        '</details></main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
