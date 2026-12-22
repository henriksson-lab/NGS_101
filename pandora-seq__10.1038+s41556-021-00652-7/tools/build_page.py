#!/usr/bin/env python3
"""Build the somatic PANDORA-seq workflow and retained library readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page


OUT = HERE.parent / "pandora-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    readout = SequencingReadout(
        "library", caption="Inferred PANDORA-seq library for the somatic PNK-first preparation",
        note=("Read 1 starts at the small-RNA insert, which has the same sequence "
              "orientation as the RNA. This view follows the reported somatic SE50 "
              "acquisition. The paper describes a separate SE75 sperm-head run."),
        reads=(SourceRead("Read 1", 50, "Endogenous small-RNA insert after adapter trimming", "include"),),
    )
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>T4 PNK makes small-RNA termini compatible with ligation. AlkB reduces '
        'internal methylation that can stop reverse transcription. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From size-selected endogenous RNA to a small-RNA library</h2>',
        '<p>After pretreatment, the second gel selection retains 15–45 nt RNA. '
        'The first adapter carries the RT-primer site. The second gives cDNA its '
        'forward PCR contact. The two PCR primers add the inferred flow-cell ends.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("repaired_rna", "total_rna"),
            ("demethylated_rna", "pnk_clean"),
            ("library_rna", "treated_clean"),
            ("library", "library_rna"),
        )),
        readout,
        '<details><summary>Treatment variants and library evidence</summary>',
        info(M.CAVEAT),
        '<p>Matched HeLa PANDORA-seq sample GSM4293330 links to SRR11004112. '
        'Its sampled archive reads span 15–44 bases. The matched GEO record names '
        'the NEBNext Multiplex Small RNA library preparation. The archive prefix '
        'has no reproducible 3′ adapter read-through.</p>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>NEBNext adapter and primer orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '</main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
