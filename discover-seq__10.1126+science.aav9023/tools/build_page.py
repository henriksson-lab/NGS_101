#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "discover-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan, = graph.sequencing.values()
    placeholders = tuple(part.name + "'" for part in plan.library if part.is_role_token())
    return "\n".join((
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 and Read 2 sequence 100 bases from opposite ends of '
        'MRE11-enriched genomic fragments under the detailed protocol. A pileup '
        'of mapped fragment ends at the same coordinate supports a candidate '
        'break. The six-base i7 identifies the sample library.</p>',
        panel(duplex_rows(plan.library, label="library", unpaired=placeholders), cls="long",
              caption=M.FINAL_CAPTION),
        '<p>INFERRED — Illumina does not print the TruSeq ChIP adapter or PCR '
        'Primer Cocktail orders. The diagram uses the standard full-length TruSeq '
        'adapter arms, and the PCR Primer Cocktail is drawn as P5- and P7-end primers.</p>',
        '<h2>From MRE11-enriched chromatin to the sequencing library</h2>',
        '<p>MRE11 immunoprecipitation selects chromatin carrying the repair '
        'protein. The recovered DNA receives adapters and is copied into '
        'the indexed library.</p>',
        '<p>The detailed protocol describes two sheared-chromatin size '
        'ranges, 150–500 bp and 200–500 bp. The model leaves the exact '
        'range open.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, annotations=False, first_view=(
            ("chip_dna", "fragments"),
            ("library_library", "chip_dna"),
        )),
        '<details><summary>Read table and compatible primer placement</summary>',
        sp.section(plan.library, plan.primers, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths, intro=M.SEQUENCING_INTRO),
        '</details>',
        '<details><summary>Kit scope, size evidence and reagent provenance</summary>',
        info(M.CAVEAT), '<seq>', *oligo_rows(M.oligos()), '</seq>',
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
