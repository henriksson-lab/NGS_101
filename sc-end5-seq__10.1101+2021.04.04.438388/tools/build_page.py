#!/usr/bin/env python3
"""Build the two sc-end5-seq workflows and their paired-end readouts."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as S
from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, render_annotations

OUT = HERE.parent / "sc-end5-seq.html"


def render() -> str:
    graph = S.protocol_graph()
    reads = (
        SourceRead("Read 1", 75, "Cell barcode, UMI and template-switch tract before the transcript 5′ end", "include"),
        SourceRead("Read 2", 75, "Transcript-derived mate from the fragmented opposite end", "include"),
    )
    routes = (
        ("dt", "Oligo(dT)-primed library"),
        ("random", "Random-hexamer-primed library"),
    )
    workflows = []
    library_views = []
    for prefix, heading in routes:
        workflows.append(f"<h3>{heading}</h3>")
        workflows.append(workflow_panel(workflow_from_protocol_graph(
            graph, f"{prefix}_post_index_eluate",
            omit_unchanged={f"{prefix}_pre_fragment_cleanup", f"{prefix}_gex_upper_size_selection",
                            f"{prefix}_gex_ligation_cleanup"},
        ), caption=f"{heading} through template switching, fragmentation and index PCR"))
        library_views.extend((
            f"<h3>{heading}</h3>",
            SequencingReadout(
                f"{prefix}_library",
                caption=f"Inferred initial-kit 5′ GEX duplex for the {heading.lower()}",
                reads=reads,
            ).render_library(graph),
        ))
    return "\n".join([
        head(S.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{S.TITLE}</h1>', info(S.SOURCE),
        '<p>Both preparations capture transcript 5′ ends by template switching. '
        'Oligo(dT) binds poly(A) RNA. The random hexamer primes within compatible RNAs. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From two priming routes to 5′ cDNA libraries</h2>',
        '<p>The initial Chromium 5′ kit supplies the bead barcode and UMI. '
        'The fragment carrying that end receives the Read 2 adapter and acquires '
        'P5 and P7 during index PCR.</p>',
        *workflows,
        '<details><summary>Full preparation, cleanup fractions and analytical aliquots</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>The preprint reports 75-base paired reads on HiSeq 2500 for both preparations. '
        'The transcript boundary after the template-switch sequence is used to infer candidate start sites. '
        'Unencoded bases near that boundary vary.</p>',
        *library_views,
        '</section>',
        '<details><summary>Printed oligos and inferred PCR contacts</summary>',
        '<seq>', *(f'<p>{oligo}</p>' for oligo in S.oligos()), '</seq>',
        info(S.CAVEAT), render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        f'<p class="research-notes"><a href="{S.NOTES}">Research notes</a></p>',
        '</main>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
