#!/usr/bin/env python3
"""Build the plate-based Prox-seq reporter readout and workflow."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import PrimerBindingSection, assemble_page

OUT = HERE.parent / "prox-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    plan = graph.sequencing["library"]
    unpaired = tuple(part.name + "'" for part in plan.library if part.is_role_token())
    spans = {entry.feature.id: f"{entry.cycle_start}–{entry.cycle_end}"
             for entry in sp.feature_spans(plan.library, plan.primers, plan.read_lengths)
             if entry.read == "Read 1"}
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, "The Jurkat/Raji plate experiment uses one reporter read "
                           "and two index reads on NextSeq. The index pair identifies the cell’s well."),
        panel(duplex_rows(plan.library, label="one example well library", unpaired=unpaired),
              cls="long", caption="INFERRED — reporter copied from the plate PCR precursor. "
                                  "The displayed i7 uses the Table 9 N701 example. The i5 member and length remain open."),
        f'<p>On this model, Read 1 reaches the probe A UMI at cycles {spans[M.PLA_UMI.id]} '
        f'and the two protein barcodes at {spans[M.BARCODE_A.id]} and {spans[M.BARCODE_B.id]}. '
        'The connector aligns the antibody-bound probes and remains separate from the joined DNA.</p>',
        AnnotationSlot.INTRO,
        '<h2>From two probes on the connector to one indexed reporter</h2>',
        '<p>After ligation, the plate lysate supplies the original poly(A)-ended DNA reporter. '
        'Oligo(dT)GT primes the first copy, and U_fwd creates the paired founder. '
        'A separate indexing PCR adds the well indexes before pooling.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("joined", "hybrid"),
            ("preamp_founder", "preamp_aliquot"),
            ("indexed", "index_input"),
        )),
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Read 1 and index primer placements on the example reporter</summary>',
        PrimerBindingSection("library", "SmartPLA custom primer contacts",
                             "Primer placement on the representative library", show_read_content=False),
        '</details>',
        '<details><summary>Probe, connector and primer orders</summary>',
        info(M.CAVEAT), '<seq>', *oligo_rows(M.oligos()), '</seq>',
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
