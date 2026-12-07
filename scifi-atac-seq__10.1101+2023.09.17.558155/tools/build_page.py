#!/usr/bin/env python3
"""Build the diagram-centric scifi-ATAC-seq chemistry page."""
from __future__ import annotations

import html
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import nextera as nx
import scifi_atac as S
import seqprimers as sp
from chemdraw import annotation_rows, oligo, panel, protocol_graph_panels, strand_row
from page import head, info, table
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "scifi-atac-seq.html"


def oligos() -> str:
    rows = [
        oligo("Tn5 A adapter", S.adapter_a()),
        oligo("Tn5 B adapter", S.adapter_b()),
        oligo("Shared ME bottom", [S.seg("ME reverse complement", nx.ME_RC, "me")], mods="/5Phos/"),
        oligo("10x scATAC v1.1 gel-bead oligo", S.bead_oligo(), five="bead-|-5'-"),
        oligo("10x SI-PCR Primer B", list(S.si_pcr_forward())),
        oligo("10x Single Index N i7 primer", list(S.si_pcr_reverse())),
    ]
    return "<h2>Key oligos</h2><seq>" + "".join(rows) + "</seq>"


def construction(graph) -> str:
    return '<h2>Library construction</h2>\n' + protocol_graph_panels(
        graph, first_view=(("index_selection_eluate", "indexed_fragments"),),
    )


def sequencing(plan) -> str:
    lib = plan.library
    rows = []
    for primer in plan.primers:
        hit = sp.locate(lib, primer)
        rows.append((html.escape(primer.role), html.escape(primer.name),
                     html.escape(hit.strand + " strand: " + ", ".join(hit.covers)),
                     f"<code>{html.escape(hit.reads)}</code>&hellip;"))
    return f'''<h2 id="sequencing-readout">Sequencing readout</h2>
{info('Four custom primers are used. Read 1 and Read 2 each begin with a 5-nt Tn5 barcode then the 19-nt ME in the raw acquisition; Index 1 reports sample index and Index 2 the 16-nt GEM barcode.')}
{info(html.escape(plan.limitation))}
{sp.diagram(lib, plan.primers)}
{table(("Read", "Primer", "Primer site", "First bases"), rows)}
{sp.read_content_table(lib, plan.primers, plan.read_lengths, plan.read_uses,
    acquired_roles=plan.required_roles, unplaced_reads=plan.unplaced_reads,
    acquisition_unspecified=plan.acquisition_unspecified,
    unassigned_roles=plan.unassigned_roles, read_length_basis=plan.read_length_basis)}'''


def main() -> None:
    graph = S.protocol_graph()
    page = assemble_page(graph, [head("scifi-ATAC-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>scifi-ATAC-seq &mdash; plate pre-indexing plus overloaded 10x scATAC</h1>',
        info('Defining source: <a href="https://doi.org/10.1186/s13059-024-03235-5">Zhang et al., Genome Biology 25:90 (2024)</a> and its Additional files 1&ndash;2 (preprint <a href="https://doi.org/10.1101/2023.09.17.558155">bioRxiv 2023.09.17.558155</a> superseded). Droplet chemistry follows the 10x CG000209 v1.1 guide; The paper-cited Rev E establishes the GEM single-stranded handoff and the bead and sample-index primer family structures. The i7 sample index is an unassigned 8-nt placeholder: the paper names no index well.'),
        AnnotationSlot.INTRO,
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        sequencing(graph.sequencing["submitted_library"]),
        info("The walkthrough starts at plate-preindexed nuclei. The first tagmentation "
             "supplies the inline A and B identifiers on the two ends of the representative "
             "fragment. Subsequent gel-bead extension contributes the GEM barcode."),
        construction(graph),
        '<details><summary>Supporting reaction annotations</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Oligo orders</summary>', oligos(), '</details>',
        '</div>'])
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
