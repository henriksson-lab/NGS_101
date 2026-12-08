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
from chemdraw import oligo, protocol_graph_panels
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
    return '<h2>How the reads are built</h2>\n' + protocol_graph_panels(
        graph, collapse_precursors=True,
        first_view=(("indexed_fragments", "nuclei"),
                    ("droplet_indexed", "productive_droplets"),
                    ("library", "retained_dna"),
                    ("index_selection_eluate", "library")),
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
<p>In the published maize nuclei libraries, each genomic mate starts with an inline
5-nt Tn5 barcode and 19-nt mosaic end. Index 2 supplies the 16-nt GEM barcode.
Together the A and B tags and the GEM barcode identify a nucleus. Index 1 identifies
the sample.</p>
{sp.read_content_table(lib, plan.primers, plan.read_lengths, plan.read_uses,
    acquired_roles=plan.required_roles, unplaced_reads=plan.unplaced_reads,
    acquisition_unspecified=plan.acquisition_unspecified,
    unassigned_roles=plan.unassigned_roles, read_length_basis=plan.read_length_basis)}
{sp.diagram(lib, plan.primers, caption="Indexed maize chromatin fragment with four custom read directions")}
{info(html.escape(plan.limitation))}
<details><summary>Detailed sequencing-primer placement</summary>
{table(("Read", "Primer", "Primer site", "First bases"), rows)}
</details>'''


def main() -> None:
    graph = S.protocol_graph()
    page = assemble_page(graph, [head("scifi-ATAC-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>scifi-ATAC-seq &mdash; chromatin accessibility in maize nuclei</h1>',
        info('Defining source: <a href="https://doi.org/10.1186/s13059-024-03235-5">'
             'Zhang et al., Genome Biology 25:90 (2024)</a> and Additional files 1&ndash;2.'),
        sequencing(graph.sequencing["submitted_library"]),
        '<p>Plate tagmentation installs the A and B tags before nuclei are pooled. '
        'Extension from the gel-bead primer adds the GEM barcode to the selected '
        'strand. Sample-index PCR and size selection produce the sequenced fraction.</p>',
        construction(graph),
        '<p>The sources differ on plate-axis labels, the number of B adapters and '
        'whether the A and B transposomes were loaded separately. The representative '
        'A/B library uses the adapter sequences printed in Table S1.</p>',
        '<details><summary>Plate design and source discrepancies</summary>',
        AnnotationSlot.INTRO, '</details>',
        '<details><summary>Supporting reaction annotations</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Source scope and index assignment</summary>',
        info('The published article supersedes <a href="https://doi.org/10.1101/2023.09.17.558155">'
             'bioRxiv 2023.09.17.558155</a>. The cited 10x CG000209 v1.1 Rev E guide supplies the '
             'GEM single-stranded handoff and bead and sample-index primer family structures. '
             'The i7 sample index is an unassigned 8-nt placeholder.'),
        '</details>',
        '<details><summary>Oligo orders</summary>', oligos(), '</details>',
        '</div>'])
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
