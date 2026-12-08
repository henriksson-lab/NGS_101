#!/usr/bin/env python3
"""Build the 10x Chromium Single Cell 3' Gene Expression v1 page."""
from __future__ import annotations

import sys
import json
from html import escape
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import chromium_v1 as C
import seqprimers as sp
from protocol_views import PrimerBindingSection
from chemdraw import protocol_graph_panels
from page import head, info

OUT = HERE.parent / "10x-chromium-single-cell-3-ge-v1.html"
REVIEW = HERE.parents[1] / "catalogue" / "source_reviews" / (HERE.parent.name + ".json")
SOURCE_LABELS = {
    "paper": "Zheng et al. published article",
    "kapa_kr0405_v817": "Roche KAPA Illumina library quantification KR0405 v8.17",
    "vendor_guide": "10x CG00026 Rev B user guide",
    "preprint": "Zheng et al. bioRxiv v1",
    "preprint_supp_figures": "BioRxiv supplementary figures",
    "preprint_supp_table": "BioRxiv supplementary workbook",
    "published_supp_figures": "Published supplementary figures",
    "published_supp_pca": "Published PCA workbook",
    "published_supp_barcodes": "Published barcode workbook",
    "published_supp_clusters": "Published cluster workbook",
    "published_supp_genes": "Published gene workbook",
    "vendor_whitelist": "10x 737K barcode whitelist",
}


def source_checklist() -> str:
    """Render the accepted-missing source scope from its checked-in review."""
    review = json.loads(REVIEW.read_text(encoding="utf-8"))
    sources = review["source_checklist"]
    if review["status"] != "accepted_missing" or {s["id"] for s in sources} != set(SOURCE_LABELS):
        raise ValueError("v1 public source checklist and accepted review disagree")
    rows = []
    for source in sources:
        first, second = source["pass_1"], source["pass_2"]
        if (source["availability"] != "read" or not first or not second
                or first["reviewer"] == second["reviewer"]):
            raise ValueError("accepted source lacks two independent original readings")
        outcome = "Relevant" if source["relevance"] == "relevant" else "Checked; not chemistry relevant"
        if source["role"] == "linked_material":
            outcome += "; followed from " + source["discovered_from"].replace("_", " ")
        if source.get("scope"):
            outcome += ". " + source["scope"]
        rows.append(f'<tr data-source-id="{escape(source["id"])}"><td>{escape(SOURCE_LABELS[source["id"]])}</td>'
                    f'<td>{escape(outcome)}</td><td>Two independent reads</td></tr>')
    links = review["linked_information"]
    if links["result"] != "enumerated" or not links.get("pass_1") or not links.get("pass_2"):
        raise ValueError("accepted source review has incomplete linked-information check")
    return ('<h2>Checked source list</h2><p>Source review scope: two independent readers checked '
            'the article, guide and the linked material listed below. '
            '<span data-linked-disposition="enumerated">Linked information: enumerated and followed.</span> '
            + escape(links.get("outstanding", "")) + '</p><table><thead><tr><th>Source</th><th>Disposition</th>'
            '<th>Review</th></tr></thead><tbody>' + ''.join(rows) + '</tbody></table>')


def main() -> None:
    graph = C.protocol_graph()
    plan = graph.sequencing["library"]
    page = "\n".join([head("10x Chromium Single Cell 3' GE v1 chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>10x Chromium Single Cell 3-prime Gene Expression v1</h1>',
        '<p class="research-notes"><a href="01_10x-3p-v1.html">Research notes and source scope</a></p>',
        info('Defining source: <a href="https://doi.org/10.1038/ncomms14049">Zheng et al., <i>Nature Communications</i> (2017)</a>; protocol authority: 10x Genomics CG00026 Rev B.'),
        '<h2>Sequencing readout</h2>',
        '<p>Read 1 sequences cDNA. The i7 read supplies the 14-base cell barcode, '
        'and i5 supplies the sample index. Read 2 measures the 10-base UMI in '
        'the main recipe. Earlier libraries reported by Zheng et al. used a '
        '5-base UMI and a five-cycle Read 2.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.required_roles, read_length_basis=plan.read_length_basis),
        sp.diagram(plan.library, plan.primers,
                   caption="Inferred v1 library with reconstructed standard-adapter bases"),
        '<div class="caveat"><b>Sequence boundary.</b> The paper prints anchored (T)30VN '
        'and the 10x barcode whitelist supplies individual barcode members. The checked source '
        'set does not give a complete synthesized v1 bead oligo. Reconstructed adapter bases '
        'are dotted.</div>',
        '<h2>From barcoded cDNA to the sequencing library</h2>',
        '<p>Reverse transcription from the bead primer adds the cell barcode and UMI '
        'next to the transcript’s poly(A) end. Template switching supplies the '
        'opposite cDNA amplification handle. The retained sheared fragment keeps '
        'the bead-derived end. R1 adaptor ligation and sample-index PCR make its '
        'cDNA and identity reads accessible.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("switched", "occupied"),
                                          ("fragments", "shear_input"),
                                          ("adapted", "sized_fragments"),
                                          ("indexed", "ligated"))),
        '<details><summary>Detailed sequencing-primer placement</summary>',
        PrimerBindingSection("library", "Library sequencing", "Sequencing",
                             show_read_content=False).render(graph),
        '</details>',
        '<details><summary>Original sources and the two independent checks</summary>',
        source_checklist(),
        '</details>',
        '</div>'])
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
