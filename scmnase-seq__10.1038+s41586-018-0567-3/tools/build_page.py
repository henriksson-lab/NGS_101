#!/usr/bin/env python3
"""Build the diagram-centric scMNase-seq chemistry page."""
from __future__ import annotations

import html
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scmnase_seq as S
import seqprimers as sp
from chemdraw import oligo, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from protocol_views import render_annotations
from protocol_graph import AnnotationSlot
from page import head, info, table

OUT = HERE.parent / "scmnase-seq.html"
SUPPLEMENT_URL = (
    "https://media.springernature.com/original/springer-static/esm/"
    "art%3A10.1038%2Fs41586-018-0567-3/MediaObjects/41586_2018_567_MOESM1_ESM.pdf"
)


def sequencing_details(plan, lib) -> str:
    rows = []
    for primer in S.SEQ_PRIMERS:
        hit = sp.locate(lib, primer)
        if hit is None:
            raise ValueError(f"{primer.name} has no site")
        rows.append((html.escape(primer.role), html.escape(primer.name),
                     html.escape(", ".join(hit.covers)),
                     f"<code>{html.escape(hit.reads)}</code>&hellip;"))
    read_specs = tuple(
        sp.read_spec(role, plan.read_lengths.get(role), "MNase-protected genomic fragment",
                     plan.read_uses[role])
        for role in plan.acquired_roles
    )
    return "".join([
        '<details><summary>Read settings and conditional primer sites</summary>',
        sp.read_spec_table(read_specs, "Reported paired-end HiSeq 2500 acquisition."),
        '<p>Sampled GB3722 spots contain two 50-base reads with adapter '
        'read-through matching the reference. Instrument cycles remain unassigned. '
        '<a href="https://www.ebi.ac.uk/ena/browser/view/SRR6426710">GB3722 reads</a></p>',
        table(("Read", "Primer", "Primer site", "First bases"), rows),
        '</details>',
    ])


def render() -> str:
    graph = S.protocol_graph()
    lib = graph.materials["library"].state
    return "\n".join([
        head("scMNase-seq library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>scMNase-seq &mdash; MNase-protected DNA from one cell</h1>',
        info('<a href="https://doi.org/10.1038/s41586-018-0567-3">Lai et al., <i>Nature</i> (2018)</a>.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1 and Read 2</strong> locate opposite ends of each MNase-protected '
        'fragment in the genome to map nucleosome positions. The <strong>PCR index</strong> '
        'identifies the cell library. Index acquisition is unverified.</p>',
        sp.diagram(lib, S.SEQ_PRIMERS, caption="INFERRED — Final library with kit 1005709 adapter arms"),
        '<p class="caveat">The study adapter sequence remains unassigned. The diagram '
        'uses the kit 1005709 reference arms.</p>',
        '<h2>How the library is built</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "library", stop_steps=frozenset({"recover_dna"})),
            caption="From recovered MNase-protected DNA to the size-selected library"),
        '<p class="caveat">The drawing follows the published Barski ligation and '
        '160–300 bp selection. The GB3722 sample record cites Jin for library preparation, '
        'reports circular carrier DNA during recovery and selects 200–300 bp. '
        f'<a href="{SUPPLEMENT_URL}">Supplementary Methods</a> · '
        '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2906179">GB3722 sample record</a></p>',
        sequencing_details(graph.sequencing["submitted_library"], lib),
        '<details><summary>Digestion, recovery and full preparation</summary>',
        protocol_graph_panels(graph, cls="long"),
        '</details>',
        '<details><summary>Adapter and primer reference</summary>',
        '<p>The supplementary method cites '
        '<a href="https://doi.org/10.1016/j.cell.2007.05.009">Barski et al.</a> for Solexa '
        'ligation after dA tailing. GB3722 cites '
        '<a href="https://doi.org/10.1038/nature15740">Jin et al.</a>, whose Illumina '
        'library method refers to <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC3805781/">Hu et al.</a>, '
        'who name kit 1005709. The <a href="' + S.MULTIPLEX_GUIDE_URL +
        '">Illumina guide (Rev. D)</a> specifies two InPE primers and a separate index primer. '
        'The <a href="' + S.MULTIPLEX_OLIGO_URL + '">Illumina oligo table</a> gives the orders. '
        'Hu does not specify the guide revision. The study index remains unassigned.</p>',
        '<seq>',
        oligo("Kit 1005709 universal adapter, 3′ dT strand", S.adapter_bottom()),
        oligo("Kit 1005709 universal adapter, 5′-phosphorylated strand", S.adapter_top(), mods="/5Phos/"),
        oligo("PCR Primer InPE 1.0 reference", S.p5_primer()),
        oligo("PCR Primer InPE 2.0 reference", S.p7_preindex_primer()),
        oligo("PCR Primer Index 1–12 family reference", S.indexed_p7_primer()),
        '</seq>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<p><a href="01_scmnase-seq.html">Research notes</a></p>',
        '</details>',
        '</div>',
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
