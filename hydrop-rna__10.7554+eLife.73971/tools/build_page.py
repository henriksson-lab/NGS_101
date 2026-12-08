#!/usr/bin/env python3
"""Build the diagram-centric HyDrop-RNA chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import hydrop_rna as H
import seqprimers as sp
from chemdraw import duplex_rows, oligo, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "hydrop-rna.html"


def oligos() -> str:
    rows = [
        oligo("Final split-pool-barcoded RNA bead oligo", list(H.bead_oligo()),
              mods="/5Acryd//iThioMC6-D/"),
        oligo("Template-switching oligo", H.tso_oligo()),
        oligo("TSO-P cDNA-PCR primer", [H.seg("SMART handle", H.TSO_P, "tso")]),
        oligo("HYi5_TruSeq library-PCR primer", H.hyi5_primer()),
        oligo("HYi7 library-PCR primer", H.hyi7_primer(),
              mods="last two bonds are phosphorothioate"),
    ]
    return "<seq>" + "".join(rows) + "</seq>"


def construction(graph) -> str:
    return ('<h2>How the transcript acquires its bead barcode and sample indexes</h2>\n'
            + info("The released bead primer writes the cell barcode and UMI into first-strand "
                   "cDNA. Template switching adds the distal SMART handle for cDNA amplification. "
                   "End preparation and hairpin ligation supply the transcript-side adapter. "
                   "The HYi5 and HYi7 primers add the sample indexes and favor the bead-end fragment.")
            + protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                                    first_view=(("switched_cdna", "released_capture"),
                                                ("amplified_cdna", "cleaned_cdna"),
                                                ("prepared_fragments", "amplified_cdna"),
                                                ("hairpin_ligated", "prepared_eluate"),
                                                ("amplified_library", "library_pcr_mix"))))


def sequencing(graph) -> str:
    plan = graph.sequencing['loaded_library']
    return "\n".join([
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        info('Read 1 contains 50 bases of cDNA. Both sample indexes use ten cycles. '
             'The custom Read 2 primer reads three 10-base cell-barcode blocks separated '
             'by two 10-base linkers, then the 8-base UMI. Index 1 also uses a custom primer.'),
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              read_uses=plan.read_uses, acquired_roles=plan.acquired_roles),
        panel(duplex_rows(plan.library, label="library"),
              caption="Expected bead-end duplex with representative sample indexes"),
        '<p>The supplementary reaction drawing shows a 10-base UMI. '
        'The ordered bead oligos and the 58-cycle read support the 8-base UMI shown here. '
        'The native hairpin-opening step and initiating PCR contacts remain unresolved.</p>',
    ])


def main() -> None:
    graph = H.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    page = assemble_page(graph, (
        head("HyDrop-RNA library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>HyDrop-RNA &mdash; droplet single-cell RNA sequencing</h1>',
        info('Defining source: <a href="https://doi.org/10.7554/eLife.73971">De Rop et al., <i>eLife</i> (2022)</a>.'),
        '<p class="research-notes"><a href="01_hydrop-rna.html">Research notes</a></p>',
        sequencing(graph), construction(graph),
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Oligo orders, sequencing-primer placement and source details</summary>',
        oligos(), sp.diagram(plan.library, plan.primers),
        info('The defining article Figure 7 heading says HyDrop-ATAC. Its caption body and section '
             'describe RNA, with poly(dT) priming and template switching. The later author protocol '
             'HyDrop-RNA v1.0 version 5 section 7.7 describes Qubit and Bioanalyzer QC. '
             'The study-specific allocations and measurements remain unknown.'),
        '</details></div>',
    ), collapse_detail_views=True)
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
