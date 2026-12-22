#!/usr/bin/env python3
"""Build the study-era BD Rhapsody single-cell library page."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import rhapsody as R
from chemdraw import panel, strand_row, workflow_from_protocol_graph, workflow_panel
from page import caveat, head, info
from protocol_views import SequencingReadout, SourceRead

OUT = HERE.parent / "bd-rhapsody.html"


def render():
    graph = R.protocol_graph()
    alpha = R.alpha_reference_graph()
    readout = SequencingReadout(
        "native_library", caption="Study-era hCS-FF BD Rhapsody library; INFERRED standard Illumina Read 1, Read 2, P5 and P7 sequence",
        reads=(
            SourceRead("Read 1", 101, "Three cell-label sections and the eight-base molecular index. Exact read positions remain open.",
                       "extract_then_include"),
            SourceRead("Read 2", 101, "Transcript-derived sequence used for alignment.", "include"),
        ),
    )
    return "\n".join((
        head("BD Rhapsody WTA library chemistry"),
        '<main class="wrap" data-protocol-complete="true" '
        'data-check-reaction-output-sequence="true"><h1>BD Rhapsody WTA</h1>',
        '<p>The historical organoid library starts from endogenous RNA captured in microwells by '
        'BD Rhapsody beads. This diagram follows the day-105 hCS-FF study preparation.</p>',
        caveat('<b>Inferred adapter sequence.</b> Neither Yoon et al. nor the CytoSeq precedent prints the bead '
               'primer site or the library adapters. Fan et al. (2015) label the bead region as Illumina '
               'sequencing primer 1 and use a TruSeq Read 2 flank, so the diagram shows standard TruSeq '
               'Read 1/Read 2 and P5/P7 sequence as inferred. The native PCR primer orders, the index '
               'position and whether a single random-priming PCR adds the outer arms remain open.'),
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        '<details><summary>December 2018 BD Alpha random-primer extension reference</summary>',
        '<p>The separate Alpha guide describes randomer extension and indexed PCR. The organoid '
        'study uses adapter ligation and universal amplification before random-priming PCR.</p>',
        workflow_panel(workflow_from_protocol_graph(alpha, "library"), cls="long", reference=True),
        panel([strand_row(R.final_library(), prefix="5′- ", suffix=" -3′")],
              caption="Incomplete Alpha reference library from a separate workflow."),
        '</details>',
        '<h2>Retained molecular route</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, "native_library"), cls="long"),
        readout.render(graph),
        '<p>The paired HiSeq 2500 runs for C-6.1 each report 202 bases per paired record '
        'on average, consistent with the reported 101 × 2 read lengths. The archive leaves '
        'index acquisition and clipping open. '
        '<a href="https://www.ebi.ac.uk/ena/browser/view/SRX3451528">ENA experiment SRX3451528</a></p>',
        info(R.NATIVE_DISCREPANCY),
        '<details><summary>Fan’s CytoSeq bead and targeted-library precedent</summary>',
        '<p>The early cultured-cell workflow captures poly(A) RNA on labelled beads '
        'and makes first-strand cDNA after pooling. Fan used on-bead targeted PCR, '
        'nested PCR and an adapter PCR, followed by paired 150-base MiSeq sequencing. '
        'The inventor disclosure shows that targeted route in Figure 55 and reports '
        'a related K562/Ramos experiment with a different array size and retained label count. '
        'Yoon uses ligation and universal amplification before random-priming PCR, '
        'and paired 101-base HiSeq sequencing. Fan’s Supplementary Fig. S1 draws the bead oligo as '
        'Illumina sequencing primer 1, cell label, molecular label and oligo(dT); SI Table 1 nested '
        'primers share the 5′ flank CAGACGTGTGCTCTTCCGATCT, the 3′ end of TruSeq Read 2. '
        'The bead’s printed bases, Yoon’s RT reagent, PCR primer orders and exact junctions remain open.</p>',
        '<p><a href="https://www.sciencemagazinedigital.org/sciencemagazine/06_february_2015?pg=62">'
        'Fan et al., bead synthesis</a> · '
        '<a href="https://www.sciencemagazinedigital.org/sciencemagazine/06_february_2015?pg=63">'
        'Fan et al., cDNA synthesis and sequencing</a> · '
        '<a href="https://patents.google.com/patent/US9637799/en">CytoSeq inventor disclosure</a></p>',
        '</details>',
        '<p class="research-notes"><a href="01_bd-rhapsody.html">Research notes</a></p></main>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT} ({OUT.stat().st_size:,} bytes)")
