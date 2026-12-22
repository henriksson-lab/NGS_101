#!/usr/bin/env python3
"""Build the molecule-focused scDamID schematic."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import scdamid as D
import seqprimers as sp
from protocol_views import PrimerBindingSection
from chemdraw import oligo, panel, protocol_graph_panels
from page import head, info

OUT = HERE.parent / "scdamid.html"


def oligos() -> str:
    pairs = len(D.ADRB)
    return ("<details><summary>Printed scDamID oligos and the inferred Y adapter</summary>"
            "<p>AdRt, AdRb and the pre-amplification primer are drawn in the published Figure S1E "
            "and printed in the Supplemental Experimental Procedures (the adaptor is the "
            "double-stranded DamID adapter of Vogel et al. 2007). The P5 primer and Table S2 "
            f"indexing primers ({D.TABLE_S2_N} members, index 1 shown) are printed in the "
            "Supplemental Experimental Procedures. <inf>The Illumina Y-shaped adapter is named "
            "but not printed; its TruSeq-type arms are inferred from the printed primer 3′ ends.</inf>"
            "</p><seq>"
            + oligo("DamID AdRt", [D.study("", D.ADRT)])
            + oligo("DamID AdRb", [D.study("", D.ADRB)])
            + oligo("pre-amplification primer", D.preamp_primer_stock())
            + oligo("Illumina P5 primer (as printed)", [D.study("", D.P5_PRIMER_WRITTEN)])
            + oligo("Table S2 indexing primer 1", [D.study("", D.INDEX_PRIMER_1_WRITTEN)])
            + oligo("INFERRED Y-adapter Read 1 strand", [D.seg("", D.Y_READ1_STRAND, inferred=True)])
            + oligo("INFERRED Y-adapter Read 2 strand (5′ phosphate)",
                    [D.seg("", D.Y_READ2_STRAND, inferred=True)])
            + "</seq>"
            + panel(D.damid_adaptor_scene().rows(), cls="small",
                    caption="AdRb pairs only the "
                            f"{pairs}-nt ligating end of AdRt, leaving a long 5' tail.")
            + panel(D.y_adapter_scene().rows(), cls="small",
                    caption="INFERRED — TruSeq-type Y adapter: a 12-base paired stem, the 3′ dT "
                            "and two unpaired arms.")
            + "</details>")


def sequencing(graph) -> str:
    plan = graph.sequencing["sequencing_pool"]
    genomic_primers = tuple(primer for primer in plan.primers if primer.role == "Read 1")
    return "\n".join((
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        sp.read_spec_table((
            sp.read_spec("Read 1", plan.read_lengths["Read 1"],
                         "The study filters the adaptor prefix and maps genomic GATC-flanked reads.",
                         "include"),
            sp.ReadContent("Multiplexing index", "8 (Table S2)",
                           "The Table S2 index assigns reads to their original wells.",
                           "Extract for demultiplexing"),
        ), "The supplement reports 51-base reads and 8-base Table S2 indexes; index-read "
           "cycles are not stated."),
        sp.diagram(plan.library, genomic_primers,
                   "Read 1 starts with the 4 random primer bases, then 15 adaptor bases and "
                   "the restored GATC before genomic DNA. P5 and the indexed P7 end are the "
                   "printed primers (index 1 of 53 shown). <inf>INFERRED — the TruSeq-type "
                   "Y-adapter arms between them.</inf>"),
        '</section>',
    ))


def render() -> str:
    graph = D.protocol_graph()
    return "\n".join([
        head("scDamID library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>scDamID &mdash; single-cell nuclear-lamina contact mapping</h1>',
        info('Defining source: <a href="https://doi.org/10.1016/j.cell.2015.08.040">'
             'Kind et al., <i>Cell</i> (2015)</a>.'),
        '<p>Sequenced GATC-flanked fragments report the distribution of nuclear-lamina '
        'contacts recorded on DNA from an individual cell.</p>',
        sequencing(graph),
        '<h2>Retained molecular route</h2>',
        '<p>DpnI cleavage selects methylated GATC fragments. The ligated DamID adapter '
        'provides the contact for N4-tailed preamplification. The amplicon is blunted, '
        'dA-tailed and ligated to an Illumina Y adapter, and PCR with the printed P5 and '
        'Table S2 indexing primers produces the library.</p>',
        info('<inf>INFERRED — the Y-adapter arms: the supplement names an Illumina Y-shaped '
             'adapter without printing it, so its TruSeq-type arms are inferred from the '
             'printed primer 3′ ends.</inf> The printed P5 primer lacks the first A of '
             'Illumina’s P5 sequence; it is drawn as printed (see the discrepancy note).'),
        protocol_graph_panels(graph, cls="long", annotations=True,
                              collapse_precursors=True,
                              first_view=(("preamp_product", "dam_marked_genome"),
                                          ("library", "da_tailed_product"))),
        '<details><summary>Primer sites and computed reads</summary>',
        PrimerBindingSection(
            terminal="sequencing_pool", title="Primer geometry",
            heading="Sequencing-primer binding",
            intro_html="Computed on the modeled library with Table S2 index 1.",
        ).render(graph),
        '</details>',
        oligos(), '</div>',
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
