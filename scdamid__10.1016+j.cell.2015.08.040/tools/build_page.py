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
    return ("<details><summary>Conventional DamID oligos and adapter reference</summary>"
            "<p><info>INFERRED — the paper's own oligo figure (S1E) is unavailable. These "
            "are the conventional-DamID oligos it says it reuses (AdRt, AdRb and AdR_PCR, "
            "published with Vogel et al. 2007), plus the NNNN 5' tail the figure legend "
            "does state.</info></p><seq>"
            + oligo("DamID AdRt", [D.predecessor("", D.ADRT)])
            + oligo("DamID AdRb", [D.predecessor("", D.ADRB)])
            + oligo("pre-amplification primer pool", D.preamp_primer_stock())
            + "</seq>"
            + panel(D.damid_adaptor_scene().rows(), cls="small",
                    caption="INFERRED — AdRb pairs only the "
                            f"{pairs}-nt ligating end of AdRt, leaving a long 5' tail.")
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
            sp.ReadContent("Multiplexing index", "unassigned",
                           "Study indexes assign reads to their original wells.",
                           "Extract for demultiplexing"),
        ), "The article reports 51-base genomic reads and indexed sample multiplexing. "
           "The exact index sequence, width and run recipe remain unassigned."),
        sp.diagram(plan.library, genomic_primers,
                   "INFERRED — the representative strand has a source-stated N4 primer "
                   "tail followed by the candidate DamID stub and restored GATC before "
                   "genomic DNA. The outer arms and illustrated index are conditional."),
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
        'provides the contact for N4-tailed preamplification. Indexed adapter ligation '
        'and PCR produce the library. The adapter and preamplification model uses '
        'the cited conventional-DamID reference. Study Figure S1E and indexing Table S2 '
        'remain unresolved.</p>',
        protocol_graph_panels(graph, cls="long", annotations=True,
                              collapse_precursors=True,
                              first_view=(("preamp_product", "dam_marked_genome"),
                                          ("library", "da_tailed_product"))),
        '<details><summary>Conditional Illumina geometry and computed reads</summary>',
        PrimerBindingSection(
            terminal="sequencing_pool", title="Representative primer geometry",
            heading="Primer binding on the conditional shell",
            intro_html="The diagram and computed table are for the modeled single-index shell. "
                       "The illustrative index allocation and width remain unresolved for the study.",
        ).render(graph),
        '</details>',
        oligos(), '</div>',
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
