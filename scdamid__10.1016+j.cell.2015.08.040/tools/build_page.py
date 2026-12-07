#!/usr/bin/env python3
"""Build the molecule-focused scDamID schematic."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import scdamid as D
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
    return PrimerBindingSection(
        terminal="sequencing_pool", title="Sequencing", heading="Primer binding",
        intro_html="The source reports a 51-base read and an N4 tail. In the reconstructed "
                   "read, N4 is followed by the DamID stub and the restored GATC before "
                   "genomic DNA. The inferred single-index shell shows compatible primer sites.",
    ).render(graph)


def render() -> str:
    graph = D.protocol_graph()
    return "\n".join([
        head("scDamID library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>scDamID &mdash; single-cell nuclear-lamina contact mapping</h1>',
        info('Defining source: <a href="https://doi.org/10.1016/j.cell.2015.08.040">'
             'Kind et al., <i>Cell</i> (2015)</a>.'),
        '<div class="caveat"><b>INFERRED.</b> The DamID adapter and preamplification primer '
        'use the cited Vogel et al. sequences as a reference. The Illumina arms and index '
        'width are conditional. The full study oligo diagram in Figure S1E and the indexing '
        'primers in Table S2 remain unresolved.</div>',
        sequencing(graph),
        '<h2>How the library is made</h2>',
        protocol_graph_panels(graph, cls="long", annotations=True,
                              collapse_precursors=True,
                              first_view=(("library", "dpni_fragments"),)),
        oligos(), '</div>',
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
