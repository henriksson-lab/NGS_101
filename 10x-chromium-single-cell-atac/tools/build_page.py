#!/usr/bin/env python3
"""Build the 10x Chromium Single Cell ATAC v1 chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import chromium_atac as C
import nextera as nx
import seqprimers as sp
from chemdraw import annotation_rows, oligo, panel, protocol_graph_panels
from page import head, info

OUT = HERE.parent / "10x-chromium-single-cell-atac.html"


def oligos() -> str:
    rows = [
        oligo("Read 1N transposon top", [C.seg("s5", nx.S5, "s5"), C.seg("ME", nx.ME, "me")]),
        oligo("Read 2N transposon top", [C.seg("s7", nx.S7, "s7"), C.seg("ME", nx.ME, "me")]),
        oligo("Gel-bead oligo PN-2000132", C.bead_oligo(), five="bead-|-5'-"),
        oligo("SI-PCR Primer B PN-2000128", [C.seg("partial P5", C.SI_PCR_PRIMER_B, "p5")]),
        oligo("i7 Sample Index Plate N, Set A primer PN-3000262", C.i7_primer_segments()),
    ]
    return "<h2>Key oligos</h2><seq>" + "".join(rows) + "</seq>"


def construction() -> str:
    lib = C.final_library()
    return f'''<h2>Library construction</h2>
<h3>(1) Tagment accessible chromatin in intact nuclei</h3>
{panel(C.transposed_scene().rows(), cls="small",
       caption="Bulk Nextera transposition creates s5/s7 fragments with the characteristic two 9-nt gaps.")}
<h3>(2) Partition nuclei with dissolving barcoded gel beads</h3>
{panel(C.gap_filled_duplex().rows(), cls="small",
       caption="INFERRED — the recovered GEMs move to the incubation strip and begin with a 72 °C hold; CG000168 does not state its purpose, and gap fill-in by the Barcoding Enzyme is the model's interpretation.")}
{panel(C.capture_scene().rows(), cls="small",
       caption="The bead oligo's 3' s5 end primes linearly from s5' and attaches P5 plus the 16-nt cell barcode.")}
<h3>(3) Sample-index PCR completes the s7 end</h3>
{panel([*C.final_scene().rows(), *annotation_rows(lib)], cls="small",
       caption="Final dual-index Nextera library: cell barcode in the i5 position and an 8-nt sample index in i7 (each Set A well is a mix of four index words, so the index is shown as a placeholder).")}'''


def sequencing(graph) -> str:
    plan, = graph.sequencing.values()
    return sp.section(
        plan.library, plan.primers, heading="Sequencing",
        intro=("Read 1 and Read 2 cover accessible genomic DNA. Index 1 carries the "
               "sample index and Index 2 carries the 10x cell barcode. " + plan.limitation),
        required_roles=plan.required_roles, show_read_content=False,
        read_length_basis=plan.read_length_basis)


def render() -> str:
    graph = C.protocol_graph()
    plan, = graph.sequencing.values()
    return "\n".join([head("10x Chromium Single Cell ATAC chemistry"), '<main class="wrap" data-protocol-complete="true">',
        '<h1>10x Chromium Single Cell ATAC v1</h1>',
        info('Authoritative source: 10x Genomics <a href="https://www.10xgenomics.com/support/single-cell-atac/documentation/steps/library-prep/chromium-single-cell-atac-reagent-kits-user-guide-v-1-chemistry">CG000168 Rev A user guide</a>.'),
        '<p><a href="01_10x-scatac.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Both 50-base mates read accessible genomic DNA from opposite ends '
        'of a tagmented fragment. Index 1 identifies the sample and Index 2 '
        'carries the 16-base gel-bead barcode that identifies the nucleus. '
        'The instrument’s i5 workflow determines the reported barcode orientation.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              plan.acquired_roles, read_length_basis=plan.read_length_basis),
        panel([*C.final_scene().rows(), *annotation_rows(plan.library)], cls="long",
              caption="Standalone v1 Nextera library. The Set A well supplies a mixture "
                      "of four 8-base i7 sample-index words."),
        info(plan.limitation),
        '<h2>From accessible chromatin to a cell-barcoded library</h2>',
        '<p>Tagmentation precedes partitioning. Inside the GEM, a gel-bead '
        'primer creates a copy carrying P5 and the cell barcode. After recovery, '
        'sample-index PCR completes the opposite end and double-sided selection '
        'determines which fragment sizes enter the library.</p>',
        info('Inferred step: the purpose of the first 72 °C, 5 min GEM step (gap fill-in) and the '
             'mechanism releasing Tn5 inside GEMs are not stated in CG000168. Same-adaptor '
             '(s5/s5, s7/s7) tagmentation products are drawn as candidate classes with an '
             'unassigned physical fate.'),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tagged", "nuclei"), ("occupied", "tagged"),
            ("barcoded", "transferred_gems"),
            ("index_pcr_product", "spri_cleanup_retained"),
            ("selected_library", "index_pcr_product"),
        )),
        '<details><summary>Oligo orders, supporting reactions and primer sites</summary>',
        oligos(), construction(), sequencing(graph), '</details></main>'])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
