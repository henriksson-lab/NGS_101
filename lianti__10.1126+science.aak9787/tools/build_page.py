#!/usr/bin/env python3
"""Build the diagram-centric LIANTI chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import lianti as L
import seqprimers as sp
from chemdraw import (Scene, annotation_rows, oligo, panel,
                      protocol_graph_panels, strand_row)
from page import head, info

OUT = HERE.parent / "lianti.html"


def oligos() -> str:
    rows = [
        oligo("LIANTI hairpin transposon", L.transposon_segments()),
        oligo("Second-strand primer", L.second_strand_primer_segments()),
    ]
    return ("<h2>Key oligos</h2>"
            "<p><info>INFERRED throughout. The inspected main article does not specify complete oligos. The mosaic ends are "
            "the canonical Tn5 ME, the promoter the canonical T7 class III promoter, the "
            "spacer between them an unverified placeholder of unknown length, and the UMI "
            "width a drawing choice. The complete library adaptor oligos remain unresolved.</info></p>"
            f"<seq>{''.join(rows)}</seq>")


def hairpin() -> str:
    return L.TRANSPOSON_TOPOLOGY.folded_panel(
        "INFERRED — the paper establishes a 19-bp double-stranded transposase binding "
        "site closed by a single-stranded T7-promoter loop (Fig. 1B), and the drawing "
        "fills that with the canonical mosaic end and T7 promoter. The spacer inside the "
        "loop is a placeholder: neither its bases nor its length is published, so the "
        "loop's drawn extent is not a measurement.")


def tagment_and_fill() -> str:
    lib = L.gap_filled_fragment()
    sc = Scene.duplex(list(lib))
    sc.mark("top", "T7 promoter", "T7 promoter →")
    sc.mark("top", "T7 promoter, opposite", "← opposite T7 promoter")
    return f"""<h3>(1) Load Tn5 with the hairpin transposon</h3>
{hairpin()}
<h3>(2) Tagment single-cell genomic DNA, then fill the 9-nt gaps</h3>
{panel([*sc.rows(), *annotation_rows(lib)], cls="small",
       caption="INFERRED — representative filled fragment. Gap fill makes a double-stranded "
               "T7 promoter at each end; the defining paper establishes the two inward-facing "
               "promoters, and every base shown is inferred or a placeholder.")}"""


def ivt() -> str:
    return f"""<h3>(3) Amplify linearly by T7 in-vitro transcription</h3>
{panel(L.ivt_view(L.gap_filled_fragment()).rows(), cls="small",
       caption="INFERRED — the freely released RNA begins at the illustrated promoter’s "
               "start and uses U. It is aligned with the copied DNA interval. The paired DNA "
               "remains in the reaction, and the opposite promoter can produce its own RNA.")}"""


def self_primed_rt() -> str:
    amp = L.umi_amplicon()
    return f"""<h3>(4) Self-prime reverse transcription from the RNA 3' end</h3>
{L.transcript_topology().folded_panel(
    "INFERRED — nucleotide-resolved reconstruction of the self-priming described by "
    "the paper. The RNA 3′ mosaic end folds onto its complementary internal copy; "
    "N denotes the unverified genomic sequence. The 5′ RNA body remains a straight "
    "tail, and the unpaired promoter/spacer interval is the flexible turn.")}
<h3>(5) Remove RNA and synthesize the second strand with the UMI primer</h3>
{panel(Scene.duplex(list(amp)).rows(), cls="small",
       caption="INFERRED — LIANTI amplicon orientation. The paper establishes that the "
               "second-strand primer carries a unique molecular barcode; its width and "
               "bases are not verified from the available main article.")}"""


def final_library() -> str:
    lib = L.final_library()
    drawing = panel([*Scene.duplex(list(lib)).rows(), *annotation_rows(lib)], cls="small",
                    caption="INFERRED throughout — one of two ligation orientations, drawn "
                            "with canonical single-index Illumina arms because the paper "
                            "names no library-prep kit, adapter or primer. The i7 width is a "
                            "placeholder.")
    return f"""<h3>(6) End repair, dA-tail, ligate an indexed Illumina adapter and PCR</h3>
{drawing}
<p><info>The opposite ligation orientation places the UMI-bearing LIANTI end next to P7.
Read&nbsp;1 or Read&nbsp;2 therefore encounters either genomic sequence immediately or
8-nt UMI + GGG + 19-nt mosaic end before the genome.</info></p>"""


def render() -> str:
    graph = L.protocol_graph()
    library = graph.materials["library"].state
    reads = (
        sp.read_spec("Read 1", "unassigned", "LIANTI-derived DNA from one library end", "include"),
        sp.read_spec("Read 2", "unassigned", "LIANTI-derived DNA from the opposite end", "include"),
    )
    return "\n".join([
        head("LIANTI library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>LIANTI &mdash; linear whole-genome amplification by T7 transcription</h1>',
        info('Defining source: <a href="https://doi.org/10.1126/science.aak9787">Chen et al., '
             '<i>Science</i> (2017)</a>.'),
        '<p class="research-notes"><a href="01_lianti.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(reads, f'The <a href="{L.BJ_EXAMPLE_URL}">inventors’ BJ-cell example</a> '
                           "reports paired HiSeq 2500 sequencing of a NEBNext Ultra library. "
                           "Cycle counts, index acquisition and native primer contacts remain unassigned."),
        panel([*Scene.duplex(list(library)).rows(), *annotation_rows(library)],
              caption="Conditional TruSeq duplex showing one possible orientation. "
                      "The molecular identifier is at one LIANTI-derived end. "
                      "Its width and assignment to a specific mate remain open."),
        '<h2>From the gap-filled T7 promoter to the sequenced library</h2>',
        info("Gap filling completes the promoter on the tagged fragment. T7 transcription "
             "produces RNA copies. The RNA folds to prime its own reverse transcription, "
             "and second-strand synthesis introduces the molecular identifier."),
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("rna_transcript", "tagmented_genome"),
                                          ("self_primed_cdna", "rna_transcript"),
                                          ("umi_amplicon", "cleaned_cdna"),
                                          ("adapter_ligated", "da_tailed"),
                                          ("amplified_library", "pcr_input"))),
        '<details><summary>Oligo models, compatible primer placement and source scope</summary>',
        info(f'The main article and Figure 1C establish the route to library-ready DNA. '
             f'The published Supplementary Materials remain unverified. The '
             f'<a href="{L.NEB_GUIDE_URL}">NEB E7370 v9.1 guide</a> supports the conditional '
             f'adapter junction. The historical revision and processing remain open.'),
        oligos(), sp.diagram(L.final_library(), L.SEQ_PRIMERS), '</details>',
        '</div>'
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
