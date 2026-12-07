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
            "<p><info>INFERRED throughout. The paper prints no oligo: the mosaic ends are "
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
    plan, = graph.sequencing.values()
    return "\n".join([
        head("LIANTI library chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>LIANTI &mdash; linear whole-genome amplification by T7 transcription</h1>',
        info('Defining source: <a href="https://doi.org/10.1126/science.aak9787">Chen et al., '
             '<i>Science</i> (2017)</a>.'),
        '<div class="caveat"><b>Bounded primary-source scope.</b> Original main article50 and Figure1C establish Tn5 tagging, promoter-loop gap fill, IVT, self-primed RT, RNase digestion and barcoded second-strand synthesis. The original SOM has not been inspected in this capped pass. Exact oligos and UMI/index widths remain open. The inventors’ BJ example names NEBNext Ultra. Its library-prep panel infers a 3′ dT adaptor and sealed junction from the available E7370 guide. The exact historical revision and processing remain open. The dotted TruSeq reference illustrates a possible endpoint. Digested RNA is not assigned complete physical removal.</div>',
        info(f'<a href="{L.BJ_EXAMPLE_URL}">Inventors’ BJ-cell example</a>; '
             f'<a href="{L.NEB_GUIDE_URL}">NEB E7370 v9.1 guide</a> (kit-family reference).'),
        '<h2>Read layout</h2>',
        info("The BJ example reports paired HiSeq 2500 sequencing. The compatible "
             "reference places the molecular identifier at one LIANTI-derived end; "
             "the experiment's primer assignments and identifier widths remain open."),
        sp.read_content_table(L.final_library(), L.SEQ_PRIMERS,
                              acquisition_unspecified=plan.acquisition_unspecified),
        '<h2>From the gap-filled T7 promoter to the sequenced library</h2>',
        info("The promoter in the opening duplex comes from the earlier Tn5 hairpin "
             "transfer and gap fill, shown in the full preparation. The later "
             "barcoded second-strand reaction introduces the molecular identifier."),
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("library", "gap_filled"),)),
        '<details><summary>Oligo orders and compatible sequencing-primer placement</summary>',
        oligos(), sp.diagram(L.final_library(), L.SEQ_PRIMERS), '</details>',
        '</div>'
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
