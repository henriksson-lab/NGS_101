#!/usr/bin/env python3
"""Build the diagram-centric CH-ATAC-seq page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import ch_atac as C
import seqprimers as sp
from chemdraw import oligo, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_views import SequencingReadout, SourceRead

OUT = HERE.parent / "ch-atac-seq.html"


def render() -> str:
    graph = C.protocol_graph()
    linear = graph.materials["cleaned_linear_library"].state
    oligos = "\n".join([
        oligo("Indexed Tn5 transfer strand", C.indexed_tn5_transfer()),
        oligo("Tn5 Primer C", C.primer_c()),
        oligo("HY head", C.hy_head()),
        oligo("Barcoded HY oligo", C.barcoded_hy()),
    ])
    compare_r1_prefix, standard_r2_lands = C.compare_standard_mgi(graph.materials["mgi_circle"].state)
    if compare_r1_prefix != C.nx.READ1_PRIMER or standard_r2_lands:
        raise ValueError("The published MGI comparator no longer differs from the native candidate entries")
    cycles = "".join(f"<tr><td>{interval}</td><td>{label}</td></tr>"
                     for interval, label in C.read1_layout())
    cycle_table = (
        '<h3>Conditional Read 1 cycle map</h3>'
        '<p>The barcode-first model aligns the two source dark windows with the SMART handle and '
        'the mosaic end. These cycle numbers describe the instrument schedule before any trimming.</p>'
        '<table><thead><tr><th>Instrument cycles</th><th>Molecular interval</th></tr></thead>'
        f'<tbody>{cycles}</tbody></table>'
        '<details><summary>Why the standard MGI primers do not place the native reads</summary>'
        f'<p>The January 2021 standard Read 1 primer matches across the inferred circle seam and enters '
        f's5 plus mosaic end {len(compare_r1_prefix)} bases before HY. The reported dark windows instead fit '
        'the barcode-first register. The standard Read 2 primer lacks a full match on either '
        f'orientation. The study names custom TM primers. <a href="{C.STANDARD_MGI_PRIMER_SHEET}#page=5">'
        'Published MGI platform primer orders</a>.</p></details>'
    )
    return "\n".join([
        head("CH-ATAC-seq library chemistry"), '<main class="wrap" data-protocol-complete="true">',
        '<h1>CH-ATAC-seq</h1>',
        info('Defining source: <a href="https://doi.org/10.1016/j.devcel.2024.01.015">Zhang et al., <i>Developmental Cell</i> (2024)</a>.'),
        '<p class="research-notes"><a href="01_ch-atac-seq.html">Research notes</a></p>',
        '<h2>From the indexed Tn5 end to the sequencing nanoball</h2>',
        '<p>The molecular route shows one possible barcode combination from the published '
        'orders. The mouse NIH/3T3 benchmark used a reduced repertoire in its mixed-cell '
        'preparations. Indexed Tn5 introduces the first barcode and a SMART capture handle. '
        'A complementary HY duplex adds the second barcode. End preparation '
        'and indexed PCR produce the linear library. The pooled PCR products '
        'are purified and quantified before circularization. The resulting DNA nanoballs '
        'are supplied to DNBSEQ-T7.</p>',
        info('Published discrepancy &mdash; number of PCR indices: the Results (p. 795) say the third round uses &ldquo;384 indexed P7 adapters&rdquo;, but Supplementary Table 1 prints a sheet named &ldquo;96 MGI P7 indexed primers&rdquo; with 96 sequences, and the STAR Methods split nuclei into &ldquo;one or more 96-well plates&rdquo;. The model draws the 96 printed primers. How 384 PCR indices would be made from them is not stated.'),
        workflow_panel(workflow_from_protocol_graph(
            graph, "loaded_dnb_library", stop_steps={"tn5_split"},
        ), caption="Indexed tagmentation well to a candidate DNA nanoball interval"),
        '<details><summary>Complete molecular graph and the other well trajectories</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Index repertoires and nuclei loading across variants</summary>',
        info('Tn5 barcode (384 wells: four 96-well plates) &rarr; hybridization barcode (768 wells: eight 96-well plates) &rarr; indexed PCR (one or more 96-well plates). Pools are split again between rounds.'),
        info('Published discrepancy &mdash; nuclei per PCR well: the Results (p. 795) collect &ldquo;3,000&ndash;6,000 nuclei for each well&rdquo; after the PNK reaction, while the STAR Methods (p. e4) load &ldquo;3,000-10,000 nuclei&rdquo; per well. Cell loading is not part of the molecular model, so neither value changes the drawn chemistry; which range applies to which experiment is not stated.'),
        info('The fresh and fixed NIH/3T3 benchmark mixtures used 96 Tn5, 384 HY and 32 PCR '
             'indices. The displayed example uses orders from the published workbook. The '
             'barcode members used in the mouse benchmark wells remain open.'),
        '</details>',
        '<details><summary>Earlier Illumina ATAC benchmark</summary>',
        '<p>The Zhejiang University patent describes an earlier analytical ATAC library '
        'with the same mosaic-end and Tn5 Primer C orders. Example 5 uses Illumina '
        'library arms and HiSeq X Ten paired-end sequencing. The DNB conversion and custom '
        'TM contacts belong to the separate published CH-ATAC workflow. '
        '<a href="https://patentimages.storage.googleapis.com/9f/22/a3/1c3f7b9dd64956/CN114107459A.pdf">'
        'CN114107459A, Examples 4–5</a>.</p></details>',
        '<details><summary>Full oligo orders and conditional end-composition views</summary>',
        '<h2>Key oligos</h2>',
        info('Supplementary Table 1 writes the indexed Tn5 oligo as <code>A*AGCAGTGG&hellip;</code> with <code>*:Phosphorthioate</code>: the <code>*</code> marks a phosphorothioate <i>bond</i> between the first two bases, so the oligo is 52 bases beginning with the 23-nt SMART handle. The table also marks the PCR P5 primer and the Tn5 ME oligo 5′-phosphorylated. Bonds and 5′ groups are not drawn as bases.'),
        '<seq>', oligos, '</seq>',
        info('INFERRED — intermediate end-composition references below are computed from the source oligos and reported reactions. The full occupied Tn5 gap/ligation trajectory and the actual MGI splint and loaded primers remain open.'),
        workflow_panel(C.walkthrough(), reference=True),
        panel(C.library_pcr_reference().rows(),caption='INFERRED — source PCR feet and5′overhangs checked on the conditional pre-PCR reference.'),
        '<h3>(1) Tagment with indexed-handle and Primer-C transposomes</h3>',
        info('Productive fragments receive the SMART handle and Tn5 barcode at one end, and s7 from Primer C at the other.'),
        '<h3>(2) Hybridize the second barcode</h3>',
        info('A pre-annealed HY duplex uses its SMART-handle overhang to capture the indexed Tn5 end. The HY head supplies s5. Supplementary Table 1 lists <code>Block_tail_primer_oligo</code> (the bare 23-nt SMART handle) to &ldquo;block free annealing hybridization primers&rdquo;; the STAR Methods hybridize at 37 &deg;C for 90 min and then block in each well (30 min, 37 &deg;C) before pooling.'),
        '<h3>(3) Fill, amplify and add MGI ends</h3>',
        info('The STAR Methods treat the pooled nuclei with T4 polynucleotide kinase and ATP (37 &deg;C, 30 min), re-split them into the final wells, and add a gap-fill mix of T4 DNA polymerase, dNTP and Ampligase DNA ligase (37 &deg;C, 60 min). Proteinase K/SDS lysis (55 &deg;C, 15 min) and a Tween quench follow, then KAPA HiFi PCR in the same well: 72 &deg;C 5 min, 98 &deg;C 3 min, 12 cycles of 98/65/72 &deg;C. Which gaps and nicks the ligase seals is worked out from the oligo layout; the paper does not draw the junctions.'),
        '</details>',
        '<details><summary>Compatible Nextera primer placement on the linear reference</summary>',
        sp.section(linear, C.SEQ_PRIMERS, heading="Computed contacts on the linear PCR reference",
                   intro="Nextera comparison sites on the cleaned linear PCR product.",
                   required_roles=(), show_read_content=False),
        '</details>',
        SequencingReadout(
            "loaded_dnb_library",
            caption="INFERRED — complementary repeat interval crossing the proposed P5-strand circle closure",
            note="The drawing shows an internal DNB repeat interval. The PCR index is encoded "
                 "as ten bases. The exact custom primer contacts and the index acquisition remain open.",
            reads=(
                SourceRead("Read 1", 100, "HY and Tn5 barcodes plus genomic DNA. Candidate barcode cycles are 1–10 and 34–43.",
                           "extract_then_include"),
                SourceRead("Read 2", 100, "Modeled opposite genomic fragment end", "include"),
            ),
            after_html=cycle_table + (
                '<p>The general CH-ATAC methods describe two FASTQ outputs. One carries '
                'the Tn5 and HY barcodes at specific positions, and the other carries complete '
                'DNA reads. Adapter trimming follows acquisition. The FASTQ description leaves '
                'the native index-read schedule and exact custom primer sites open.</p>'
                '<p>The author archive lists processed mouse 3T3 fragment intervals for the '
                'fresh and fixed benchmark. The processed intervals provide genomic fragment '
                f'coordinates. <a href="{C.MOUSE_BENCHMARK_DATA}">Mouse benchmark '
                'file inventory</a></p>'
            ),
        ).render(graph),
        '</main>',
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
