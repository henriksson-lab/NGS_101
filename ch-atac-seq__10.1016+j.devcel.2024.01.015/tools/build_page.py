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
from chemdraw import Scene, annotation_rows, oligo, panel, protocol_graph_panels, workflow_panel
from page import head, info

OUT = HERE.parent / "ch-atac-seq.html"


def render() -> str:
    graph = C.protocol_graph()
    plan = graph.sequencing["dnb_library"]
    lib = plan.library
    duplex = Scene.duplex(list(lib), label="library")
    oligos = "\n".join([
        oligo("Indexed Tn5 transfer strand", C.indexed_tn5_transfer()),
        oligo("Tn5 Primer C", C.primer_c()),
        oligo("HY head", C.hy_head()),
        oligo("Barcoded HY oligo", C.barcoded_hy()),
    ])
    return "\n".join([
        head("CH-ATAC-seq library chemistry"), '<main class="wrap" data-protocol-complete="true">',
        '<h1>CH-ATAC-seq</h1>',
        info('Defining source: <a href="https://doi.org/10.1016/j.devcel.2024.01.015">Zhang et al., <i>Developmental Cell</i> (2024)</a>.'),
        '<p class="research-notes"><a href="01_ch-atac-seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table((
            sp.read_spec("Read 1", 100, "HY barcode at 1–10 and Tn5 barcode at 34–43, then genomic DNA", "extract_then_include"),
            sp.read_spec("Read 2", 100, "Opposite genomic fragment end", "include"),
        )),
        '<p>The DNBSEQ-T7 recipe specifies dark cycles 11–33 and 44–62 of Read 1. '
        'The HY and Tn5 barcodes record the hybridization and tagmentation wells. '
        'Read 2 enters from the opposite genomic end. The PCR index is ten bases '
        'in the library. Its acquisition and the exact custom TM sequencing primers remain open.</p>',
        panel([*duplex.rows(), *annotation_rows(lib)], cls="long",
              caption="INFERRED — representative linear library before MGI circularization. "
                      "The illustrated HY–Tn5 junction uses the 23-base SMART handle shared "
                      "by the printed oligos. Native circle and nanoball geometry remain open."),
        '<h2>From the indexed Tn5 end to the sequencing nanoball</h2>',
        '<p>Indexed Tn5 introduces the first barcode and a SMART capture handle. '
        'A complementary HY duplex adds the second barcode. End preparation '
        'and indexed PCR produce the linear library. The pooled PCR products '
        'are purified, circularized and converted to DNA nanoballs.</p>',
        info('Published discrepancy &mdash; number of PCR indices: the Results (p. 795) say the third round uses &ldquo;384 indexed P7 adapters&rdquo;, but Supplementary Table 1 prints a sheet named &ldquo;96 MGI P7 indexed primers&rdquo; with 96 sequences, and the STAR Methods split nuclei into &ldquo;one or more 96-well plates&rdquo;. The model draws the 96 printed primers. How 384 PCR indices would be made from them is not stated.'),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tagged_a", "tn5_well_a"),
            ("hy_captured_a", "hy_well_a"),
            ("pnk_pool", "hy_pool"),
            ("hy_filled_a", "pcr_well_a"),
            ("library_a", "quenched_a"),
            ("dnb_library", "cleaned_linear_library"),
        )),
        '<details><summary>Index repertoires and nuclei loading across variants</summary>',
        info('Tn5 barcode (384 wells: four 96-well plates) &rarr; hybridization barcode (768 wells: eight 96-well plates) &rarr; indexed PCR (one or more 96-well plates). Pools are split again between rounds.'),
        info('Published discrepancy &mdash; nuclei per PCR well: the Results (p. 795) collect &ldquo;3,000&ndash;6,000 nuclei for each well&rdquo; after the PNK reaction, while the STAR Methods (p. e4) load &ldquo;3,000-10,000 nuclei&rdquo; per well. Cell loading is not part of the molecular model, so neither value changes the drawn chemistry; which range applies to which experiment is not stated.'),
        info('Reduced-index variant (not drawn): for the fresh/fixed human&ndash;mouse cell-line mixtures the STAR Methods state that only 96 Tn5, 384 hybridization and 32 PCR indices were used. The workflow below shows the full 384 &times; 768 &times; 96-primer design.'),
        '</details>',
        '<details><summary>Full oligo orders and conditional end-composition views</summary>',
        '<h2>Key oligos</h2>',
        info('Supplementary Table 1 writes the indexed Tn5 oligo as <code>A*AGCAGTGG&hellip;</code> with <code>*:Phosphorthioate</code>: the <code>*</code> marks a phosphorothioate <i>bond</i> between the first two bases, so the oligo is 52 bases beginning with the 23-nt SMART handle. The table also marks the PCR P5 primer and the Tn5 ME oligo 5′-phosphorylated. Bonds and 5′ groups are not drawn as bases.'),
        '<seq>', oligos, '</seq>',
        info('INFERRED — intermediate end-composition references below are computed from the source oligos and reported reactions. The full occupied Tn5 gap/ligation trajectory and MGI circularization/DNB products remain unassembled; primer-compatible ends do not establish those reactions.'),
        workflow_panel(C.walkthrough(), reference=True),
        panel(C.library_pcr_reference().rows(),caption='INFERRED — source PCR feet and5′overhangs checked on the conditional pre-PCR reference.'),
        '<h2>Molecular details</h2>',
        '<h3>(1) Tagment with indexed-handle and Primer-C transposomes</h3>',
        info('Productive fragments receive the SMART handle and Tn5 barcode at one end, and s7 from Primer C at the other.'),
        '<h3>(2) Hybridize the second barcode</h3>',
        info('A pre-annealed HY duplex uses its SMART-handle overhang to capture the indexed Tn5 end. The HY head supplies s5. Supplementary Table 1 lists <code>Block_tail_primer_oligo</code> (the bare 23-nt SMART handle) to &ldquo;block free annealing hybridization primers&rdquo;; the STAR Methods hybridize at 37 &deg;C for 90 min and then block in each well (30 min, 37 &deg;C) before pooling.'),
        '<h3>(3) Fill, amplify and add MGI ends</h3>',
        info('The STAR Methods treat the pooled nuclei with T4 polynucleotide kinase and ATP (37 &deg;C, 30 min), re-split them into the final wells, and add a gap-fill mix of T4 DNA polymerase, dNTP and Ampligase DNA ligase (37 &deg;C, 60 min). Proteinase K/SDS lysis (55 &deg;C, 15 min) and a Tween quench follow, then KAPA HiFi PCR in the same well: 72 &deg;C 5 min, 98 &deg;C 3 min, 12 cycles of 98/65/72 &deg;C. Which gaps and nicks the ligase seals is worked out from the oligo layout; the paper does not draw the junctions.'),
        '</details>',
        '<details><summary>Compatible Nextera primer placement on the linear reference</summary>',
        sp.section(lib, plan.primers, heading="Computed reference primer contacts",
                   intro=plan.limitation,
                   required_roles=plan.required_roles, read_lengths=plan.read_lengths,
                   read_uses=plan.read_uses, unplaced_reads=plan.unplaced_reads,
                   acquisition_unspecified=plan.acquisition_unspecified,
                   unassigned_roles=plan.unassigned_roles,
                   read_length_basis=plan.read_length_basis, show_read_content=False),
        '</details></main>'
    ])


def main() -> None:
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
