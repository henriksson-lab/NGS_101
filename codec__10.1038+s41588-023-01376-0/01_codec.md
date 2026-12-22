# CODEC — research notes

Defining source: Bae *et al.*, [10.1038/s41588-023-01376-0](https://doi.org/10.1038/s41588-023-01376-0).

For adapter set 1, each outward read begins with three UMI bases, its
18-base sample barcode, and T, as described in the Supplementary Text
“CODECSuite: demultiplexing.” The top strand in the drawing therefore
shows the complement of the Read 2 terminal T. The earlier drawing
showed T on the top strand at both junctions. Construction now checks
both read starts against the published order and source index pair.

## Evidence used

- 🟢 The article defines CODEC as “Concatenating Original Duplex for Error Correction” and states that an adapter quadruplex plus strand-displacing extension physically links information from both original DNA strands in one Illumina read pair.
- 🟢 The read design recovers UMI, sample index and insert while retaining both complementary copies for a single-duplex consensus.
- 🟢 Supplementary Table 5 prints all four CODEC adapter oligos for eight matched
  sample-index sets. It defines `*` as a phosphorothioate linkage and `P-` as a 5′
  phosphate. The schematic uses set 1 as a representative molecule and preserves both
  modifications in its ordering list.
- 🟢 `LD4-brid5` contains the reverse complement of the standard TruSeq Read 1
  primer site; `LD4-brid7` contains the reverse complement of the standard TruSeq Read 2
  primer site. Each is preceded by a 3-nt UMI and an 18-nt inline sample index, consistent
  with the outward Read 1/Read 2 geometry in Fig. 1b and the CODECSuite description.
- 🟡 The paper draws the post-extension linked product by region rather than
  printing it as one contiguous strand. That state is therefore role-scaled; it is not a
  claim that the adapter oligos themselves are unavailable.

## Protocol boundary

This page covers CODEC library construction. Conventional Duplex Sequencing and NanoSeq remain separate protocols because they recover the two strands as independently amplified read families rather than concatenating them physically.

## Fresh original-source audit

The standard source fetcher now retrieves the final PMC10181940 article, all four
publisher supplements, and the linked 2021 preprint. Supplementary Table 5 is
available; the old ledger's inaccessible-table claim was stale. Full-bundle oligo
scrapers preceded reading (24 hits in three files, then 26 in four after the named
NEB manual was added).

Original locators in the CODEC source bundle:

| Original | Sections checked | What it establishes |
|---|---|---|
| `s41588-023-01376-0_PMC10181940.xml.txt` | 104–114; 198–220; 294–302; 378–384 | Internal outward reads; commercial E7103L baseline with explicit CODEC modifications; optional repair methods; expected byproducts; data/software links |
| `s41588-023-01376-0_supp_41588_2023_1376_MOESM1_ESM.pdf.txt` | 14–40; 484–545 | Demultiplexing/read-start definitions; all eight matched adapter sets and modified capture blockers |
| `s41588-023-01376-0_supp_41588_2023_1376_MOESM4_ESM.xlsx.txt` | All four sheet headers and unique repair/library/instrument/read-length fields | Experiments use multiple repair and CODEC versions; comparator workflows are separately labeled |
| `manuale7103-e7645.pdf.txt` | Title/version; 70–230 | Official E7103/E7645 v7.0 September 2022 end-preparation/ligation baseline; USER treatment is conditional on standard non-indexed NEB adapter, which CODEC replaces |

### Repository correction

A literal whole-oligo comparison found that the old shared `CODEC_BRID7_1`
constructor duplicated `GC` at its spacer/core boundary: it made 100 nt while
Table 5 prints 98 nt. The local constructor now uses the 12-nt
`CAATCTATAAGTT` spacer plus the complete 30-nt reverse-complement linker core.
The original bridge-5 is also 98 nt. All four complete modified set-1 ordering
sequences are now checked against Table 5. This was our model transcription
error, not a publication discrepancy. A Scene checks pairing of the two bridge
cores during construction.

### Implementation and read boundaries

The local model selects the paper's commercial end-repair/dA-tail baseline,
CODEC ligation with added 5′-deadenylase, phi29 extension, and KAPA amplification
with the named xGen 1077677 primer mix. It does not inherit NanoSeq restrictive
repair or the optional Duplex-Repair route. The Methods name IDT xGen Library
Amplification Primer Mix 1077677 without printing its strands. 🟡 The graph draws the
standard Illumina P5 (`AATGATACGGCGACCACCGA`) and P7 (`CAAGCAGAAGACGGCATACGA`)
amplification primers as inferred vendor chemistry (2026-12-20 rule; the IDT kit is
named), with the P7 contact checked on the 3′ end of the linked strand.

The displayed set 1 has three `N` positions followed by the 18-base inline sample
index and a terminal T. Supplementary Text and Extended Data Figure 1f also show
`NNNA`/`NNNT` read-start variants, so a uniform three-position identifier should
not be generalized to every matched set. Both sample identifiers are sequenced
within Read 1/Read 2. Supplementary Table 1, **CODEC WGS**, identifies native
sample SPM with commercial end repair/dA-tailing as 260 bases per mate on
NovaSeq SP. The graph uses that sample and readout. The same sample’s
ddBTP-blocked preparation uses 166 bases per mate on NovaSeq S4. Its separate
Duplex-Repair preparation also uses 260 on NovaSeq SP. The illustrated set 1
adapter geometry remains representative. The adapter set used for the SPM
run is not stated in Supplementary Table 1.

Extended Data Figure 2 describes putative blank-ligation, double-ligation and
intermolecular-extension mechanisms. The graph includes these off-products by
role and retains the source's conditional mechanism; it does not claim exact
byproduct nucleotide sequences or proven reaction routes.

### Bounded pass 2026-10-17-breadth-first-08

🟢 Re-read Methods lines 202–220 of the final JATS. Added to the graph the
source-stated steps the model had omitted: Covaris shearing to a mean of
150 bp (line 202; not applied to cfDNA), the 1.8× AMPure XP cleanup before
ligation with 40 µl low-TE elution (exception 1), 0.75× AMPure XP after the
phi29 extension (exception 4), and two 0.65× AMPure XP cleanups after PCR
(exception 6; for cfDNA the second is a 0.5×/0.65× double-sided selection).
Reagent labels now carry the stated adapter annealing (85 °C 3 min, −1 °C/min
to 20 °C, 12 h RT; 500 nM in ligation), 1 h ligation, phi29 M0269L at 30 °C
for 20 min with 0.2 mM dNTP, and KAPA HiFi with 2 min extension. Input is
2.5–20 ng. The KAPA cycle number is not stated in these lines and stays
unassigned.

### Remaining source scope

The original image-based reporting summary has been visually inspected in full
(three pages): statistical reporting, software/data, study design and human-sample
ethics; an independent second source-scope read remains pending. The peer-review file and linked preprint/supplements are retrieved
but not fully read in this pass. The named KAPA amplification manual, exact xGen
1077677 commercial-primer identity, and original CODECsuite/Zenodo software scope
need source-specific checks. Main-article references to optional Duplex-Repair,
restrictive ddBTP repair and targeted enrichment are distinct branches; their
recipes are not assigned to the selected baseline. No missing-information claim
has been accepted, and the audit remains in progress.

## Native ownership migration, 2026-10-18

Sources read: Published PMC10181940 JATS .xml.txt: Results Adapter quadruplex and workflow/Fig1, lines100–118; Methods DNA samples/ERAT/CODEC/Sequencing197–220. Published MOESM1 supplementary PDF .txt Table5 lines481–548, allfour modified set1 ordering sequences and eightmatched sets. Preprint and current vendor manual not used.

Removed protocol_specs.get/Definition/workflow and rna_library_operations.molecule. Native graph owns actual genomic duplex and dA-tailed substrate, four-strand representative adapter (two bridge strands plus two phosphorothioate terminal-T arms), separate ligated Watson/Crick intermediate chains and actual linked single-chain PCR precursor. Sample/UMI feature identities preserved from adapter through local endpoint. Original Methods quantities/variant conditions retained, including pre-ligation cleanup absent from v0, cfDNA alternate final cleanup and166/260 paired-cycle alternatives. Candidate blank/double/intermolecular byproducts are unresolved material fates rather than unsupported physical discards.

Model boundaries: Native complete ligation branch geometry/contiguous extension product; xGen1077677 ordered physical primers/first-copy PCR proof; optional capture and ERAT alternative graphs remain outside selected baseline route. No source-absence claim is accepted by this capped pass. Bundle oligo scraper run and source passages checked.

### Local SID7 orientation correction, 2026-10-18

The final region-level reference now retains the source bridge7 orientation: reverse complement of SID7 → three UMI positions → reverse complement of the Read 2 primer site. Its previous SID7 segment had the sense ordering-oligo value adjacent to a Read2rc site, disagreeing with the exact bridge7 local region already verified against Supplementary Table 5. This was a repository orientation error, not a publication discrepancy. Read 2 extends toward that region's 5′ end and reports the source SID7 value; the sample-index feature identity is unchanged, and no alternate/transformed source index was invented to preserve the old computed readout.

The complete concatenated post-extension architecture and xGen PCR geometry remain explicitly unassigned. This implementation-only correction relies on the existing Table 5 source scope; no new original was investigated and no absence conclusion is made.

## Local ligation junctions

Figure 1b shows the insert after both ends are sealed, before phi29 extension.
Supplementary Table 5 gives the identity of the 3′ terminal T on both set-1
adapter arms. The product view pairs these bases with the opposed insert 3′ dA
tails and marks each adapter 3′ to insert 5′ bond. The genomic duplex is
symbolic. The bridge strands are shown in the adapter inventory, and their full
three-dimensional arrangement is outside this junction view. The complete
post-extension strand is not printed as one sequence; see the computed bridge
below.


## Adapter assembly before genomic DNA ligation

The CODEC Methods anneal the four matched oligos from Supplementary
Table 5 before diluting the assembled adapter for ligation. The graph
now shows the four set 1 stocks entering annealing, followed by
dilution of the assembled stock from 5 µM to 500 nM. The same
sequence-checked quadruplex flows into ligation.

## Retained native donor library and sequencing ends

The selected Supplementary Table 1 **CODEC WGS** row is the 20 ng commercial
end-repair/dA-tailing preparation of healthy donor SPM sperm genomic DNA.
It used the NovaSeq SP 260-base paired-end run. The separate SPM Duplex-Repair
and ddBTP-blocked rows describe other preparations.

The published Fig. 1b and Extended Data Fig. 1c use the same colors as
Supplementary Table 5. In the 5′→3′ orientation with the Read 2 contact on
the left, the distal left arm is purple P5 followed by the orange outer
SID5 ligation arm. The distal right arm is the teal P7 complement preceded
by the complementary outer SID7 ligation arm. Both distal arms include their
ligated terminal dT or its complement. At the central bridge, Read 2 moves
left through UMI7, inline SID7 and T toward the original top-strand region.
Read 1 moves right through UMI5, inline SID5 and T toward the original
bottom-strand region. No separate index read is reported for this depiction.
[Published Fig. 1b and Extended Data Fig. 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10181940/)

The diagram uses the four matched orders ending in -1 in Table 5. The
first barcode group contains quartet suffixes -1 through -4, and the second
contains -5 through -8. Supplementary Table 1 does not name the SPM quartet.
🟡 The central bridge in the contiguous product is computed, not printed:
bridge7's Read 2 complement, spacer7 (`CAATCTATAAGTT`) and core7 continue by
copying bridge5 across the paired core, giving the reverse complement of spacer5
(`GGATAACTATGTAA`) before the Read 1 site. `codec_final_library()` raises unless
that span equals bridge7 plus the copy of bridge5. The xGen primers are the
inferred P5/P7 pair noted above. The graph carries one modeled state from PCR through both
AMPure cleanups, analytical allocation and delivery to the sequencer. The
cleanup transfers preserve the shown physical 5′ P5 and 3′ P7-complement
boundaries. No sequencing reads were sampled.
[Supplementary Table 5, color-coded oligo orders](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41588-023-01376-0/MediaObjects/41588_2023_1376_MOESM1_ESM.pdf)
