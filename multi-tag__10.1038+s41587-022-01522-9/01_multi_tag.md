# MulTI-Tag

**Defining source:** Meers, Llagas, Janssens, Codomo & Henikoff, *Nature Biotechnology*
(2022), doi:10.1038/s41587-022-01522-9 (PMC10188359, CC BY). Published JATS and
Supplementary Table 1 (MOESM2) are the authority; the bioRxiv preprint
10.1101/2021.07.08.451691 is superseded and not used for active claims.

## Sources read (bounded pass, round 2026-10-17-breadth-first-13)

- Published JATS `s41587-022-01522-9_PMC10188359.xml.txt`: Fig. 1a legend (line 49),
  Results single-cell paragraph (line 53), Discussion (line 85), Methods lines 105–121
  ("CUT&Tag", "Conjugates for MulTI-Tag", "Bulk MulTI-Tag protocol", "Single-cell
  MulTI-Tag", "Sequencing and data pre-processing").
- Supplementary Table 1: published MOESM2 is byte-identical (MD5
  `5cd0f4d7b6de26836d8c04dac29ecb93`, source `MANIFEST.tsv`) to the local
  `2021.07.08.451691_media-2.xlsx`; sheets README, P5_i5 adapters, P7_i7 adapters,
  i5 primers, i7 primers were read in its `.txt` twin.
- Not read: the published Supplementary Information PDF (MOESM1) has no text layer;
  the cited CUT&Tag protocols.io (bcuhiwt6) is on disk but was not re-read; ICELL8
  reference 62 (single-cell denaturation/amplification) was not followed.

## Oligos (Supplementary Table 1, verbatim)

🟢 Tn5MErev: 5′-[phos]CTGTCTCTTATACACATCT-3′ (Methods "Conjugates"; table README).
P5_i5 and P7_i7 adapters are annealed to it and loaded into pA–Tn5; i5 and i7 primers
are for amplification.

🟢 P5_i5 adapters (target-coded; Methods: "5′ aminated, barcode-containing
oligonucleotides" — the table does not print the amine). Example `P5_i5_1` (H3K27me3):
5′-TCGTCGGCAGCGTCTCCACGCTATAGCCTGCGATCGAGGACGGCAGATGTGTATAAGAGACAG-3′, barcode TATAGCCT. Layout:
TCGTCGGCAGCGTCTCCACGC – 8-nt target barcode – GCGATCGAGGACGGC – AGATGTGTATAAGAGACAG.
Rows 1, 2, 3, 5, 6 are listed; `P5_i5_2` is assigned to PolIIS5P in one experiment and
H3K4me1 in another.

🟢 P7_i7 adapters: rows 1–12 for bulk, rows 13–108 (96) for single-cell. Example
`P7_i7_13`: 5′-GTCTCGTGGGCTCGGCTGTCCCTGTCCGTCTACATCACCGTCTCCGCCTCAGATGTGTATAAGAGACAG-3′, barcode GTCTACAT. Layout:
GTCTCGTGGGCTCGGCTGTCCCTGTCC – 8-nt well barcode – ACCGTCTCCGCCTCA – AGATGTGTATAAGAGACAG.

🟢 72 i5 primers (`sci_Ad1.n`) and 72 i7 primers (`sci_Ad2.n`), all dispensed on the
ICELL8 chip for single-cell work. Examples: `sci_Ad1.1_TAGATCGC`
5′-AATGATACGGCGACCACCGAGATCTACACTAGATCGCTCGTCGGCAGCGTCTCCACGC-3′; `sci_Ad2.1_TAAGGCGA` 5′-CAAGCAGAAGACGGCATACGAGATTCGCCTTAGTCTCGTGGGCTCGGCTGTCCCTGTCC-3′.

🟡 Derived (checked by computation): both adapters end in the reverse complement of
Tn5MErev (the mosaic end); the i5 primer 3′ end equals the first 21 nt of every P5_i5
adapter, and the i7 primer 3′ end equals the first 27 nt of every P7_i7 adapter.

## Step by step (single-cell branch, Methods lines 109–119)

1. 🟢 Anneal 200 µM adapter to equimolar Tn5MErev in 1× PBS; conjugate to 100 µg
   antibody (Abcam Oligonucleotide Conjugation Kit, random amine conjugation, ~10:1 adapter
   excess).
2. 🟢 Per target: 0.5 µg conjugate + 1 µl ~5 µM pA–Tn5 + 16 pmol unconjugated annealed
   i5 adapter of the same sequence, 30–60 min RT (conjugate i5 transposome). Separately
   1 µl pA–Tn5 + 32 pmol i7 adapter (i7 transposome). Used within 24 h.
3. 🟢 Nuclei on beads (bulk: 50,000 on ConA; single-cell: 1.8 million on biotin-WGA /
   streptavidin T1 Dynabeads). First conjugate transposome in Wash-300 + 2 mM EDTA,
   1 h RT or overnight 4 °C; three Wash-300 washes; tagment in Wash-300 + 10 mM MgCl2,
   1 h 37 °C; 5 min Wash-300 + 5 mM EDTA. Repeat through final-conjugate incubation; the finalH3K27me3 conjugate is held for the final joint tagmentation after secondary/i7 binding. The published orders always end with H3K27me3.
4. 🟢 Secondary antibodies (species of the conjugates), 1 h RT, two Wash Buffer washes;
   i7 transposome in Wash-300 1 h RT (single-cell: nuclei split across 96 uniquely
   barcoded i7 transposomes), three washes, final tagmentation with 10 mM MgCl2 1 h 37 °C.
5. 🟢 Single-cell: re-aggregate, TAPS washes, RQ1 DNase 10 min on a 0 °C block, stop
   buffer, two 20-µm strainers, DAPI + ICELL8 Second Diluent, 857 nuclei/µl, 640 µl
   dispensed into an ICELL8 chip; SDS denaturation, Triton X-100 neutralization and
   amplification in microwells "as described previously" (ref. 62); re-aggregate, two
   1.3× HighPrep cleanups.
6. 🟢 Bulk: TAPS, TAPS-SDS 58 °C 1 h, Triton X-100, primers + 2× NEBNext Master Mix:
   58 °C 5 min, 72 °C 5 min, 98 °C 30 s, then 98 °C 10 s / 60 °C 10 s with "repeat steps
   4–5 14 times", 72 °C 2 min; 1.1× HighPrep.

## Final library and reads

The displayed H1 H3K27me3 library uses the published P5_i5_1 target
adapter and P7_i7_13 example well adapter. The published sci_Ad1.1 and
sci_Ad2.1 example stocks add P5 and P7 along with their two ICELL8
barcodes. Both PCR primer footprints match the opposite strands of
the inferred completed precursor. Copying an i7-initiated daughter
with the i5 primer produces the displayed P5-to-P7-complement strand.
The well barcode and i7 primer barcode appear as complements on
this strand. The two fixed bridges and both mosaic ends are retained
next to the genomic fragment. The prior tagmentation mixture can
contain original antibody-conjugated strands and nonproductive
products. The paired daughter is a compatible product, with their
precise recovery and the initial occupancy unresolved.
[Published Methods and Supplementary Table 1](https://doi.org/10.1038/s41587-022-01522-9)

The selected H1 sample MM_Hs_MPM2246K27 is GSM5432861,
SRX11384896 and SRR15074854. Table 2 lists 1.5 million input nuclei
for this sample. The general Methods describe 1.8 million nuclei.
The deposit lists an Illumina HiSeq 2500
paired run with 50 archived bases per spot, consistent with the paper's
two 25-base genomic mates. The four physical identifiers are the
target-adapter barcode, the transposome-well adapter barcode and the
two ICELL8 PCR barcodes. The linked analysis code adds no acquisition
cycles. It expects already annotated read names in this order:
PCR i7, PCR i5, reverse-complement well i7, target i5. The first three
give cell identity and the last gives target identity. The archive
lists two paired FASTQs. It supplies no independent index-read files
or custom sequencing-primer orders in the inspected records.
[Original GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5432861) ·
[ENA run SRR15074854](https://www.ebi.ac.uk/ena/browser/view/SRR15074854) ·
[Authors’ Step3_cellranger_format.sh](https://github.com/mpmeers/MeersEtAl_MulTI-Tag/blob/2d4c7e15be8fa0059534af5c4b3a877777972f4a/Step3_cellranger_format.sh)

## Open questions

- Exact genomic-read and barcode/index priming orders and acquired index cycles.
  The source adapters put target and well barcode tracts and fixed bridges
  between the primer-binding prefix and the mosaic end.
- Exact gap completion and recovery of the original tagged strand population.
- The tube-based bulk preparation uses a separate subset of P7_i7 members.

## Bounded native migration — 2026-10-18 batch09

Inspected 2 originals: Published PMC10188359 JATS107–121 Conjugates/Bulk/SingleCell/Sequencing; published SupplementaryTable1MOESM2 identity established by manifestMD5=5cd0f4d7b6de26836d8c04dac29ecb93 (byte-identical cached2021.07.08.451691_media-2.xlsx), README/targetP5rows/firstsinglecellP7_i7_13and72primerfamilyexamples. Mandatory bundle scraper/hits reviewed; large otherpreprintworkbook skipped, not evidence ofabsence.

Removed extended_protocols Definition/ident, chain/role_library defaults. Local selected singlecell source orderH3K4me2→H3K36me3→finalH3K27me3 uses actualtargetfamilycomponents. FinalH3K27me3 waits after incubation throughsecondary/i7binding thenjointtagmentation, correcting oldgraph earlyfinaltargettag. Source annealing/amineconjugation, binding/washes/Mg/EDTA,96wellaggregation, DNaseStop/wash/straining, ICELL8SDS/Triton/PCR and twoHighPrep recoveries explicit. Independenttarget DNApopulations preserve knownidentifiers; possible covalent5′antibody–amino-adapter original ends retained, not chemically removed by SDS orcopied into daughters. Microwellref62conditions/firstcycleunread, no bulkprogramme substituted; actual native input feedsPCR. PE25positive; barcode8widths do not assign index acquisition.

Deferred: Microwell ref62 original/setup/extension/PCRcycling and precise native tagged/gap/primer strand geometry; Original antibody-adapter-covalent DNA/free-adapter/nontransfer/offproduct componentrecovery throughSDS/PCR/cleanups; Sequencingprimer landing and actual barcode/indexacquisition; remaining publishedfigures/vendor/predecessor scope. This capped pass does not accept source-wide absence or establish complete experimental validation. Earlier dated/provisional interpretations above are historical; this entry describes the current source scope.

## Cited single-cell PCR precursor

The defining Methods delegate microwell denaturation, neutralization and amplification to Janssens et al. The cited Single-cell CUT&Tag Methods identify KAPA HiFi and an initial 58°C and 72°C phase before denaturation and 15 amplification cycles. The graph now shows that initial phase and an inferred completed H3K27me3/well-adapter molecule entering the denaturing and indexing phase. The Supplementary Table 1 primer 3′ arms match their respective adapter prefixes, with opposite inward-facing binding orientations on the selected duplex. Exact native gaps, occupancy, and recovery of the original conjugated or incomplete products remain unresolved. [Defining Methods](https://doi.org/10.1038/s41587-022-01522-9), [cited single-cell CUT&Tag Methods](https://doi.org/10.1038/s41588-021-00941-9)
