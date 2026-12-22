# spatial-ATAC–RNA-seq

**Defining paper:** Zhang et al., *Nature* (2023), doi:10.1038/s41586-023-05795-1 (spatial ATAC–RNA-seq branch).

## RNA library boundaries after Nextera XT

The 2023 study uses Nextera XT with 1 ng of cDNA, ATM tagmentation, NT
neutralization, and 12 PCR cycles with a P5 primer and an indexed P7
primer. The 2025 author manuscript specifies Nextera XT FC-131-1024 and
gives N501 as an example i5 primer for the same RNA finishing sequence.
This later version allows 1–3 ng of cDNA. It supplies positive evidence
for the example primer and the general workflow. The 2023 selections
for individual samples remain open.
[2023 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10076218/)
[2025 author manuscript, steps 109–112](https://pmc.ncbi.nlm.nih.gov/articles/PMC13675511/)

The illustrated selected RNA fragment carries one S7 transfer at the
barcode-B side and one S5 transfer at the transcript side. Two
nine-base staggers show the expected local transfer geometry. Neither
cut coordinate nor the fragment length is assigned. Copying these
ends within the RNA indexing reaction supplies the sites for the
example N501 primer and a compatible N7xx family member. The exact
copy-completion cycle is open. The 2023 PCR starts at 95 °C and the
diagram adds no separate opening extension hold. The reported cleanup
retains a library with both fixed terminal sequences. A member of the
strand class pictured contains spatial B, spatial A and the UMI.
[Illumina Nextera adapter and primer specification](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Nextera_Illumina-Sequences.htm)

The example N501 order is printed in the 2023 supplementary table and
named for the RNA branch in the later guide. Figure 2b of that guide
ends at the pre-tagmentation cDNA. The N7xx-derived arm is supported by
the vendor Nextera primer family. The 2023 sample-specific PCR orders,
actual cuts and acquired index-read cycle counts remain open. The
diagram retains Read 1 from the transcript side and Read 2 from the
spatial-barcode side, matching the native RNA processing roles.
[Published 2025 Figure 2](https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41596-025-01145-9/MediaObjects/41596_2025_1145_Fig2_HTML.png)

## Sources read in the initial pass (2026-10-17, round breadth-first-19)

- 🟢 Defining article, published version: Zhang D. et al., *Nature* 616, 113–122 (2023), PMC10076218 JATS (`s41586-023-05795-1_PMC10076218.xml.txt`) Methods "Preparation of transposome" lines 245–252, "DNA barcode sequences…" 254–256, "Spatial ATAC–RNA-seq" 262–284, "Spatial CUT&Tag–RNA-seq" 286–292, "Data preprocessing" 294–298; Results line 136.
- 🟢 Its Supplementary Information (`…MOESM1_ESM.pdf.txt`) Table 4 lines 594–657 (RT primer, linkers 1/2, PCR Primers 1/2, N501, N701–N707), Table 5 lines 658–1066 (/5Phos/ barcode A-1…A-100), Table 6 lines 1067–1475 (barcode B-1…B-100).
- 🟡 Later detailed protocol (Nature Protocols 2025, doi:10.1038/s41596-025-01145-9): only its Supplementary Table 1 workbook was available; its oligos are letter-identical to the 2023 Table 4 entries used here, but the 2023 article and supplement are the authority. The 2025 main text was not available.
- Oligo scraper run on the source bundle; every sequence used was checked in the 2023 passages above.

## Step by step (2023 Methods lines 262–284)

1. 🟢 Thaw, fix (0.2% formaldehyde 5 min, glycine quench), permeabilize (lysis buffer with digitonin/NP40, 15 min).
2. 🟢 Tagment with home-made Tn5 transposome (Diagenode unloaded Tn5 C01070010 loaded with Tn5ME-A and /5Phos/Tn5ME-B, each with /5Phos/Tn5MErev), 37 °C 30 min; stop with 40 mM EDTA.
3. 🟢 In situ RT: Maxima H Minus, biotinylated RT primer, room temperature 30 min then 42 °C 90 min.
4. 🟢 Barcode A (pre-annealed with linker 1) ligated with T4 DNA ligase in the first channel set, 37 °C 30 min; then barcode B (pre-annealed with linker 2) in the perpendicular set.
5. 🟢 Reverse crosslinking: proteinase K/SDS 58 °C 2 h, 65 °C overnight; Zymo DCC-5.
6. 🟢 Streptavidin C1 beads capture biotinylated cDNA; the supernatant is the ATAC branch.
7. 🟢 ATAC library: NEBNext with indexed i7 and P5 primer; 72 °C 5 min, then 5 cycles plus qPCR-determined cycles; 1× AMPure.
8. 🟢 cDNA: on-bead template switching (Maxima H Minus + TSO), KAPA HiFi pre-amplification with PCR Primers 1 and 2 (5 cycles + qPCR), 0.8× AMPure; Nextera XT tagmentation of 1 ng, 12-cycle PCR with P5 and indexed P7, 0.7× AMPure.

## Oligos (verbatim, 2023 Methods and Supplementary Table 4–6)

- Tn5ME-A `TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG`; Tn5MErev `/5Phos/CTGTCTCTTATACACATCT`; Tn5ME-B `/5Phos/CATCGGCGTACGACTAGATGTGTATAAGAGACAG`.
- RT primer `/5Phos/CATCGGCGTACGACTNNNNNNNNNN/iBiodT/TTTTTTTTTTTTTTTVN`.
- Barcode A-1 `/5Phos/AGGCCAGAGCATTCGAACGTGATGTGGCCGATGTTTCG` (A-1…A-100); barcode B-1 `CAAGCGTTGGCTTCTCGCATCTAACGTGATATCCACGTGCTTGAG` (B-1…B-100, no 5′ phosphate printed).
- Ligation linker 1 `AGTCGTACGCCGATGCGAAACATCGGCCAC`; linker 2 `CGAATGCTCTGGCCTCTCAAGCACGTGGAT`.
- Template switch primer `AAGCAGTGGTATCAACGCAGAGTGAATrGrG+G`; PCR Primer 1 `CAAGCGTTGGCTTCTCGCATCT`; PCR Primer 2 `AAGCAGTGGTATCAACGCAGAGT`.
- N501 and N701–N707 as printed in Table 4; the model draws N501/N701.

🟡 Derived: Tn5ME-B and the RT primer share the 15-nt handle `CATCGGCGTACGACT`; linker 1 is its reverse complement followed by the reverse complement of the barcode-A ligating arm, and linker 2 bridges the barcode-A outgoing arm to the barcode-B ligating arm. The schematic derives both splinted nicks from these sequences. N501's 3′ arm lands on Tn5ME-A and N701's 3′ arm on the barcode-B PCR arm (= PCR Primer 1).

## Read layout

🟢 NovaSeq 6000, paired-end 150. For DNA reads, linkers 1/2 filter Read 2, which carries barcodes A and B; Read 1 is genomic. For RNA, Read 2 is parsed for barcode A, barcode B and the UMI; Read 1 is mapped. Index-read lengths are not printed.

## Open questions

- 🔴 The study-specific P5 and i7 primer selections and the identity of the qPCR's “new P5 PCR primer” remain open. The model checks the Table 4 N501/N701 reference pair on representative preamplified daughters.
- 🔴 The RNA Nextera XT PCR diagram uses a later N501 example and a compatible N7xx family. Actual sample primer members, native cut positions and off-product fates remain open.
- 🟡 Candidate A–A / non-B-tagged transposition products stay with the DNA branch (no physical separation); fate not observed in the source.
- Deferred in the current ATAC route: the exact Diagenode C01070010 transposome assembly guideline revision used in 2023.


## Native graph migration (2026-10-18, batch10)

The source-owned graph now follows the original 2023 assay through tissue processing,
transposition, RT, both spatial ligations, reverse crosslinking and streptavidin
partition. DNA and RNA are independent physical populations. The source RT primer
contains a physical internal biotin-dT followed by T15VN; its ordinary DNA copies
retain that nucleotide without inheriting biotin. Modified TSO originals and their
DNA copies likewise have distinct chemistry.

The DNA PCR receives the actual native gapped material after the published initial
extension. N501/N701 and compatible standard Nextera sequencing primers form an
**inferred reference**, with sample assignment and first-cycle completion unresolved.
The RNA branch retains on-bead template switching, five PCR cycles, physical bead
removal, free-solution amplification, 0.8× recovery, a 1ng aliquot, XT tagmentation,
neutralization, twelve PCR cycles and 0.7× recovery. Possible free RNA, fragments,
primers and non-target DNA remain explicit; bead removal alone does not prove their
complete removal. Native final RNA primer ends and index acquisition stay unassigned.
Both preparations retain the source paired-end150 acquisition; physical identifier
widths do not supply index-read cycle counts.

This pass read the published Methods244–298 and original 2023 SupplementaryInformation
Table4 (594–657), first A1/B1 rows and their barcode-family context in Tables5–6
(658–681,1067–1088). It inspected two originals; it did not reread the later 2025
protocol supplement or rendered figures. The earlier source reviews remain history.
Actual study primer/index choices, native gaps and the detailed XT oligos remain
follow-up questions, without an accepted publication-absence claim.


## On-bead RNA-library first PCR extension, 2026-12-03

The original 2023 Methods and Table 4 describe the template-switch oligo,
the initial denaturation and five on-bead PCR cycles with Primers 1 and 2.
On a representative switched first strand, Primer 2 pairs to the copied
template-switch handle across 23 bases. The diagram now shows this first
extension and its daughter. The original biotinylated strand stays on the
beads, and the daughter copies the corresponding base without biotin.

The two views belong to the same five-cycle PCR. Complete paired cycling,
the yield of each molecular class and later exact indexing chemistry remain
unresolved. The later Nature Protocols preparation was outside this pass.

## Continuation of RNA preamplification after bead removal

The defining Methods (PMC10076218, JATS line 280) specify bead removal
after five cycles, addition of SYBR Green to the recovered reaction
solution, and return of that reaction to the qPCR instrument. The
workflow now shows dye addition separately and carries the original
KAPA mix and primers into continued amplification. Complete primer
geometry and the distribution of retained molecular classes remain open.
[Defining paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10076218/)

## Cited predecessor scope

The cited DBiT-seq original (Liu et al., 2020, “DBiT-seq workflow”) verifies the sequential orthogonal A/B barcoding design. The selected spatial ATAC–RNA source establishes its own universal linker and the chromatin and RNA-derived populations that acquire the spatial tags.


The spatial ATAC workflow keeps the original DNA PCR reagent contributions through the initial extension and the five-cycle preamplification. The remaining production mixture continues with those carried reagents. The withdrawn analytical aliquot receives both newly added primers and a separate NEBNext mix.

The on-bead RNA-derived preamplification carries both primers and the KAPA mixture from its initial denaturation through bead removal. SYBR Green is added to the retained PCR solution before monitored continuation.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10076218/)

### RNA identifiers through Nextera XT

The representative RNA-derived fragment retains spatial B, spatial A
and the UMI as one interval cut from the amplified cDNA. The indexed
library preserves that order. The exact Nextera XT cut and gap coordinates
remain open, and separate fragments and co-carried products are drawn
independently. [Published methods and oligo table](https://pmc.ncbi.nlm.nih.gov/articles/PMC10076218/)

### ATAC analytical qPCR and RNA indexing primers, 2026-12-12

The published ATAC Methods (PMC10076218 JATS line 278) add fresh P5 and
indexed i7 primers to an aliquot of the five-cycle DNA preamplification.
Supplementary Table 4 (lines 616–655) supplies N501 and the N701–N707
family. The model checks N501 and representative N701 on the completed
daughter strands of the analytical aliquot. The exact “new P5 PCR primer”
and the selected i7 member remain open, as does native first-cycle gap
completion in the preceding ATAC preamplification.
[Defining paper and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC10076218/)

The RNA preparation (JATS line 282) names Nextera XT, P5, and indexed P7.
Illumina Adapter Sequences #1000000002694 v22, “PCR Primers,” gives the
common fixed arms used in the compatible P5–index–S5 and P7–index–S7
models. The symbolic index windows represent the standard family. The
study-specific P5-side connector, actual index members, native cut sites,
and primer occupancy remain open.
[Illumina Nextera PCR primer table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Nextera_Illumina-Sequences.htm#PCRPrimers)

This capped pass inspected the published ATAC and RNA Methods, their
Supplementary Table 4, and the manufacturer primer table. The 2025
follow-on protocol’s qPCR and RNA-indexing sections are follow-up targets.

### Representative DNA fragment before library PCR

The published Methods, “Preparation of transposome,” print Tn5ME-A,
5′-phosphorylated Tn5ME-B and Tn5MErev for the two assays. The representative
DNA route shows a B/A end pair because the B handle accepts the spatial
barcodes and the A handle matches the P5 side of the DNA product. The
diagram pairs the shared genomic insert with an inferred Tn5 stagger and
carries the opposite A arm through both barcode ligations. The particular
end combination and continued occupancy of Tn5MErev were not measured on
that intermediate.
