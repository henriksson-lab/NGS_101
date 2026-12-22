# MATQ-seq — research notes

> 🟢 source transcription · 🟡 derived · 🔴 unavailable

Defining source: Sheng K et al. “Effective detection of variation in single-cell
transcriptomes using MATQ-seq.” *Nature Methods* 14, 267–270 (2017).
[doi:10.1038/nmeth.4145](https://doi.org/10.1038/nmeth.4145)

Sources checked in the local bundle and linked originals:

- 🟢 the complete supplementary MATQ-seq protocol (`...MOESM227...pdf.txt`);
- 🟢 the [author-uploaded facsimile of the defining article](https://www.researchgate.net/publication/312482780_Effective_detection_of_variation_in_single-cell_transcriptomes_using_MATQ-seq), Online Methods, especially “Reverse transcription and second-strand synthesis,” “Library preparation and sequencing,” and “Overall cost per cell”; it specifies the adapter family, end preparation and run format absent from the local supplementary protocol;
- 🟢 Zong and Sheng's [2017 protocol preprint](https://doi.org/10.1038/protex.2016.088), pp. 1–3, which independently prints the same six oligos and reaction sequence; its original PDF is listed in `catalogue/extra_sources.tsv`;
- 🟢 Illumina's [Adapter Sequences v00 (October 2015)](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf), pp. 15–17, which lists separate TruSeq HT dual-index and LT single-index adapter families; the article does not select one;
- 🟢 supplementary figures, especially the paired-end insert/read description;
- 🟢 the individual publisher supplementary data workbooks MOESM217–219 and MOESM221–225, plus MOESM226 MATLAB analysis archive, inspected for chemistry relevance. These contain expression/count/analysis results rather than oligo or reaction instructions. The source review records the sheet and archive inventory.

## Reaction order

🟢 Single-cell lysate contains GAT27dT, GAT27-5N3G and GAT27-5N3T. SuperScript III
runs ten stepped-temperature cycles (8–50 °C), allowing repeated random and poly(A)
annealing. T4 DNA polymerase digests unused primers, optional Exonuclease I follows,
and RNase H and RNase If remove RNA (defining Online Methods, lines 1305–1327).

🟢 TdT adds dC to first-strand cDNA. `GAT21-6N3G` uses terminal GGG against that tail,
followed by ten Deep Vent exo− annealing/extension cycles. A single GAT27 primer then
amplifies for 24 cycles. `3NGAT24` converts the amplified material to more completely
double-stranded product before shearing.

🟢 All six protocol oligos are transcribed verbatim into `tools/matq_seq.py` and rendered
as raw selectable ordering text.

## Final library boundary

🟢 The defining article's Online Methods (lines 1369–1404) specify Covaris shearing,
NEBNext end repair and double-sided AMPure size selection before Klenow exo− dA tailing.
The ligation view shows the selected duplex with its opposed 3′ dA ends alongside the
named Illumina TruSeq adapter stock. The Methods identify T4 DNA Quick Ligase and
a bead cleanup before library PCR. The October 2015 Illumina tables, document
1000000002694 v00 pp. 15–17, support the shared HT/LT Y-shaped adapter arms,
single 3′ dT, and 12-base paired stem. The diagram shows an inferred dA/dT
junction at each end of the selected fragment. Its variant-dependent
intervals stay symbolic. LT and HT differ in the sequence between the
shared P5 window and Read 1 arm and in their i7 sizes.

The shared P7 interval can support copying across the recovered ligation
product. The copied strand can then support extension from the reciprocal
P5 interval. The indexed product and both read contacts are inferred
from these shared regions. The displayed primer windows leave the exact
ordered PCR primers and loaded sequencing primers open. The graph
preserves the published KAPA quantification and pooling steps after
post-PCR recovery. The pooling view represents the ordinary library;
the source also describes optional DSN treatment after pooling.

The short author protocol preprint lists a separate `supplement0.docx`
attachment. Its exact original URL and contents remain unresolved.

**Published read-length discrepancy.** The defining article's Online Methods, “Overall
cost per cell” (lines 1475–1485), explicitly say a NextSeq 500 **2×75** midoutput kit.
Supplementary Figure 21's caption (MOESM220 text lines 312–319) instead calculates
library fragment size using **85×2** bases of paired-end reads. The page models the
named 2×75 kit. The reason the supplementary caption says 85×2 and whether it describes
a different run are unresolved.

## Bounded curation round 3 (2026-10-16)

Inspected: Published Supplementary detailed protocol MOESM227 PDF text1–120; MOESM217 XLSX heading identifies coverage statistics.

Distinguished24-cycle WTA and subsequent20-cycle3NGAT24 conversion in the summarized graph label. Source confirms T4DNApolymerase primer digestion, RNaseH/I and TdT dC tailing before second-strand synthesis.

Deferred: Published main article and primer table, complete adapter/index acquisition and source mixture-unit wording; graph separation of WTA/conversion and recovery. This capped pass does not establish a complete source review or publication-wide absence.

## Native graph migration (2026-10-18, batch02)

Inspected: Published supplementary protocol MOESM227 extracted text1–142 (entire protocol); published supplementary figures MOESM220 Fig21 caption309–319. Mandatory whole-bundle scraper reviewed; six primer sequences verified directly in the original supplementary protocol.

Native graph separates three RT primer/target populations, retained RNA, source RNase digestion, variable TdT dC tail, ten-cycle second-strand extension, 24-cycle GAT27 WTA and two 20-cycle 3NGAT24 conversion blocks with their separate recoveries. Fragmentation, end repair, dA tailing, source-limited TruSeq ligation and five-cycle KAPA PCR use actual precursor states. Prior independently reviewed Online Methods end preparation and five-cycle/2×75 run scope retained, not re-read in this pass. The earlier bounded conversion label understated the two source blocks. Fig21 85×2 versus named 2×75 run discrepancy remains displayed.

Deferred: Full adapter/index family and ligation geometry; complete WTA/conversion molecular geometry; cached defining main article not re-read this pass; acquired index-cycle assignment. This capped pass does not establish publication-wide absence or complete molecular proof.

## Checked amplification windows

The published supplementary MATQ-seq protocol (MOESM227, steps 5–8 and
ordered oligos, text lines 54–140) establishes the dC-tail and primer
sequences. The defining article's Fig. 1a identifies the six-base
amplicon UMI at second-strand synthesis. Its Online Methods, “Reverse
transcription and second-strand synthesis” and “PCR amplification and
purification,” describe the same transitions. The representative model
uses one oligo(dT)-primed class whose second strand copies the full RT
handle. GAT27 then binds that 27-base site. A second copy uses the same
primer's 21-base 3′ end at the copied GAT21 site, leaving a six-base
5′ tail. The derived duplex carries the UMI and supports two complete
GAT27 sites. The conversion view aligns the common 24-base 3′ region of
3NGAT24 at both ends of that duplex. The supplementary protocol gives
one 3NGAT24 pool. The graph shows forward and reverse roles of that
pool. Members at the two ends can have different 5′ N3 bases. The final
conversion ends, tail length, and other priming outcomes remain unassigned.

The defining Online Methods list eight WTA tubes and 60 °C annealing.
Supplementary step 7 lists four WTA tubes and 62 °C annealing. The model
follows the supplementary WTA-to-conversion path and shows both source
statements on the page. It makes no assignment of these variants to
individual experiments.

The published Online Methods (“Library preparation and sequencing”) name
the NEBNext End Repair Module, Klenow exo− dA-tailing and Illumina TruSeq
adapter. The NEB module description specifies blunt 5′-phosphorylated
DNA, and the period TruSeq DNA Sample Prep HS card (15026488 Rev. C,
p. 9) specifies the complementary single adapter 3′ dT. The ligation
panel now marks those cohesive ends. An inferred selected product shows
the adapter 3′ dT sealed to the cDNA 5′ end and carries this view through
cleanup to PCR. The adapter variant, opposite backbone, and exact
primer orders remain open.
[Published article, mirrored original](https://www.academia.edu/93513484/Effective_detection_of_variation_in_single_cell_transcriptomes_using_MATQ_seq) · [Period Illumina vendor guide](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqdna/truseq-dna-sample-prep-hs-euc-15026488-c.pdf)

Supplementary MATQ-seq protocol step 5 adds a prepared TdT mix containing
terminal transferase, dCTP, buffer and water. The graph traces those
contributions to the same mix and identifies dCTP as the substrate for
the cDNA tail. Tail length remains variable.
[Published supplementary protocol](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.4145/MediaObjects/41592_2017_BFnmeth4145_MOESM227_ESM.pdf)

## Selection before 3NGAT24 conversion

The published detailed protocol, MOESM227 steps 7–8 (lines 104–113),
specifies column purification of the GAT27 amplification product and
200 ng of amplified cDNA as the input to 3NGAT24 conversion. The
workflow now shows an explicit mass selection before conversion.
The total purified yield and the fate of any untransferred stock
remain unassigned.
[Published supplementary protocol](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.4145/MediaObjects/41592_2017_BFnmeth4145_MOESM227_ESM.pdf)


## Double-sided size selection before dA tailing

The published Online Methods retain the first AMPure supernatant after a
0.75× bead addition. They add another 0.45× AMPure to that supernatant
(1.2× total), then discard the second supernatant. The recovered second
bead fraction supplies the end-repaired fragments for dA tailing. The
schematic preserves the blunt fragment ends through both selections.

## Final amplification primer stock

Both template-facing regions in the representative library copies use
the arms shared by the period TruSeq HT and LT families. The variant,
the complete PCR primer polymers, index sizes for the selected study
library, and the index acquisition settings remain open.
[Defining publication](https://doi.org/10.1038/nmeth.4145) · [Illumina Adapter Sequences v00](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf)
