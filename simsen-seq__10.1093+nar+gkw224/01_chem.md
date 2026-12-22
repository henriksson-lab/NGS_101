# SiMSen-Seq

DefiningDOI[10.1093/nar/gkw224](https://doi.org/10.1093/nar/gkw224). The finished schematic follows the restoration review at the end of this note; it is not an accepted absence audit.

## Selected plasma TP_4 library

The preview now uses TP_4, the 88-base TP53 amplicon explicitly marked in
Table S1’s Plasma 5-plex column. The prior TP_2 model below was a different
study-panel example. The exact UCSC hg19 plus-strand response for
chr17:7,578,173–7,578,260 matches both published TP_4 primer footprints.
The inferred library uses this reference interval. The actual sample
allele, sample index assignment, acquisition mode and index cycles stay open.
The 12-base Read 1 molecular identifier supports consensus among copies of
the target. The separate six-base index identifies the library.
[Defining Results and Table S1](https://doi.org/10.1093/nar/gkw224) ·
[Exact hg19 interval](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr17;start=7578172;end=7578260)

## Selected sources

PublishedPMC4914102 Methods65–75,Results79–93/Fig1; publishedTableS1File008workbook universalprimers/selectedTP2row; File006SIcaptionsS1–S3. Mandatory bundle oligo scraper run; selected source strings/modifications checked at original locations.

## Known preparation boundary

Hairpin-protectedN12 molecularbarcoding inthreePCRcycles; TE/protease65°C then95°C,physical10µLtransferintoQ5libraryPCR18–30cycles;36µLcleaned0.83–1xAMPure,FragmentAnalyzerQC,full-run lane multiplexing and MiSeq/HiSeq SE or PE150.

## Source limits

Maintext reports hairpinTm74.0±0.3°C butFig1caption70.01±0.24; retainboth anddonotfit/predictfoldingtemperature. Full molecular products, unreviewed linked originals and source-specific read geometry remain explicit; no perfect yield/affinity/purity or absence claim. Detailed model and verification record follow this source-first note.

## Source sequence construction and physical graph

TableS1 specifies a universal forward component beginning with canonical Read1 sequence plus5′GG, thenN12, thenAT and the14nt closing stem. The left14nt is `GGACACTCTTTCCC`; the closing stem is computed by reverse complement as `GGGAAAGAGTGTCC`. The table's locus primer is appended as a3′overhang. The local constructor validates stem complementarity with neutral `hairpin.Hairpin`, rejects a wrong barcode width, and preserves the source target arm outside the stem. It does not predict folding occupancy or mispriming at a temperature. The generic partial input represents an unassembled target family, not an invented full manufactured primer. The TP2 target row is used only in a sequence-construction/source-transcription check.

The graph begins with source gDNA or cfDNA; extraction and any input-specific shearing remain outside this chosen barcoding entry. Three AccuPrime cycles generate new barcoded DNA while original input/unused primers remain. Adding20µLTE/protease digests Taq at65°C15min;95°C15min follows. Neither step physically removes DNA or proteolysis remnants.10µL is allocated to the40µLQ5 reaction, with an explicit unresolved remainder. PCR2 uses its distinct slow80→72→76°C ramp, adds library arms/sample index and generates new copies; molecular consensus remains computational.36µL goes to0.83–1.0×AMPure depending amplicon length, with other PCR material kept separate. A FragmentAnalyzer analytical aliquot is separate from the production library. Full-run libraries were multiplexed per lane, with the loaded contribution kept distinct from any remaining pool. The Methods identify no selected TP_2 mode or normalization procedure.

Source acquisition includes low-depth MiSeqNanoV2SE150 and full MiSeq/HiSeq2500SEorPE150. Exact cohort allocation, full target/library products, primer landing, historical kit details and directly linked barcoding predecessors remain unreviewed. N12 source molecule identifiers and6nt sample indexes have separate structured features; no perfect one-barcode-per-original efficiency is predicted.

The originalFig1p4 was rendered: the example curve shows74.1°C and plotD clustersnear74°C, while its caption prints70.01±0.24°C; Results text prints74.0±0.3°C. Both locations are retained on the private preview. No source value is silently repaired or used to fit a folding calculation. Safe-SeqS appears as a comparison/control universal primer in TableS1; similarity alone does not authorize a full inherited recipe or documented ancestry edge.

TableS1 also explicitly notes noGGstabilizer forSMA_1/SMA_4 and threeGs forSMA_2. The displayed standardGGcomponent and `StandardProtectedPrimer` constructor do not stand in for those variant orders. Their full bodies and pool allocation remain unassembled; no universalGGrequirement is imposed on every study target.

## Bounded source/model corrections, 30 October 2026

The closed two-original review checked published main67–75 and TableS1 universal/TP_2 orders, with mandatory bundle scraping repeated. Source AccuPrime PCR and Q5 library PCR are now explicit typed reactions, with unassembled geometry rather than generic molecule-changing operations. Actual AccuPrime enzyme/BufferII contributions are declared without assigning an undocumented nucleotide formulation. One actual Q5 MasterMix supply yields copresent polymerase/nucleotide/buffer component views, not additional independent doses.

The protease/TE addition is an actual source contribution, thermal inactivation is not physical DNA purification, and the10µl/36µl transfers retain separate stocks. PCR2's library class propagates through physical cleanup and analytical allocation to pooling because published main69 explicitly calls its products sequencer-ready. No concentration-normalization recipe is asserted: the source clean-library handoff retains unassembled pre-pooling workup. A literal independent source inventory replaces graph-node enumeration.

The original `unassembled` requirement remains uncovered. Full source panel/variant orders, target molecules, PCR products and acquired primer/index/read geometry remain unassembled; a standardGG primer component or sourceTP_2 arm is not all manufactured target mixtures. No modern kit or sample-index membership fills those unknowns. Sixteen focused checks pass, but source-known class typing is not molecular reaction validation or a publication-ready full assembly. No missing-information claim is accepted.

## Representative TP_2 PCR handoff

Table S1 gives both target-specific TP_2 arms and a 139-base target interval. The private model shows one representative duplex with a symbolic internal target and the standard GG forward ordering. The barcoding PCR introduces both universal arms. The resulting duplex retains the 12-base molecular barcode and passes through treatment and aliquoting into the library PCR, where both universal primer footprints are computed.

## Indexed TP_2 product and reference readout

In Supplementary Table S1, TP_2 is a human TP53 amplicon. The same
table prints both Illumina PCR2 oligos, the sequencing primer and
the index primer. The representative PCR2 product has the
primer-derived flow-cell arms and the six-base sample-index
window. It retains the separate 12-base molecular barcode
through PCR2 cleanup. The private preview checks both printed
sequencing primers on that duplex. The acquired index-cycle
mask, selected index member, other target assemblies and
historical sequencing setup remain open. No reads were sampled.
[Defining SiMSen-Seq and Supplementary Table S1](https://doi.org/10.1093/nar/gkw224)

### Common first read across the full-run schedules

The published Sequencing Methods state 150 bases for full runs sequenced in either single-end or paired-end mode on MiSeq or HiSeq 2500. Read 1 therefore has source-backed length in both schedules. The exact mode of the representative TP_2 pool and the acquired index cycles remain open. The low-depth MiSeq Nano check is a separate route. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4914102/)

### Checkpoint 4300 source follow-up

The published Sequencing Methods state that the full libraries were multiplexed per lane. The preview preserves the visible selected TP_2 duplex as one contribution to this pool and at subsequent allocation. The individual pool members and acquired index cycles remain open.

## Restoration review — 2026-12-20

🟢 Re-read the published PMC4914102 Methods (barcoding and library construction, sequencing and sequence analysis), the hairpin-design Results with Figure 1, Supplementary Table S1 (File008), the supplementary figure legends (File006/File007) and Table S2 (File009). The library Methods cite no procedural predecessor or kit protocol. Safe-SeqS (ref. 20) is a comparator that the authors could not reproduce, and Schmitt et al. (ref. 19) is cited only for conceptually similar consensus analysis. AMPure XP is used per the manufacturer's instructions at the stated ratios. File007 and File009 add no library chemistry.

🟡 The page follows TP_4 as one representative of the Table S1 targets that share the same route. Standard Illumina read and index primers are drawn on the final library under the 2026-12-20 standard-chemistry rule.

🔴 Not reported per sample: other target arms in a given pool, the SMA1/SMA4 no-GG and SMA2 GGG forward-primer variants in use, the sample-to-index allocation and the single- or paired-end mode of the TP_4 pool. These are open study values.

⚠️ Published discrepancy: the Results give the hairpin Tm as 74.0 ± 0.3 °C (PDF text line 193), while the Figure 1D legend gives a mean of 70.01, SD ± 0.24 for the same 36 primers (line 253). The model uses neither value; it is declared as a `SourceDiscrepancy` on the barcoding PCR and shown on the page.

The graph items `native_target_assignments` and `native_read_register` are covered as `excluded` with this review as their reason. The page carries the finished-schematic marker. The readout follows the graph-derived workflow, and the PCR programs, protease dose and AMPure ratio are reaction conditions rather than step labels.
