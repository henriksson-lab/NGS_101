# m6ACE-seq

Defining original: https://doi.org/10.1038/s41467-019-13561-z

Koh, Goh and Goh (2019), *Atlas of quantitative single-base-resolution N6-methyl-adenine methylomes*.

🟢 Published original `s41467-019-13561-z_PMC6904561.xml.txt`, Results39–44, discussion130 and Methods168–170; Supplementary Data1 original workbook `MOESM4_ESM.xlsx`, named methylated-spike and library-oligo rows; original `MOESM3_ESM.docx` opening source-file index. The JATS identifies a non-manuscript published article. Other supplements/result workbooks were not chemically reviewed. Full-bundle oligo scraper run after retrieval; relevant workbook hits checked at their source rows.

The distinguishing operation is antibody/UV protection from 5′→3′ XRN1. The source single-m6A spike places m6A at position21 and reports retained RNA starting exactly at m6A: upstream nucleotides are digested, the protected nucleotide remains. This is a selected protected-substrate event; the model does not predict crosslink efficiency, off-target protection or digestion completeness.

## Oligos as printed

🟢 Supplementary Data1: 3′ DNA adapter `/5rApp/TGGAATTCTCGGGTGCCAAGG/3ddC/`; RT primer `GCCTTGGCACCCGAGAATTCCA`; 5′ RNA adapter `GUUCAGAGUUCUACAGUCCGACGAUCNNNNNNNB`. The final B restricts the eight-base UMI; it is not N8. Its identifier role is structured locally.

The terminal ddC is an additional cytidine nucleotide with no 3′OH. Its C participates in the template: the RT primer is computed as the reverse complement of the adapter body plus terminal C, including the G that pairs with ddC. The original adapter retains its blocked end when used as a template. The local adapter object preserves nucleotide identity, sugar and blocked-end chemistry; it is not reduced to an annotation discarded by sequence arithmetic.

🟢 Methylated spike: `UCUCCUUAGUAGCUCCUAAGm6AUCGUCGAGUUACACGACGACAUUGUUCCGACUGACG`. It is added already 3′-ligated after the bulk RNA adapter cleanup. The inspected workbook does not specify its starting 5′end; the model does not silently apply the earlier bulk PNK workup to this separately added spike. Synthetic event tests explicitly supply the required 5′phosphate condition.

## Source reaction order and local boundary

🟢 Methods170: poly(A) selection; fragment120–150nt at70°C7.5min; T4PNK37°C30min then ATP/30min; 3′adapter ligation by truncatedT4RNA ligase2 in ATP-free buffer25°C2h; AMPure; add preligated spike; anti-m6A overnight4°C; UV254nm six0.15J/cm² exposures; set aside1% input after UV; capture remaining sample with proteinA beads; wash; XRN137°C1h; wash; proteinaseK50°C1.5h; ethanol; 5′RNA adapter ligation16°C16h; SSIII50°C1h; PhusionHF14 cycles with named TruSeq PCR primers; NextSeqPE75.

The graph now covers actual shared RNA preparation, the UV-aliquot array and both input and enriched DNA-library producer paths. Released nucleotides remain molecular material until the washes. Proteinase treatment does not assert perfect removal of crosslink remnants. The actual post-UV 1% input split is represented as its own retained library branch. RT RNA degradation is not borrowed from the separate RT-qPCR validation assay.

## Readout, open work and ancestry

🟢 The protected RNA 5′end provides a read-start signal, distinct from miCLIP mutation/truncation mapping. Quantitative recovery requires calibration/input normalization, not a universal site-detection probability. The source also maps m6Am; intact-cap/XRN1 geometry is outside this ordinary5′p event model.

🟡 The modeled libraries show the inferred TruSeq Small RNA primer family on the published adapters. Occupancy, the actual ordered index and the full loaded sequencing primers remain open.

Ancestry suggestion: source Results39 explicitly cites the earlier DNA6mA antibody/crosslink/exonuclease strategy (ref31, DOI10.1093/nar/gky1104). Scope is the protection strategy; transferring DNA chemistry or adapters is not justified. The predecessor has not been independently read in this capped pass. Similar small-RNA adapter motifs do not establish derivation from any catalogue protocol.

## Bounded complete-preparation model

The same closed published Methods 170 and Supplementary Data 1 support the
actual upstream and downstream material stages. No DNA predecessor recipe or
modern TruSeq constructor was imported. Bulk RNA end treatment precedes its
activated DNA-adapter ligation and cleanup. The methylated spike is added
already 3′-ligated afterwards; its starting 5′ end remains unassigned, so the
earlier bulk PNK treatment is not retroactively applied to that spike.

Actual 50 µl pre-UV aliquots are represented as a first aliquot and an additional
aliquot collection, with exact count and final-partial-portion geometry
unassigned. They receive the source six UV exposures as distinct physical
classes and are recombined after treatment. The subsequent physical split
retains 1% input and 99% material for capture/XRN1. The input branch does not
inherit enriched-branch Protein A capture or exonuclease treatment.

Actual BSA-blocked Protein A preparation, molecular BSA/SDS/PEG contributions,
wash fractions and soluble digestion products retain physical provenance. Both
branches continue through proteinase recovery, ethanol precipitation, RNA5
ligation, SSIII and source RT stop. RT supply components and Phusion master-mix
components come from their own actual supplies without duplicate doses or
invented stock packaging. The earlier model left the TruSeq primer bodies open. Fourteen-cycle PCR, AMPure purification, PE75 loading and stock
remainders complete the source-qualified DNA producer paths. No extra library
QC aliquot or pool between controls is invented.

A narrow source-format exception preserves the physical terminal ddC nucleotide
that the generic source parser omits. Whole modified source-order checks and
the RT primer computed across that additional C verify its identity. The
original template's blocked end is not propagated into PCR copies. N7B is the
source-constrained eight-base UMI, not N8.

Normal publication checks pass. Whole occupied transcript/adduct molecules,
crosslink remnants, protection efficiency and read-primer landing remain
unassembled. The selected protection event requires an explicitly eligible
5′-phosphate/crosslinked substrate; it does not make all unknown spike molecules
eligible or predict global recovery. Source m6Am/cap geometry remains outside
that selected ordinary 5′-phosphate event.


## 2026-11-17 — visible antibody-protected degradation and library construction

🟢 Re-read published PMC6904561 Results39, Methods170 and analysis174;
read SupplementaryData1/MOESM4 Sheet1 actual adapter, RT-primer, UMI and spike rows.
Mandatory scraper rerun. Two originals inspected in this bounded pass, not a
complete source-absence audit.

Eleven visible molecular steps now follow polyA preparation, bulk PNK, activated
DNA3-adapter ligation, later spike addition, antibody/UV treatment, postUV input
allocation, ProteinA/XRN1 enrichment, physical washes/proteinase recovery, RNA5
ligation, SSIII and source14cycle PCR/PE75 acquisition. The selected bulk5′P
protection class retains the methylated A while upstream degradation products
remain copresent until washes. No RNA-base deletion is invented. Input remains
postUV and bypasses the enriched ProteinA/XRN1 branch; the later preligated spike
does not inherit earlier bulk PNK or a silently assigned5′phosphate.

🟡 Conditional intact-adapter/productive-copy cores use unassigned biological RNA.
The full source RT primer includes its initialG paired to the additional terminal
ddC nucleotide. A blocked cytidine remains a template base, unlike a non-nucleotide
C3 spacer; its chemical dideoxy block is not copied to new DNA. The constrained
N7B eight-base UMI feature is preserved in the copied core, with complementary
placeholder notation retaining the same source identity rather than concrete
base calls. It is not changed to unrestrictedN8. No source-unstated RNaseH step is
inserted after SSIII.

Whole occupied biological molecules, protection/copy yields, residual peptide
geometry, spike-end eligibility and actual full PCR/index/run-primer polymers
remain unassembled. Reported first-eight Read1 UMI handling and PE75 are kept
separate from the unassigned index acquisition programme. No final physical
control pool, perfect purification or extra QC allocation is invented.

## Adapter junction and delegated cloning sources

🟡 The RNA5 ligation now shows the selected reactive 3′ end of the source adapter and the sealed adapter-to-RNA junction in each physical producer path. The adapter's N7B remains the same structured UMI. Cap geometry, the separately supplied spike's starting 5′ end and the distribution of ligation products remain unresolved.

The published 3′-ligation Methods cite Goh et al. (2014, ref. 47) and Goh et al. (2015, ref. 48). The 2015 paper's “Small RNA cloning” section delegates cloning to the 2014 paper after its own size selection. The 2014 “sRNA cloning and csRNA cloning” section in turn delegates standard small-RNA library cloning to Malone et al. (2012). The CIP and TAP additions belong to the 2014 csRNA branch. m6ACE-seq locally specifies its own activated adapter, ligase, buffer, incubation and cleanup. The selected source governs the activated-adapter ligation. The TruSeq PCR family is inferred from the source-named primers and their compatibility with the printed oligos. [Goh et al. 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4015493/), [Goh et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4441051/)

Review the linked Malone protocol for any applicable residual preparation detail in a later pass. The Poly(A)Purist Mag kit instructions explicitly invoked in the defining Methods need a separate focused review. [Malone et al. 2012](https://doi.org/10.1101/pdb.prot071431)

## Post-RT material carried into library PCR

The version-of-record PDF's m6ACE-seq Methods and Supplementary Data 1
(MOESM4, oligo rows 12–14) support carrying the adapter-defined first-strand
reference through the RT heat stop into PCR. The graph now shows the
productive cDNA core and the original adapter-bearing RNA in both input
and enriched preparations. The two strands are shown separately because
their association after the heat step was not assigned. The original
terminal ddC is retained on its source strand; the cDNA carries the
corresponding primer base. The conditional view preserves the N7B UMI.
The compatible RP1 and RPI contacts are described below. The actual primer stocks and occupancies remain open.

### Primer annealing before reverse transcription

The published library preparation anneals the RT primer to the recovered
adapter-bearing RNA before adding SuperScript III. The input and enriched
branches now show this contact separately, then carry each annealed
preparation into reverse transcription.
[Published library preparation Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6904561/)

## Inferred TruSeq Small RNA finishing and paired readout

The published Methods specify TruSeq PCR primers. Supplementary Data 1 gives the
matching RA5 and DNA3 bodies and the exact RT primer. Illumina's 2015 TruSeq
Small RNA table prints RP1 and the RPI family. The selected model follows the
20-base DNA3 body and the 21-base RP1 binding site across both the enriched and
input reactions. RP1 adds P5 and copies the N7B, the RNA-derived insert and
DNA3-derived region to its daughter. The copied terminal C is present on that
first daughter. RPI anneals on the DNA3 body upstream of the copied C, adds P7
and an index, and defines the final duplex without the copied terminal C. The
original ddC block stays on the adapter template.

The compatible Read 1 footprint ends immediately before N7B. In the illustrated
protected class, the next biological base after N7B is the retained A. The
compatible RPI-side Read 2 footprint enters the opposite insert end. The analysis
trims a complementary UMI in Read 2 if the read extends that far. The displayed
six-base i7 family is a physical feature of this inferred architecture. The study
leaves the selected index sequence, index acquisition and full loaded primer
orders open.
[Illumina Adapter Sequences #1000000002694 v00, p. 18](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf#page=18)
