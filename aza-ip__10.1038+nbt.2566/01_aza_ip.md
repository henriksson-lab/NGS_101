# Aza-IP

Khoddami and Cairns(2013), *Identification of direct targets and modified bases of RNA cytosine methyltransferases*, DOI https://doi.org/10.1038/nbt.2566 .

## Originals read

🟢 Cached PMC3791587 is an associated accepted manuscript (provenance17), not verified VOR. Read mechanism27–31, experimental description34–42, lysis/IP/fragmentation/extraction/library Methods82–100 and Fig2caption372. Publisher SI original MOESM18 PDF title/DOI, opening SupplementaryResult1 and validation-table identities were inspected; displayed tRNA/primer hits belong to MTase/bisulfite validation, not a sequencing-library adapter table. Mandatory complete-bundle scraper run, and relevant hits checked at those original source locations. Other SI figures/tables and result workbooks remain unreviewed. One capped pass; no absent-information conclusion or full publication applicability claim.

## Covalent trap and sequence signal

🟢 In RNA cytosine methylation catalysis, enzyme cysteine sulfur bonds to baseC6; 5-azacytidine substitution at ringC5 interferes with the normal release pathway. This is RNA5-aza-C trapping, distinct from a5-aza-deoxycytidine DNA assay. Tagged DNMT2/NSUN2 enrich associated RNA through IP and stringent washing. The source observes mainly reference-oriented C>G calls at enriched enzyme-target sites, with other base outcomes also present; it does not treat every cytosine or every m5C as converted to G.

🟡 Source Fig2f/g adapts a proposed ring-opening/release mechanism from earlier DNA-methyltransferase work to explain the RNA signal. That is explicitly a model, not a chemically proven universal pathway in this experiment. The local site helper records5-aza-C origin, initial enzyme-bound state, unassigned bond state after physical processing, and an explicitly inferred ring-open path. On that selected explanation, RNA pairs with first-strandDNA C and is reported as reference-oriented G after copying; the RNA residue is not physically guanosine. No deterministic target-enzyme identity or reaction yield is inferred from sequence alone.

## Local physical workflow

🟢 The graph begins with washed bead-bound IP RNP, not an invented metabolic-labeling reaction. Main experimental summary and detailed methods print different labeling durations (12h versus24h in described contexts); no single upstream duration is selected in this prefix. Fragmentation uses source Ambion reagent94°C5min, then ice/stop solution. The graph retains enzyme/bead-associated, released RNA and reaction products until the documented supernatant transfer. Bond cleavage/release efficiency is not assigned merely because the RNA can be sequenced.

Source collects/combines supernatant fractions within each replicate, ethanol-precipitates with GlycoBlue/sodiumacetate, washes, then Trizol-extracts RNA. The selected graph does not merge biological replicates or infer perfect removal of protein/adduct remnants. Remaining bead-associated material has an explicit unresolved fate rather than becoming automatic waste. Reaction and precipitation carrier material remains unquantified until physical extraction.

The period directional RNA library backend, exact RNA/cDNA ends, primer contacts and physical read geometry remain under review. The protocol is disabled. See the published recovery and library preparation review below.

## Bounded publication follow-up (2026-10-30)

Accepted-manuscript Methods100 explicitly supports RNA-adapter ligation → reverse transcription → PCR → AMPure cleanup → HiSeq2000 single-end50 sequencing. At the time of this preflight, the graph stopped at recovered RNA. A later implementation may use that positively stated route with unknown occupied polymers, but naming the endpoint does not satisfy the required `unreviewed_full_library` item or establish final-VOR equivalence. At that checkpoint, the defining final article, full historical directional-library scope and applicability of proposed processed-site chemistry remained unresolved; the detailed2014 follow-up is not assumed equivalent.

Retain the manuscript's literal accounting if extending the workflow: Methods84 prints6ml lysate plus18ml dilution buffer, calls it two-fold dilution and then specifies36 tubes of1ml. Methods96 prints1080µl supernatant plus40µl GlycoBlue and104µl acetate, followed by three346µl aliquots. These interfaces are unresolved; no corrected volumes are inferred. The source explicitly pools tubes within each replicate, not biological replicates together. GlycoBlue is an actual molecular carrier contribution.

The bounded preflight reread associated-manuscript Methods82–100 and ran the mandatory bundle scraper. One original was inspected; the prior published-SI scope was not expanded. No acquisition or model/build changes and no confirmed missing-information claim. The protocol was notes-only at that checkpoint.


## Directional library follow-up

The private preview now follows the Aza-IP recovered RNA through the associated manuscript's directional adapter ligation, reverse transcription, PCR and AMPure cleanup to the HiSeq 2000 single-end endpoint. The 50 reported cycles describe acquisition. The exact historical oligos and their positions are still unassigned.

The period Illumina *Directional mRNA-Seq Library Prep* experienced-user card is a candidate for resolving the library boundary. Its title and ligation-first procedure fit the account, but the article gives no version or complete list of bought reagents. The card does not identify which adapters were used in this experiment. The published Methods were subsequently reviewed below. The full text of the detailed 2014 protocol remains a follow-up original. No public sequencing reads were sampled.

## Associated supplement and period directional guide

The associated NIHMS463348 supplement's “Library preparation and
high-throughput sequencing” section independently supplies the same
order as the manuscript: ligate directional adapters to fragmented
RNA, reverse transcribe, amplify, and clean up with AMPure. It reports
HiSeq 2000 single-end 50 cycles. The graph now represents each operation
separately, preserves RNA in the first-strand preparation, and assigns
the 50 cycles to Read 1. The source does not establish the index
acquisition. [Associated article and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC3791587/)

The Illumina *Directional mRNA-Seq Library Prep* experienced-user card
prints the v1.0 pre-release designation. Pages 5–7 describe the
candidate 3′-then-5′ RNA adapter order, followed by a dedicated RT primer
and two PCR primers. Aza-IP's associated supplement cites the
procedure by name without specifying that revision. The graph keeps
ligation ends, primer footprints, exact stock identities, and adapter
occupancy unresolved. No product from the distinct RNA bisulfite assay
was used here.
[Illumina directional card](https://www.encodeproject.org/documents/570c06c7-644e-4046-bf9e-bf92b76aff9a/%40%40download/attachment/Directional-RNA-Seq-Experienced-User-Card.pdf)

The authors' 2014 protocol landing page exposes the abstract and figure
material but gated the full text in this pass. The final publication
Methods and exact historical chemistry remain open. No study reads
were sampled. [2014 detailed protocol](https://doi.org/10.1038/nprot.2014.014)

## Published recovery and library preparation

The published Online Methods confirm that the DNMT2 and NSUN2 Aza-IP
preparations pool the fragmented supernatants within each experiment, divide
each pooled preparation into three precipitation tubes, wash and redissolve
the three pellets, and recombine those solutions before Trizol extraction.
The private graph keeps the three precipitation fractions and their physical
rejects separate until the recovered fractions are recombined. The preview
draws the first tube as a representative path into the pool. The same
sections confirm the directional RNA-adapter ligation, reverse transcription,
PCR, AMPure cleanup and 50-cycle single-end HiSeq 2000 acquisition. The
101-cycle MEF bisulfite validation libraries are a separate route.
[Published article via Gale](https://go.gale.com/ps/i.do?id=GALE%7CA331007014&it=r&p=AONE)

The 2013 article names the historical Illumina preparation. Its exact revision,
the installed oligos and their contacts remain unresolved. The 2014 detailed
protocol remains unread. No public sequencing reads were sampled.

## Candidate 2010 Illumina ligation boundary

The [Illumina Directional mRNA-Seq Sample Preparation guide, 15018460 Rev. A, October 2010, pp. 19–20](https://www.bu.edu/iscf/files/2010/08/Directional_mRNA-Seq_SamplePrep_Guide_15018460_A.pdf#page=19)
names the v1.5 small RNA 3′ adapter and truncated T4 RNA ligase 2 for the
first ligation. The preview illustrates the inferred activated adapter 5′
end and eligible RNA 3′ hydroxyl, then the locally sealed junction. The
guide subsequently uses the SRA 5′ adapter with ATP and T4 RNA ligase.
The 2013 Aza-IP article names the directional procedure without specifying
the guide revision. The study's occupied ends, adapter sequences and
upstream end-healing steps remain unresolved.

## Candidate RT handoff and PCR reagents

The October 2010 Illumina guide describes taking an aliquot of the completed
ligation, annealing the SRA RT primer, and adding SuperScript II afterward.
It specifies GX1 and GX2 with Phusion for the following amplification. The
private preview shows the aliquot and primer annealing as inferred stages.
The first-strand reaction uses the primer carried through annealing and
retains the RNA template. The guide stores the remaining ligation stock,
while the study leaves that stock's fate unassigned. The study also leaves
the exact guide revision, oligo orders and occupied contacts open.
[Illumina directional guide, pp. 21–23](https://www.bu.edu/iscf/files/2010/08/Directional_mRNA-Seq_SamplePrep_Guide_15018460_A.pdf#page=21)

### RNA–cDNA pairing after reverse transcription

The associated supplement (NIHMS463348 supplement 1, Library preparation
and high-throughput sequencing, text line 67) identifies reverse transcription
after directional adaptor ligation. The first-strand panel shows an inferred
paired RNA–cDNA insert window for a copying product. The adjacent RNA adapters
remain visible. The drawing leaves the cDNA termini, retained primer sequence,
adapter-derived cDNA intervals and occupied PCR contacts unassigned.

## Conditional v1.5 adapter ligation

The period directional RNA guide names the v1.5 small RNA 3′ adapter.
Illumina's legacy oligo table gives its DNA body, 5′ rApp activation
and 3′ ddC block. The private workflow shows that reference adapter
beside the eligible RNA 3′ hydroxyl, then preserves the block on the
ligated product. The exact Aza-IP kit revision, 5′ adapter occupancy
and later primer contacts remain open.
[Illumina directional guide, pp. 19–20](https://www.bu.edu/iscf/files/2010/08/Directional_mRNA-Seq_SamplePrep_Guide_15018460_A.pdf#page=19),
[Illumina legacy oligo table, p. 36](https://studylib.net/doc/18346262/illumina-adapter-sequences)

## Conditional SRA RT primer contact

The associated NIHMS463348 supplement, library preparation paragraph,
delegates to Illumina’s directional method. Illumina directional guide
15018460 Rev. A names the SRA RT primer at the next step. Llorens et al.
2013, “Illumina miRNA sequencing,” prints an independently used SRA RT
primer sequence. Its 20 bases pair exactly with the corresponding
v1.5 3′ adapter suffix. The inferred reference now shows that contact
and the primer retained in the first cDNA as it copies toward the insert.
The independent study uses a different adapter order, so this is a
compatibility reference. The Aza-IP primer order and kit revision remain
unassigned. The published supplementary Table 3 gives separate substrates
for the methyltransferase assay.
[Independent SRA RT primer example](https://pmc.ncbi.nlm.nih.gov/articles/PMC3680220/)

## Matched NSUN2 library deposit

GSE38957 links the human NSUN2 anti-V5 IP replicate GSM1083883 to
SRX237715. The sample record's Extraction protocol identifies fragmented
IP RNA and names the Illumina directional mRNA-Seq preparation without a
catalogue number or revision. Its Instrument model is HiSeq 2000. NCBI
RunInfo for SRX237715 has one row, SRR727006, with LibraryLayout SINGLE and
avgLength 50. This corroborates the Methods readout for that replicate.
The record does not assign index acquisition or adapter and primer
contacts. [GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1083883)
[NCBI RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX237715)

The publisher record for the 2014 detailed protocol exposes the abstract and
supplement scope. The supplementary figure and tables describe construct
preparation and do not provide evidence for the selected RNA library.
The full Methods and applicability to the original library remain open.
[2014 publisher record](https://www.nature.com/articles/nprot.2014.014)

🟡 Illumina Directional mRNA-Seq Rev. A recommends a 1 µL Bioanalyzer validation aliquot after its final cleanup. The private Aza-IP schematic shows this guide step conditionally. The study does not establish that it used the same QC allocation or guide revision.

## Source follow-up

Published MOESM19 is a downstream human DNMT2/DsRed signature and enrichment workbook. It does not assign adapter or sequencing primer geometry to the selected NSUN2 IP library. The historical directional mRNA library procedure and exact study polymer assignment remain open.

### Directional library amplification mixture

Illumina's directional mRNA-Seq Rev. A guide p. 23 prepares one amplification mixture containing GX1, GX2, Phusion, buffer and dNTPs. The schematic now follows those co-present contributions into PCR. This is a comparator for the kit family named by the authors. The exact study revision and occupied primer geometry remain open. [Illumina Directional mRNA-Seq Rev. A](https://www.bu.edu/iscf/files/2010/08/Directional_mRNA-Seq_SamplePrep_Guide_15018460_A.pdf#page=23).

### Checkpoint 3720 source follow-up

Publisher workbooks MOESM20 and MOESM21 supply downstream DNMT2 and mouse comparison results. MOESM22 documents the selected human NSUN2 and IgG data comparison downstream of the library preparation. Native adapter assignment and primer contacts remain open. [Published supplementary workbooks](https://www.nature.com/articles/nbt.2566#Sec17)

## Reference validation measurement

Illumina Directional mRNA-Seq guide 15018460 Rev. A, p. 27, traces the reserved aliquot to a DNA-chip measurement on an Agilent 2100 Bioanalyzer. The conditional workflow now separates the submitted aliquot from its measurement and keeps the sequencing stock off that measurement branch. The historical study kit revision and native oligo contacts remain unassigned.
[Illumina guide, p. 27](https://www.bu.edu/iscf/files/2010/08/Directional_mRNA-Seq_SamplePrep_Guide_15018460_A.pdf#page=27)

## Directional reference 5′ adapter contact

The directional guide 15018460 Rev. A lists the SRA 5′ Adapter, and the manufacturer’s obsolete v1/v1.5 table prints the RNA order. The selected reference substrate uses the adapter’s 3′ hydroxyl and an eligible RNA 5′ phosphate. The cut ends actually present in the study, kit revision and native ligated sequence remain open.
[Directional guide](https://www.bu.edu/iscf/files/2010/08/Directional_mRNA-Seq_SamplePrep_Guide_15018460_A.pdf) · [Illumina v1/v1.5 orders](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)

## Study-specific PCR order evidence

Online Methods and Supplementary Methods describe directional Illumina ligation, reverse transcription, PCR and AMPure cleanup. The candidate directional guide 15018460 Rev. A lists GX1 and GX2 in its PCR master mix, while Illumina’s Small RNA v1/v1.5 oligo table labels its PCR orders Small RNA PCR Primer 1 and 2. These originals do not establish an identity map between the pairs. The exact matched sample/run remains GSM1083883/SRR727006. Its metadata give the layout and read length, with no GX order or evidence for an occupied junction. An applicable directional reagent list identifying the GX orders or the study's library record would be needed before assigning a native PCR product. No reads were sampled.
[Study Online Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3791587/pdf/#page=9) · [Directional guide](https://www.bu.edu/iscf/files/2010/08/Directional_mRNA-Seq_SamplePrep_Guide_15018460_A.pdf) · [Vendor oligo orders](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)

## Independent GX order and contact comparison

Llorens et al. print GX1 and GX2 under those names for their legacy miRNA-seq preparation. The 21-base GX2 footprint pairs to a first-strand cDNA that has copied the full reference SRA 5′ adapter. GX1 pairs on the resulting reciprocal copy through the copied SRA RT primer. The two checked contacts now appear as a separate compatibility view. This original supplies explicit same-name orders in another study. The Aza-IP lot, exact primer orders and native PCR product remain unassigned.
[Llorens et al., Illumina miRNA sequencing](https://pmc.ncbi.nlm.nih.gov/articles/PMC3680220/)

## Daughter duplex of the legacy comparator

The two checked GX contacts from the Llorens study now yield a separate representative daughter duplex. Both primer-derived ends and the symbolic RNA-derived interval survive in the comparison. The Aza-IP graph leaves the native stock and product unassigned.
[Llorens et al., Illumina miRNA sequencing](https://pmc.ncbi.nlm.nih.gov/articles/PMC3680220/)

## Reference GX part numbers

The Illumina Small RNA v1.5 guide 15002615 Rev. E identifies GX1 as part 1000591 and GX2 as part 1000592. The contemporaneous directional guide names both in its PCR mixture, and the independent sequence-bearing miRNA study documents matching reagent names. The preview identifies the reference stock numbers. The 2013 Aza-IP kit revision and native order provenance remain open.

## Legacy single-read primer contact

Illumina Directional mRNA-Seq Rev. A, p. 1, specifies single-read flow
cells and the Small RNA sequencing primer. The Illumina legacy oligo
table gives that primer’s order. The full primer pairs across the
GX2-derived junction and the entire 5′ adapter on the reciprocal
daughter in the conditional reference duplex. This places the next
copied base at the RNA-derived insert. The 2013 study’s primer
occupancy and exact kit revision remain open.
[Historical guide](https://www.bu.edu/iscf/files/2010/08/Directional_mRNA-Seq_SamplePrep_Guide_15018460_A.pdf#page=3) ·
[Illumina legacy oligo orders](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)
[Illumina v1.5 guide, pp. 8–9](https://www.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_legacy/SmallRNAv1.5_SamplePrep_Guide_15002615_E.pdf#page=9)

## Publication hold retained (2026-12-20)

The `unreviewed_full_library` hold stays. The published version of record
(https://doi.org/10.1038/nbt.2566) is paywalled from this host, and the Gale
extra-source URL only returns Gale's institution-finder page. That page was
cached as `i.do`, but it is not the article. Under the 2026-12-20 rule, the
PMC3791587 accepted manuscript cannot substitute for it. The authors' 2014
detailed protocol (https://doi.org/10.1038/nprot.2014.014, PMID 24434802) has no
PMC copy. Once the published Online Methods are read, the Illumina Directional
mRNA-Seq adapters and primers can be drawn from vendor references as inferred
standard chemistry.
