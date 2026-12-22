# CeU-seq

Defining original: https://doi.org/10.1038/nchembio.1836

Li et al. (2015), *Chemical pulldown reveals dynamic pseudouridylation of the mammalian transcriptome*.

🟢 Publisher SI original `nchembio.1836_41589_2015_BFnchembio1836_MOESM157_ESM.pdf`: title/DOI; FigS2(b) original rendered pageS10 and caption916–922; FigS3 caption928–935; Supplementary NoteS21–S22 (N3-CMC synthesis). Full-bundle scraper run. Its modified oligo hits are SCARLET/validation reagents in Tables1–4; no library adapters were inferred from them. Other tables/figures and result workbook not fully inspected.

## Source-supported selected event

🟢 Original FigS2(b) labels N3-CMC and DBCO–biotin. The selected Ψ-containing model probe gains an N3-CMC adduct and then a biotin–CMC adduct after click conjugation; the U/I probes are controls. Both reacted and unreacted RNA bands are visible. The module therefore preserves native residue identity/backbone and leaves reaction fractions unassigned. It does not interpret the diagram as stoichiometric conversion or generic absence of cross-reactivity under other conditions.

The DBCO reagent supports the pictured azide-click handle; no copper catalyst is invented. N3-CMC chemical synthesis was read in NoteS21–S22, but no synthetic route to the sequencing adapters is asserted. The local graph covers two selected probe-reaction events only; free reagent/unreacted fractions are not designated physical waste without an inspected separation.

🟢 FigS3 caption reports chemical pulldown enrichment and elevated read endings before U bases. A caption is insufficient to reconstruct all capture/wash/elution, library adaptation and RT-termination geometry. The graph therefore stops after click labeling with an unresolved downstream boundary. Exact buffers/conditions, order within actual preparative workflow, read layout, identifiers and PCR remain unreviewed rather than absent.

## Open work and ancestry

Inspect the procedural sources linked by the defining Methods and reconcile the relevant SI figures. The protocol is disabled pending a source-backed connection between the enrichment workflow and the production library.

## Bounded unlinked-page adjudication: source hold

The 30 October 2026 read-only pass revisited only the same published SI
Fig. S2–S3 captions (text 916–935), alongside existing source-review and external
manifest bookkeeping. No main request, authorization retry, workbook source
reading or new reference/vendor original was performed. The existing manifest
records `(manual) nchembio.1836 full text` at the defining DOI; the source
review records the actual earlier publisher authorization failure. Those are
concrete availability records, not claims that the publication lacks a recipe.

The current two-event graph still has no sequencing terminal and retains an
uncovered `unreviewed_conditions` input. Selected probe labeling/click chemistry,
chemical pulldown and read-ending signals do not establish the complete
preparative capture/workup, RT, DNA adaptation, PCR or read arrangement in
this scoped pass. Sequencing the clicked RNA or inventing kit finishing would
misrepresent that boundary. The model remains unchanged and private.

Further work requires source-supported actual library preparation, without
inferring it from SCARLET/validation oligos or declaring unreviewed information
absent. The clicked Ψ-containing RNA retains its residue and backbone; neither
biotin attachment nor a downstream reported RT event physically deletes it.

## Production-library evidence from the deposited wild-type sample

🟢 The authors' GSE63655 record for WT_Pulldown_Rep1 (GSM1554813, SRX768620) describes two poly(A) selections and rRNA depletion, followed by N₃-CMC labeling, carbonate treatment, DBCO–PEG4–biotin conjugation and streptavidin capture. Its library description names 3′ dephosphorylation, T4 RNA ligase 1 linker attachment, reverse transcription, denaturing PAGE, CircLigase II circularization, cut-oligo annealing, BamHI linearization, PCR and final gel purification. The author-deposited sample description gives a 50-base single-end protocol. [Deposited sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1554813)

🟡 The downstream portion of the private diagram follows the deposited circular cDNA intermediate. The local six-base duplex and resulting cDNA termini follow from the reported cut-oligo/BamHI operation and the enzyme recognition and cleavage site. The duplex view shows only the local binding window. [BamHI recognition and cut site](https://www.neb.com/en-au/products/r0136-bamhi)

The deposited sample delegates library construction to a modified iCLIP
method. The recovered defining Methods identify the cited author group
and report the study-specific orders described below. The private
workflow carries the BamHI-opened cDNA into PCR and records the
subsequent gel purification as a physical selection.

## Deposited library endpoint — 2026-12-04

The gel-purified PCR product now carries the reported single-end read role
for the selected WT pulldown sample. Its primer site and index acquisition remain
unassigned. The probe illustration and the selected circular-cDNA preparation
still show separate source-supported intervals pending review of the handoff and cited iCLIP procedure.
[Wild-type pulldown deposition](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1554813)

## Published site-call workbook review

The Springer MOESM158 workbook contains six visible sheets. The table
records their scope from the original workbook and the extracted columns.

| Worksheet | Contents |
| --- | --- |
| new ψ sites in rRNA | Transcript accessions, positions and replicate RT-stop-rate differences |
| ψ sites in human | Human transcript positions, stop-rate differences, regions and genes |
| PUS1 dependent ψ sites in human | Human positions and stop-rate comparisons between controls and the PUS1 knockout |
| Stress inducible ψ sites | Positions, stop-rate comparisons for control, hydrogen peroxide and heat shock, and response labels |
| ψ Sites in Mouse Brain | Mouse brain transcript positions, stop-rate differences, regions and genes |
| ψ Sites in Mouse Liver | Mouse liver transcript positions, stop-rate differences, regions and genes |

These sheets report site calls and analysis fields. They provide no ordered
library oligos or preparation steps. The other published supplement's
SCARLET and validation primers apply to separate assays. The physical preparation handoff and the applicability of the cited
König iCLIP procedure remain open. No public sequencing reads
were sampled.
[Published MOESM158 workbook](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnchembio.1836/MediaObjects/41589_2015_BFnchembio1836_MOESM158_ESM.xlsx)

## Recovered published library construction methods

The published Online Methods, under “Library construction,” report the
3′ RNA linker with a 5′ phosphate and 3′ puromycin, a phosphorylated
RT primer with the variable prefix `NNXXXXNNNN`, the cut oligo
`GTTCAGGATCCACGACGCTCTTCAAAA`, and both PCR primer orders. They
describe a modified iCLIP assembly and cite König and colleagues.
[Published article copy](https://www.researchgate.net/publication/278330874_Chemical_pulldown_reveals_dynamic_pseudouridylation_of_the_mammalian_transcriptome)

The private graph derives the 23-base pairing window from the printed RT
primer and cut oligo and places the new termini at the BamHI cleavage
position. It records both PCR orders. The full PCR precursor and occupied contacts still require review. The
cited iCLIP main methods and the remaining supplement dependency are
recorded below. No reads were sampled.

## From the recovered RNA to the cDNA circle

König et al. (2010), Methods “iCLIP analyses,” describes denaturing gel
selection, circularization, and BamHI reopening of RT-derived cDNA.
CeU-seq supplies its own oligo orders, sample barcode width, cleanup
and acquisition. The private workflow checks the 11-base CeU-seq RT
contact on the ligated RNA linker and carries the sample barcode and
selected first strand through gel recovery, circularization and
precipitation into BamHI reopening. The exact RT stop, upstream capture
handoff and PCR occupancy remain open. The linked König supplement
could not be retrieved via its PMC attachment on this pass. No reads
were sampled.
[König et al., iCLIP Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3000544/)

## Continuous production RNA-to-library route

The published Online Methods “CeU-Seq” and “Library construction,” corroborated by the author-deposited WT_Pulldown_Rep1 sample record, connect prepared poly(A) RNA to reverse transcription. The graph follows fragmentation, N₃-CMC labelling and carbonate treatment, biotin conjugation, streptavidin capture, phosphatase treatment, bead-bound 3′ linker ligation, the removal of excess linker, and RNA elution and precipitation. The visible linker carries the published 5′ phosphate and 3′ puromycin. The recovered preparation feeds the existing RT and circularization path. Figure S2 probe results remain a separate analytical observation. The sample description specifies a 50-base single-end protocol. The exact elution formulation, cited iCLIP supplement and native first-cycle PCR contacts remain open. No reads were sampled. [Published Online Methods](https://www.researchgate.net/publication/278330874_Chemical_pulldown_reveals_dynamic_pseudouridylation_of_the_mammalian_transcriptome) · [WT_Pulldown_Rep1 sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1554813)

The cited König iCLIP supplement (printed pp. 2–4) confirms the 3′-puromycin
linker, cut oligo and paired PCR primer orders. The CeU-seq primer prefix
and acquisition follow its own Online Methods and deposit. The private
view now computes the P5 contact on the opened strand and the P7 contact
on the selected first copy. Native occupancy and sequencing primer
geometry remain unresolved.
[Published iCLIP supplement](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnsmb.1838/MediaObjects/41594_2010_BFnsmb1838_MOESM21_ESM.pdf)

### WT pulldown archive length

The author-deposited WT_Pulldown_Rep1 sample GSM1554813 describes
50-base single-end sequencing and links to SRX768620. Its official
SRA run SRR1663494 reports single-end HiSeq 2500 acquisition with
3,804,945,576 bases across 74,606,776 spots, a mean of 51 bases per
spot. The graph records the two values and leaves exact cycle count
open. GEO supplies the sample barcode pattern NNNNTCGANN and
records removal of two initial bases during analysis. The physical
ordering on the complete library remains open. No reads were sampled.
[GEO GSM1554813](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1554813) ·
[Official SRR1663494 RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRR1663494)

### Independent check of the four library orders

The author-uploaded version of record prints all four orders in
Online Methods under “Library construction.” The linker paragraph
confirms the RNA strand's 5′ phosphate and 3′ puromycin. The
circularization paragraph prints the cut oligo and both PCR primers.
Joining the printed line wraps gives the four modeled sequences.
König et al.'s cited original iCLIP Supplementary Methods, printed
pp. 2–4, independently give the same four orders. These matches verify
the reagent sequences. Native occupancy and final library geometry
remain under review.

The private PCR view computes a representative duplex from the
second primer extension on the selected cDNA. It shows the two
primer-derived arms with the insert and sample barcode represented
symbolically. The production library and its sequencing contacts
remain open.

The author-hosted article could be inspected in the browser. The
download routes returned a ResearchGate 403, a publisher HTML response
or an expired certificate at the laboratory website. The standard fetcher recovered both
publisher and PMC copies of the cited iCLIP supplement in this
protocol's external source bundle. All four modeled orders now pass
the automated local text check against that original.
[CeU-seq version of record, Online Methods](https://www.researchgate.net/publication/278330874_Chemical_pulldown_reveals_dynamic_pseudouridylation_of_the_mammalian_transcriptome) ·
[Original iCLIP Supplementary Methods](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnsmb.1838/MediaObjects/41594_2010_BFnsmb1838_MOESM21_ESM.pdf)

### Checkpoint 3940 source follow-up

The published library paragraph specifies 8% TBE gel purification after PCR, distinct from the earlier 6% urea-PAGE cleanup. The preprocessing subsection separately identifies demultiplexing, trimming and removal of the two bases following the barcode. The selected archive mean and nominal 50-base single-end recipe remain separate, and the loaded sequencing primer remains unassigned. [Published Online Methods](https://www.researchgate.net/publication/278330874_Chemical_pulldown_reveals_dynamic_pseudouridylation_of_the_mammalian_transcriptome)

## Fate of the first-strand DNA and the reopened circle

Published Online Methods describe first-strand copying from the RNA linker
followed by denaturing gel purification, CircLigase II closure and opening
with BamHI at the cut-oligo-supported duplex. The picture now keeps the
original linker-bearing RNA beside the new cDNA before gel selection.
The isolated cDNA has a primer-derived 5′ phosphate and a 3′ hydroxyl.
Opening the modeled circle preserves its sequence and gives the selected
strand a new 5′ phosphate and 3′ hydroxyl. The local view marks the
four-base cut-oligo tail outside the paired region.

The mapped 5′ start one base 3′ of the candidate site contributes evidence
for native pseudouridine by comparison with the mock treatment. The
barcode and two trimmed bases describe acquisition and processing. The
sample reports 50-base single-end sequencing and the matching archive
stores 51-base reads. Native PCR and loaded sequencing contacts remain open.
[Published Online Methods](https://www.researchgate.net/publication/278330874_Chemical_pulldown_reveals_dynamic_pseudouridylation_of_the_mammalian_transcriptome) · [BamHI cut-site reference](https://www.neb.com/en-au/products/r0136-bamhi) · [SRR1663494](https://www.ncbi.nlm.nih.gov/sra/SRR1663494)

## PCR contacts and readout from the version of record — 2026-12-20

🟢 The Nature Chemical Biology version of record, Online Methods
“Library construction”, now cached in the source bundle, prints the
linker, barcoded RT primer, cut oligo and both PCR primers, the 8% TBE
gel purification and “Illumina Hiseq 2000 or Hiseq 2500 with single end
reads (50 bp)”. “CeU-Seq data preprocessing” demultiplexes by the inline
barcode and removes the two bases after it. Reference 46 is König et al.
(2010), whose Supplementary Methods give the same P5/P3 orders.
[Version of record](https://www.nature.com/articles/nchembio.1836)

🟡 Opening the circle at BamHI leaves the RT-primer handle
`AGATCGGAAGAGCGTCGTG` at the 3′ end of the cDNA. The terminal 19 bases
of the published P5 primer pair there. The terminal 20 bases of the
published P7 primer pair with the first P5 copy: the copied cut-site
handle followed by the RT-copied linker bases. Both library ends are
therefore computed from published sequences. The insert and RT stop
remain symbolic.

🟡 Read 1 uses the standard Illumina Read 1 primer site that the P5 PCR
primer supplies (vendor chemistry, inferred). It reads four random
bases, the four-base barcode at cycles {{= ceu_seq.sp.feature_spans(ceu_seq.protocol_graph().sequencing['loaded_cdna'].library, ceu_seq.protocol_graph().sequencing['loaded_cdna'].primers, {'Read 1': 50})[0].cycles }}, two random bases removed in
preprocessing, and then the cDNA stop end. This matches the GEO barcode
pattern NNNNTCGANN. The P7 primer has no index, so no index read
exists. The published 50-base recipe and the 51-base SRR1663494 spots
remain a recorded discrepancy. No reads were sampled.
