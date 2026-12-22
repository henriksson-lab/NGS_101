# RDIP-seq

Nadel et al.(2015), *RNA:DNA hybrids in the human genome have distinctive nucleotide characteristics, chromatin composition, and transcriptional relationships*, [published original](https://doi.org/10.1186/s13072-015-0040-6).

## Source scope

🟢 Published non-manuscript PMC4647656 main Results RDIP description and Methods202–216; published Additionalfile1 pp19–24, directional hybrid full protocol; published Additionalfile2 TableS4, plus inspected TableS3/S5 primer contexts. These three originals close the capped pass before linked methods. Original SIpp20/23 were rendered to verify printed quantities and ATP. The mandatory whole-bundle scraper returned18sequences in the published workbook; TableS3qPCR and TableS5bisulfite validation primers are not sequencing-library adapters. Automatically fetched bioRxiv020545v3 and duplicate attachments are excluded; published originals are available. No confirmed absence or complete two-reader source review.

The defining Results explicitly distinguishes RDIP from DRIP: sonication, RNaseI pretreatment and directional recovery rather than the older restriction-based non-directional preparation. This is also distinct from DRIPc's recovered RNA/RT route. Antibody specificity, RNA strand assignment and trans versus cis conclusions are source claims, not constructor guarantees.

## Preparation

🟢 Whole-cell nucleic acid salting-out: proteinaseK/SDS lysis overnight37°C, salt addition/centrifugation, ethanol hook recovery/wash, resuspension and phenol-chloroform. Source native hybrids, genomic DNA and other nucleic acids remain heterogeneous. Covaris sonication precedes RNaseI37°C1.5h; phenol-chloroform/ethanol and EB recovery follow. The reserved control is already sonicated and RNaseI-treated; it is not an untreated-cell sample. The local graph expands the IMR90 IP route and explicitly reserves the separate matched-input library obligation.

S9.6 binds3µg WCNA overnight4°C. M280 sheep-anti-mouse Dynabeads bind2h4°C; actual magnet transfer and three IP-buffer washes follow. ProteinaseK100µg37°C2h then60µg37°C1h precede bead disposal, phenol-chloroform supernatant extraction and Ethachinmate/ethanol recovery into40µlEB. Neither proteolysis nor affinity binding is treated as perfect purity or automatic disposal of all other classes.

## Directional library

🟢 Starting from the native hybrid, RNaseH, E.coli DNA polymerase/ligase, second-strand buffer and printed dUTP reagent act16°C2h. No ordinary RNA-seq first-strand RT is inserted. Original genomic DNA, newly synthesized dUTP-marked DNA and RNA/remnant classes are distinguished; exact replacement/priming and end geometry remain unassembled. T4DNApolymerase16°C10min/75°C20min/37°C15min precedes Zymo cleanup. End repair uses T4DNApolymerase/PNK/dNTPs/ligasebuffer+ATP1h at roomtemperature, then another cleanup. Source AddA step and Zymo cleanup precede TruSeq adapter/Quickligase15min at roomtemperature and cleanup.

UNG37°C15min then98°C10min precedes addition of Phusion,98°C2min and18PCRcycles98/60/72, final72°C10min. UNG base excision is distinct from disappearance of an entire strand. The local selected-event state retains AP-bearing copy classes, possible remaining uracil, free uracil and unresolved original-DNA/RNA-remnant recovery; heating records unresolved strand/fragment fates, not a purification. Final Zymo cleanup and Qubit/BioanalyzerQC follow. Gel extraction is a conditional response to detected adapter dimer, not an obligatory universal step. Source HiSeq2500 paired-end150 applies to RDIP; separate whole-transcriptome RNA-seq single-end100 is not substituted.


### Post-UNG amplification precursor

🟡 The cited [directional RNA-seq precursor by Parkhomchuk et al.](https://doi.org/10.1093/nar/gkp596)
explains why removing uracil from the copied strand before amplification can
retain direction while permitting the adapter-bearing original DNA to serve as a
template. RDIP begins with a native hybrid and modifies the older approach.
The predecessor's FC-102-1002 and PE-102-1002 library kits do not identify
the downstream TruSeq adapter and primers used by RDIP.

The schematic shows one inferred eligible adapter-bearing original DNA
strand in the post-UNG and warmed mixture. The processed copy, free uracil and
RNA-remnant populations remain explicit. This view gives the native PCR
substrate without assigning a sequence to either adapter-derived end or
predicting the amplification recovery of all molecules.

## Published discrepancies and unresolved notation

- SIpp20prints sonication200ng/ml, while the following RNaseI mix specifies100µl containing20µg. These imply different concentrations; the model does not normalize or choose a corrected value. Main describes400–600bp fragments versus SI approximately400bp.
- SIpp20lysis prints0.5mg proteinaseK alongside2.5µl of20mg/ml; the volume/concentration imply0.05mg. Exact lysis quantity remains ambiguous.
- SIpp22–23names AddAoverhangs but prints1mMATP5µl with exo-minusKlenow. Main reports adenosine tails. The operation remains opaque; no dATP substitution or established A-tailed molecule is invented.
- Main calls TableS4 adapter sequences, but that original worksheet supplies sample/index-number/index-sequence rows, not full joined adapters. It prints IMR90input index5 `ACAGTG(A)`, HEK293Tinput index6 `GCCAAT(A)`, HEK293TRDIP index12 `CTTGTA(A)`, IMR90RDIP index19 `GTGAAA(C)`. Parenthesized bases are preserved; their physical role, complete index width and acquired index cycles are not inferred or silently cropped.
- Main206 describes a dUTP-containing RNA strand. The model records dUTP-marked copied DNA and keeps original RNA separate; no UNG digestion of RNA is claimed. The published wording does not supply exact copying/AP-fragment geometry or prove complete strand removal.

## Remaining work

Historical complete adapter/primer polymers, second-strand nucleotide formulation and replacement geometry, actual tail reagent, UNG/heat/Phusion products and run-primer landing remain unassembled. The cited Parkhomchuk paper was reviewed for the directional amplification principle; its different kit and unreviewed linked oligo documentation do not establish the RDIP template sequence. Source reagents and other linked originals, residual recovery and independent source review remain open. All selected originals are available; there is no new manual retrieval request merely for unassigned experimental values. This remains a private incomplete operational model.


## Bounded publication review — 2026-10-30

S9.6 is an actual molecular binding partner, not an enzyme catalyst. The final source 12 µL eluate is explicitly allocated into separate 1 µL Qubit and 1 µL Bioanalyzer analytical fractions plus a 10 µL sequencing stock. Analytical aliquots do not return to the library. A selected contribution from that sequencing stock reaches the physical library handoff, with an untransferred stock remainder; loading volume and multiplex membership remain unassigned. The literal reviewed source inventory replaces graph-generated coverage, while original required item `unreviewed_geometry` remains unchanged and uncovered. The source 0.5 mg proteinase K versus 2.5 µL of 20 mg/mL (0.05 mg), 200 ng/mL sonication versus 100 µL/20 µg RNase-I input, and printed ATP in the Add-A step remain unresolved rather than silently repaired. The printed index windows ACAGTG(A), GCCAAT(A), CTTGTA(A), and GTGAAA(C) retain their parenthesized seventh base and do not establish whole adapters or acquired index-cycle counts. Historical buffers, primer/adapter/UNG-product geometry and cited precursor applicability remain source/model obligations; this graph remains private.

This capped pass accepts no missing-information claim and adds no new originals. Source identity and inspected original locations are recorded in the source-review checklist.

## TruSeq index notation and the adenylation reference

Additional file 2, Table S4, gives index 19 as `GTGAAA(C)` for the
IMR-90 RDIP sample. The four index numbers and parenthesized
spellings agree with Illumina’s TruSeq ChIP Sample Preparation
Guide, document 15023092 Rev. B, Tables 4–5. In Illumina’s TruSeq
single-index sequence reference, the parenthesized base is the
first base after the six-base index. The local adapter-input
view separates those two source intervals. The historical adapter
stock, physical placement and index cycle count remain open.
[Illumina TruSeq ChIP guide](https://www.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqchip/truseq-chip-sample-prep-guide-15023092-b.pdf#page=39)
[Illumina TruSeq single-index sequences](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/SingleIndexes.htm)

The current NEB protocol for the named exo-minus Klenow activity
specifies dATP for DNA A-tailing. RDIP Additional file 1 prints ATP
and the main Methods describe adenosine tails. The reference
clarifies the discrepancy. The historical nucleotide supplied
and actual ligation-ready ends remain unresolved.
[NEB Klenow A-tailing protocol](https://www.neb.com/en/protocols/a-tailing-with-klenow-fragment-3-5-exo)

## Directional copying and separate end repair

Additional file 1, “Directional RDIP-seq library preparation,” lists RNase H, E. coli DNA polymerase and DNA ligase in the same copying reaction, with separately supplied dUTP and BSA. The graph now shows those inputs explicitly and carries the same mixture into the subsequent T4 DNA polymerase treatment. Physical cleanup precedes the distinct Fix Ends reaction, which gets fresh T4 DNA polymerase, PNK and dNTPs. Its ATP is supplied in the named ligase buffer. Native priming and end geometry remain unresolved. The separate Add A Overhangs step still has the printed ATP discrepancy. [Published supplemental protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC4647656/)

The open route shows the inferred fully repaired product of Fix Ends. T4 DNA polymerase supports blunt ends and PNK supports 5′ phosphates. The fraction repaired, native terminal sequences and the geometry after the unresolved Add A Overhangs step remain open. [T4 DNA polymerase](https://www.neb.com/en-us/products/m0203-t4-dna-polymerase) · [T4 polynucleotide kinase](https://www.neb.com/en/products/dna-modifying-enzymes-and-cloning-technologies/kinases)

### IMR-90 contribution into multiplexed acquisition

The published Methods specify pooled, multiplexed HiSeq 2500
paired-end sequencing. GEO series GSE68953 identifies GSM1687554
as the IMR90_RDIP library and lists IMR90_Input separately.
The preview now shows the selected RDIP contribution joining other
indexed libraries for acquisition. The GEO family record links it to
SRX1029475 and SRR2028291. The Methods and GEO report 150 bases per
mate, while SRA RunInfo reports an average of 202 bases per paired
spot. The graph records paired-end acquisition and leaves the exact
cycle lengths, pool aliquot sizes, loaded primers and index cycles open.
No reads were sampled.
[Published RDIP Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4647656/) ·
[GEO series GSE68953](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE68953)

[NCBI run metadata](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX1029475)

Additional file 1, “Directional RDIP-seq library preparation,” specifies separate 1 µL samples for Qubit concentration measurement and High Sensitivity DNA-chip visualization. The diagram shows the separate analytical results and the remaining 10 µL sequencing stock.

## Exact archived IMR-90 read lengths

Official run XML for [SRR2028291](https://www.ncbi.nlm.nih.gov/sra/SRR2028291),
linked through GSM1687554/SRX1029475, reports an average of 101 bases with
zero standard deviation for each mate. Both archive lengths are now
recorded in the endpoint. The published Methods and sample description
report 150-base paired-end sequencing. The original acquisition mask,
reason for the discrepancy, and actual index cycles remain unresolved.
No reads were sampled.

## Native hybrid, directional copy and index reference

The published Methods describe RNase H nicking of the hybrid RNA and
priming of DNA synthesis from RNA fragments. The selected view pairs
native genomic DNA with the original RNA before copying and with the
new deoxyuridine-bearing DNA after copying. RNA remnants remain as a
separate possible material class. UNG treatment and heating retain the
eligible original-DNA class and give separate possible fates to the
processed daughter. This leaves the exact RNA–DNA joins, deoxyuridine
positions and completeness of strand suppression open. The readout
uses the mapped orientation of Read 2 to assign the original RNA
strand. [Published Directional RDIP-seq and strandedness Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4647656/)

The reported `GTGAAA(C)` member matches the period TruSeq indexed
adapter table and Illumina’s complete Index Adapter 19 reference.
The conditional diagram checks the standard index primer pointing
into `GTGAAA` followed by `C`. The vendor sequence does not establish
the original end junction, historical primer stock or additional
index cycles. An exact NCBI SRA EFetch check independently confirmed
101 archived bases with zero standard deviation on each mate.
[Illumina TruSeq ChIP Rev. B, Tables 4–5](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqchip/truseq-chip-sample-prep-guide-15023092-b.pdf#page=39)
[Illumina Index Adapter 19](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/SingleIndexes.htm)
[NCBI SRA XML for SRR2028291](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR2028291&rettype=full&retmode=xml)

## TruSeq library rebuilt under the vendor-chemistry rule, 20 December 2026

The adapter evidence is the main Methods ("Illumina Tru-Seq strand-specific adaptors"), Additional file 1 step 4 ("TruSeq adapters") and Table S4 (TruSeq index numbers). Under the 20 December 2026 user rule, these standard Illumina adapters are drawn from Illumina's single-index reference, marked inferred, without an exact historical revision. The reference is on disk as `illumina_SingleIndexes.htm` and its MANIFEST row.

- 🟢 Illumina prints the TruSeq Universal Adapter `{{= rdip.TRUSEQ_P5_FULL }}`.
- 🟢 Illumina prints Index Adapter 19 (Table S4 member for IMR-90 RDIP) as `{{= rdip.INDEX19_ADAPTER }}`. The selftest checks both against the original.
- 🟡 The representative hybrid is the telomeric TERRA R-loop that the Results use to confirm RDIP enrichment, with a (TTAGGG)n dot blot. The original DNA strand window is `{{= rdip.TERRA_DNA }}` and the RNA is `{{= rdip.TERRA_RNA }}`. The dUTP copy carries U in place of T.
- 🟡 Route:
  1. End repair leaves blunt, 5′-phosphorylated ends.
  2. A 3′ dA is added. The main Methods report adenosine tails; the supplement's printed 1 mM ATP stays a declared discrepancy.
  3. The Universal Adapter's 3′ T pairs with each dA.
  4. UNG and heat destroy the dU strand, leaving the original strand (universal adapter – insert – dA – index adapter) as the only template.
  5. Outer P5/P7 primers amplify it, so Read 1 reads the original DNA strand, the complement of the hybrid RNA.
- 🔴 The supplement names "10 µM forward/reverse primer" without sequences. The drawn primers are therefore the inferred P5 and P7 orders that leave the adapter-built ends unchanged.
- New declared discrepancy: the main Methods say "barcoded PCR primers", while Table S4 assigns indices to "TruSeq Illumina indexed adaptors". The model follows Table S4. If the primers carried a further barcode, the index position would differ.

Index-read cycles are not reported. SRR2028291 archives 2 × 101 bases against the reported PE150, which remains a declared discrepancy. The hold `unreviewed_geometry` is discharged as modelled on this basis.
