# ID-seq — two-stage antibody-reporter barcoding

van Buggenum et al. (2018), *Immuno-detection by sequencing enables large-scale high-dimensional phenotyping in cells*, [10.1038/s41467-018-04761-0](https://doi.org/10.1038/s41467-018-04761-0).

## Inspected originals and scope

Three published originals: PMC6008431 article, Methods **Conjugation of antibodies to dsDNA**, **Immunostainings and release of DNA tags**, **Sample barcoding and sequencing library preparation**, and **ID-seq data analysis**; published MOESM1 Supplementary Note 1 and Figure 1 caption; published MOESM6 Supplementary Data 3, README, production-template/FW/production-RV sheets and first well/plate-primer rows. The manifest identifies the article as published, not an author manuscript. The standard source fetcher and full-bundle oligo scraper were run; relevant sequences were verified in Data 3. Other retrieved originals have not received a chemistry review. This capped pass is not a complete source or missing-information audit.

## Source chemistry

🟢 The assay quantifies proteins in fixed **cell populations**, rather than capturing a transcriptome. Antibody dsDNA tags carry an antibody barcode of 10 nt and a 15 nt UMI. The source conjugation paragraph specifies antibody NHS-s-s-PEG4-tetrazine functionalization, N3-dsDNA with DBCO-PEG12-TCO, conjugation, quenching and purification. Its cited detailed predecessor is van Buggenum et al. (2016), [10.1038/srep22675](https://doi.org/10.1038/srep22675); that original remains deferred. The bounded graph now includes source-reported production/conjugation, staining and DTT release, while modified manufactured termini remain unassembled.

🟢 Immunostained cells are washed, then incubated with fresh 10 mM DTT in BBS pH 8.4 for 90 min at room temperature. Released tags are collected. Collected reporter DNA and residual cell/protein material are distinct physical outputs.

🟢 PCR1 directly introduces a well-specific barcode using PFU, a common forward primer, a well-specific reverse primer and spike-in DNA. Products are pooled per plate, column-purified, treated with Exonuclease I in 1× PFU buffer for 30 min at 37°C and heat-inactivated for 20 min at 80°C. PCR2 adds the Illumina index/second adapter using the same common forward and a plate-specific reverse primer. This differs from scID-seq's additional unbarcoded 15-cycle preamplification. The written PCR program contains an initial amplification cycle and a repeat instruction; the model does not silently reinterpret this as a separately sourced cycle count.

🟢 PCR2 products are column-purified and treated with a fresh 1 µL addition of Exonuclease I for 45 min. The **PKIS screen branch** additionally selects fragments greater than 150 bp with Zymo columns, followed by final Qiagen MinElute purification. Digestion products remain in the reaction until physical purification; heat inactivation is not a separation. Two symbolic well classes illustrate pooling without assigning experimental well identities or sample-specific oligos.

## Source oligos and identifier semantics

🟢 Data 3 production template FLD0001:

{{oligo: chem.production_template()}}

🟢 Common forward: `AATGATACGGCGACCACCG`. Production reverse: `TCGCTTATCTGTTGACTGAT`.

🟢 Well primer FLD0151:

{{oligo: chem.well_primer()}}

🟢 Plate reverse primer 25:

{{oligo: chem.plate_primer()}}

The model preserves the workbook's sequence orientation. Its plate-primer index is not presented as a sequencer-specific sample-sheet value. UMI, antibody identity, well sample identity and plate sample identity are structured independently. These are component examples, not an assertion that FLD0001, FLD0151 and plate25 were one assayed well.

🟡 The production **template oligo** ends with the 19-base anchor `ATCAGTCAACAGATAAGCG`; the production reverse primer contains a 20-base reverse segment. The template and its manufactured modified dsDNA therefore require explicit production/end analysis before they can be equated. The complete released reporter and exact PCR junction strands remain unassembled. This is a local scope boundary, not a publication discrepancy or confirmed missing disclosure.

## Output, lineage and deferred work

🟢 Published final libraries are approximately 185 bp and sequenced on NextSeq500; analysis demultiplexes with bcl2fastq and splits around a common anchor to recover UMI, antibody and well identity. Complete molecular product, sequencing-primer binding and run-cycle geometry are not yet modeled. The graph now traces actual loading allocations but still fails its required full-reporter/read-assembly source item; its preview remains private.

The existing scID-seq Transparent Methods explicitly cites this original for downstream barcode sequences. This supports **ID-seq → scID-seq**, component scope: inherited downstream barcode design, with a distinct single-cell preamplification/barcoding order. No predecessor constructor is imported. The 2016 conjugation original is a separate component ancestry candidate, not reviewed recipe inheritance.

Deferred: detailed 2016 conjugation/modified dsDNA production, complete source-specific reporter/end and final amplicon assembly, all remaining Data 3 families and SI graphics, exact sequencing/read layout, remaining linked material and independent source review. No missing-information claim is accepted.

## Bounded producer attempt and retained assembly hold

The 30 October 2026 implementation used only the same three closed originals:
the published main Methods 126–145, SI Note 1 and selected Data 3 components.
No detailed 2016 producer, vendor recipe or additional source was opened.
Source-positive physical stages now include the N3-dsDNA producer interface,
functionalization/conjugation/quench/purification, fixed-cell staining, DTT
release, distinct well contributions, template-stock allocations, two PCR
stages, per-plate pooling, final QA and NextSeq loading. Whole intermediate
structures, individual antibody/well identities and exact modified ends remain
explicitly unassembled. Source PFU-buffer BSA is a component of the same actual
buffer stock, not a separate new dose. Plate25 remains a reference inventory
primer and is not assigned to the experimental plate.

Runtime enumeration of all graph nodes was replaced by a curator-written
literal source target inventory. The actual required `unassembled_source` item
remains unchanged and unaccounted. It specifically includes full reporter/read
assembly; an opaque production interface or final-library label cannot satisfy
that molecular obligation. The normal gate now fails only that item. No
completion marker or public promotion was added.

A source-component assembly attempt shows the printed template's nineteen-base
anchor pairing with the last nineteen bases of the twenty-base production
reverse primer, leaving the primer's first T unpaired. This relation is computed
by a Scene and does not establish the chemically modified manufactured duplex
or the full final PCR/read structure. The N3 position and manufactured ends
remain unresolved without inheriting an unread predecessor recipe. The selected
reference templates/primers are not asserted to be one experimental sample.

The model hold is therefore concrete despite useful physical-producer progress.
It is not a newly observed access failure or a confirmed information absence.
The normal source item must remain until actual matching molecular/read scope
is reconstructed; it must not be renamed, excluded or mapped to an unrelated
opaque factory merely to pass the publication gate.

## Cited reporter production — 2026-12-03

The 2018 conjugation Methods explicitly delegates dsDNA production and
functionalization to van Buggenum et al. (2016). The cited Figure 5 and
“Production of TCO-PEG12-dsDNA” Methods describe Pfu production of a blunt
duplex, column cleanup, Klenow exo− addition of one azido-dA at each eligible
3′ end, another column cleanup, and DBCO-PEG12-TCO coupling by SPAAC.
[2016 cited original, pp. 6 and 11](https://pure.tue.nl/ws/files/49991038/srep22675.pdf)

🟡 The ID-seq graph reconstructs these producer steps using the 2018 Data 3
production primers and the FLD0001 template as a reference example. The 5′ T
on the production reverse primer lacks a pairing base on the ordered 19-base
anchor. PCR subsequently copies that T, producing its complementary A in
the duplex before azido-dA tailing. The two terminal azido-dA residues are
shown on opposite ends. The 2016 immuno-PCR barcode sequences and conjugation
incubations have their own scope. The 2018 paper supplies the ID-seq oligos
and its assay-specific four-hour antibody coupling.

Full post-coupling and DTT-released reporter chemistry, well and plate
amplicons, and sequencing-primer/run geometry remain unresolved. The
published 2016 main article points to Table S1 for its own validation
oligos. Its remaining linked material has not been fully audited. No public
reads were sampled while the source review remains open.

## Conditional assembly across the two barcoding PCRs

Supplementary Note 1 and the original Supplementary Figure 1b–e show
PCR1 adding the inline well barcode and a second reverse-primer handle,
then PCR2 adding the reverse adapter and plate index. Using the three
independently listed examples in Supplementary Data 3, the private model
checks the 20-base FLD0151 contact on the inferred FLD0001 duplex and the
19-base plate25 contact on the FLD0151-derived handle. The first PCR
product keeps its UMI, antibody barcode and added well barcode through
pooling and purification into the second PCR aliquot. The plate product
preserves those identifiers and adds the index in its copied orientation.
The six-base index in Figure 1e agrees with the length of the plate25
example. [Defining article and supplements](https://doi.org/10.1038/s41467-018-04761-0)

The selected workbook product also provides an exact Read 1 primer site
ending immediately before the spacer and an Index 1 site ending adjacent
to the copied plate index. These are geometric checks on the assembled
example. The actual well/plate pairing, exact modified released termini
and sample-specific acquisition settings remain open. No reads were
sampled.

## Archive layout for the PKIS screen

GSE100135 identifies GSM2671839 as the PKIS screen. NCBI RunInfo
links it to SRX2929085 and lists runs SRR5705259 through SRR5705266
as single-end NextSeq 500, with a mean of 78 deposited bases per
spot for each run. The graph records the validated single-end role
while leaving the physical cycle count and index mask open. No reads
were downloaded or sampled.
[GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100135) ·
[NCBI RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX2929085)

## Assigned PKIS antibody and well barcodes

The submitted assay tables for GSM2671839 pair the FLD0001 reporter
barcode with Actin and the FLD0151 inline barcode with well 151.
The well ID is reused in different demultiplexed sample folders. This
supports the chosen reporter and well members in the preview. The
diagram shows inferred contacts on the matching workbook duplex
interior. The selected plate-index sequence and the released terminal
linker chemistry remain unassigned.

The publication-era parser searches for the common anchor. It extracts
the UMI and antibody barcode immediately before it, and the well code
immediately after it. The displayed Read 1 cycles apply to the
workbook's one-base spacer. Other spacers shift those windows. The
separate 14-base field in the archive remains unassigned.
[PKIS sample and barcode tables](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2671839) ·
[Published analysis code](https://github.com/jessievb/IDseq/blob/b43d439137a183011c6b182d59253f8a138cae26/R/split_reads_from_FASTQ.R)

## Publication holds discharged — 2026-12-20

Sources read in this pass: the published 2016 predecessor, now on disk as PMC4780193 (Results "Production of functionalized dsDNA", the DTT-release paragraph, Methods "Production of TCO-PEG12-dsDNA" and "Barcode release and immuno-PCR", and Supplementary Table S1); the 2018 Methods; Supplementary Notes 1 and 2 with the Figure 1 caption; every row of the Data 3 well_barcode and plate_barcode_adapter sheets; the PKIS GEO barcode tables; and SRA SRX2929085.

- 🟡 **Released reporter ends.** 🟢 Klenow exo− adds a single N3-dATP to each 3′ end of the blunt Pfu product. SPAAC attaches DBCO-PEG12-TCO, giving one or two TCO moieties per duplex. 🟢 DTT cuts the disulfide of the NHS-s-s-PEG4-tetrazine linker. 🟡 The released FLD0001 example is therefore drawn with an inferred linker remnant on both 3′ azido-dA ends. At a conjugated end this is the triazole–PEG12–TCO/tetrazine–PEG4 arm, cut at the disulfide. An unconjugated end may carry the 3,6-diphenyltetrazine quench adduct. The 2016 Table S1 lists only that study's demonstrator barcodes, so Data 3 remains the sequence authority. Per-end occupancy is open, but it does not change the PCR contacts, which lie in the unmodified interior.
- 🟡 **Well, plate and run.** The well and plate PCR inputs now carry their printed Data 3 families, with the 10-base well barcode or 6-base plate index as varying positions. 🟢 Supplementary Note 2 (I) demultiplexes with bcl2fastq on the index added in PCR II, so an i7 index read was acquired. 🟡 Read 1 and Index 1 use the standard TruSeq primers under the 2026-12-20 vendor-chemistry rule. They are drawn as inferred contacts on the PKIS example library.
- 🔴 **Still open:**
  - The index cycle count.
  - The role of the 14-base SRR5705259 record.
  - The plate adapter used for each PKIS sample folder. The folders JvBV104-27…34 suggest adapters 27–34, but the source does not establish this.
  - Per-end linker occupancy.
- These are scoped uncertainties, not confirmed-absence claims.
