# MiGS

Serre et al. (online 2009; issue 2010), MBD-isolated Genome Sequencing provides a high-throughput and comprehensive survey of DNA methylation in the human genome. DOI: https://doi.org/10.1093/nar/gkp992

MiGS enriches methylated DNA using recombinant MBD2's methyl-CpG-binding domain, followed by ordinary genomic sequencing. The sequencing letters do not undergo bisulfite conversion in the represented MiGS preparation; enrichment is not a base-resolution methylation call.

## Sources read

🟢 Published open-access article PMC2811030 (manifest: author manuscript False), Materials and Methods, DNA preparation / Isolation of methylated DNA by recombinant MBD / Library preparation and sequencing / Mapping of sequence reads, text lines 38–52. Online publication is 11 November 2009; the journal issue is January 2010. The selected defining DOI is unchanged.

🟢 Published supplement `gkp992_1.pdf`, Supplemental Figure 1–5 captions, Supplemental Table 1 header and primer rows, Table 2 context. Table 1 explicitly contains PCR primers for validation bisulfite sequencing. Those oligos are not library adapters or MiGS amplification primers.

## Preparation

1. 🟢 Purify genomic DNA with Proteinase K/phenol:chloroform/ethanol. Sonicate to approximately 150–600 bp in BW buffer. QIAquick purification is explicitly used to exclude fragments smaller than 100 bp. Use 5 µg cleaned fragmented DNA per precipitation.
2. 🟢 Prepare affinity reagent with 41.7 µl/ml protein G magnetic bead slurry, 10 µg/ml anti-His RGS antibody, 1 µg/ml self-ligated pCR4-TOPO blocking DNA and 160 nM His-tagged recombinant MBD2 domain in BW buffer, overnight at 4°C. Physically wash the bead conjugates with one volume of cold 1× BW buffer, remove that wash fraction, then resuspend them in one volume of fresh 1× BW buffer before adding genomic DNA. This physical conjugate wash is distinct from the five post-capture washes. The blocker is a separate molecular species, never inserted into genomic strands or represented as an index.
3. 🟢 Incubate sheared DNA with conjugates overnight at 4°C, and wash five times in BW buffer. Captured DNA is enriched by the domain's methyl-CpG affinity; the model does not assume every captured fragment is fully methylated or every unbound fragment unmethylated.
4. 🟢 SDS/Proteinase K elution at 60°C for 2 h, phenol:chloroform extraction, isopropanol precipitation; resuspend in 45 µl water. 🟡 Possible residual blocking-vector DNA is retained separately through Proteinase K release and the extraction/precipitation workup: protease does not digest DNA, and no complete blocker separation is established here. Exact blocker partition, recovery and eventual library/read contribution remain unresolved; this is a conservative possible-carryover state, not a source-measured contamination claim. The article prints “20 ml Tris (pH 8)” in its elution buffer composition. That wording is retained as a source anomaly/open formulation question; the model does not silently change it to a concentration.
5. 🟢 Process 10 ng MBD-isolated DNA with the original Illumina ChIP-Seq Sample Prep Kit following manufacturer instructions. Libraries have a tight insert distribution near 120 bp. GAII generates 36 bp reads.
6. 🟢 Unique alignment and collapsing identical strand/orientation start positions occur computationally. These are not pre-sequencing molecular depletion or UMI processing.

## Model and source boundaries

The partial graph owns the domain/antibody/protein-G capture sequence and separates physical conjugate/capture wash waste from computational duplicate handling. Possible blocking DNA remains a distinct molecular species through release and recovered DNA, and remains an unresolved possible component at the kit boundary. Exact historical kit components, adapter polymers, amplification details and sequencing-primer landing sites remain unassigned. No later Illumina or antibody-MeDIP recipe is substituted. Fragment methylation state is an enrichment interpretation, not a C/T chemical readout.

The cited expression/purification sources (ref22, COMPARE-MS, DOI 10.1093/nar/gnj022, and ref26, DOI 10.1074/jbc.M505593200) are direct linked originals, deferred after the defining article and chemistry-relevant supplement. Supplementary index export failed validation, while the identified gkp992_1.pdf was obtained and read. Neither failure nor scraper outcome establishes missing information. Full historical vendor library instructions and an independent reader remain open.

## Lineage

Explicit component ancestry: the article says recombinant MBD2 domain expression/purification follows refs22/26. That does not establish inheritance of an NGS library recipe, nor identity with MIRA's MBD2b/MBD3L1 complex. The pCR4-TOPO blocker is a reagent; it is not evidence that a cloning protocol is the parent NGS chemistry.

## Historical publication assessment, 30 October 2026

Private MiGS model retains original washed conjugate provenance and possible independent blockingDNA species. Actual gelQC, selected5µggenomicDNA/5mlwashedconjugate/10ngkit contributions, residualstocks, BioAnalyzerQC and selectedloadingstock are explicit. The mixed washed-conjugate STOCK is molecular material before an actual5ml aliquot is assigned selection-reagent function. Aggregate source kit oligo/nucleotide/catalyst inventory classes remain unassembled in identity/dose/packaging, not imported Illumina polymers or an inferred specific PCR recipe. Literal20mlTris is preserved after verifying actual publishedPDFp2, not repaired as an extraction artifact.

The required SourceItem unreviewed_original remains unchanged: the manufacturer protocol actually cited for the Illumina ChIP-Seq Sample Prep Kit remains relevant/unreviewed. Its study-used revision and direct documentURL remain unassigned, not a fabricated unavailable disclosure document or an observed download failure. No excluded/not-applicable coverage was added.

The normal publication gate still rejects the source obligation. The generated page is a private source-scope preview, with no protocol-complete marker; this pass does not recommend catalogue promotion. Source acquisition was not expanded.

## Historical kit and reagent provenance (2026-12-03)

Illumina’s 2007 *Preparing Samples for ChIP Sequencing of DNA*, document 11257047 Rev. A, is the manufacturer guide for the named kit. Pages 5–13 give the sequence of operations now represented in the model. The first reaction repairs and phosphorylates blunt ends, followed by 3′ dA tailing, ligation to 3′ dT-overhang adapters, gel selection of adapter-ligated material, and Phusion PCR. The guide’s gel target is 200 ± 25 bp for the entire adapter-ligated fragment, while MiGS reports an observed insert distribution near 120 bp. The study does not identify a revision or reagent lot. [Illumina historical kit guide](https://support.illumina.com/downloads/chip-seq_sampleprep_11257047.html).

The guide gives Adapter Oligo Mix 1000521 and PCR Primer 1.1 and 2.1, parts 1000537 and 1000538. The inspected guide pages do not give their ordered sequences or the GAII sequencing-primer landing site. The MiGS supplementary oligo table covers a separate validation assay. This initial version showed only the single-base compatible dA/dT ends. A matching original public read accession was not established in this pass. The article’s GSE4763 citation refers to expression arrays.

COMPARE-MS reference 22 was read in the section on MBD2-MBD and Figure 2 and supports the provenance of the purified human His-tagged MBD2-domain input. The modeled DNA workflow begins with that purified reagent. Full text for MiGS reference 26 was unavailable on the attempted publisher and PMC routes. The Rev. A guide also delegates column operation to the QIAquick and MinElute kit instructions, whose details remain open. [COMPARE-MS original](https://doi.org/10.1093/nar/gnj022). [Reference 26](https://pubmed.ncbi.nlm.nih.gov/16230360/).

The legacy genomic section of Illumina’s October 2015 oligo reference supplies
the two PCR oligo sequences. Illumina’s Genomic DNA Sample Prep Oligo Only
inventory lists the same adapter-mix and primer part numbers as the historical
ChIP guide. The private model now displays these historical primer orders and
a representative paired dA-tailed substrate. The exact occupied MiGS primer
footprints and complete library remain open.
[Illumina oligo reference, p. 29](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf#page=29) ·
[Matching part numbers](https://support.illumina.com/sequencing/sequencing_kits/genomic_dna_sample_prep_kit_oligo/contents_storage.html)

The same legacy oligo table prints both genomic adapter strands.
The model uses the matched Adapter Oligo Mix 1000521 pair, checks
its 12-base stem and 3′ dT, and shows one inferred covalent junction
from fragment dA to the phosphorylated donor. The local view carries
into PCR through ligation cleanup and gel selection. The complete
study product, occupied primer sites and sequencing geometry remain
open. [Illumina legacy genomic DNA oligos](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf#page=29)

The private kit PCR includes a conditional primer 2.1 contact on the selected ligated and gel-recovered strand. Its terminal T pairs to the insert-derived dA at the donor junction. The opposite strand and primer 1.1 contact remain open. [Illumina Adapter Sequences, v22, p. 99](https://support-docs.illumina.com/SHARE/AdapterSequences/1000000002694_22_ilmn-adapter-sequences.pdf)

### Conditional legacy PCR and read contact

The ChIP sample-preparation guide 11257047 Rev. A lists the same adapter and PCR primer part numbers as the legacy genomic DNA kit. The Illumina genomic DNA orders support a conditional sequence of two primer extensions, starting with Primer 2.1 across the dA/donor junction on a fully ligated fragment, followed by Primer 1.1 on the complete first copy. The Genomic DNA Sequencing Primer then pairs next to the insert on the representative product. The exact study kit revision, native occupied sites and actual GAII run primer remain open. [Legacy oligo table](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf#page=29)

The published MBD isolation Methods describe five 1× BW washes after
genomic DNA has bound the conjugates and before SDS and proteinase K
treatment. This is separate from the cold BW wash during conjugate
preparation. The graph follows the retained capture complex into elution
and accounts for the removed wash fractions.

### Selected gel slice and recovered PCR input

Illumina ChIP Sample Prep Guide 11257047 Rev. A, pp. 10–11, distinguishes
preparative band excision from QIAquick recovery. The private workflow
passes the selected slice to recovery, then supplies its eluate to PCR.
The kit’s 200 ± 25 bp target is for the adapter-bearing DNA. The original
MiGS paper reports a separate BioAnalyzer insert-size distribution, without
assigning the native cut window or historical kit revision.

### Recovered Illumina sequence reference

The downloaded Illumina v00 document gives both adapter orders and PCR primers in its obsolete Genomic DNA section on p. 29. All four displayed reference strands pass the local source-text check. The matched part numbers support these conditional orders. Study lot and native PCR and sequencing contacts remain open. [Illumina adapter sequences, v00](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf#page=29)

### From the acquired read to regional signal

The published sequence mapping Methods restrict the analysis to uniquely mapped reads on human build 36.1 and count coincident reads of the same orientation once. These computational rules apply after single-end acquisition. The graph retains the unresolved historical instrument primer and does not infer methylated bases from individual read calls. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC2811030/)


The same non-indexed vendor-reference construct provides an insert-facing Genomic DNA Sequencing Primer contact in each HCT116 lane. This assigns neither study-specific GAII primer usage nor indexing status.

The matched HCT116 MBD-isolation experiment SRX012945 contains SRR030224
and SRR030225. The original XML lists a single fixed 36-base read per
spot in both runs and identifies the instrument as Illumina Genome
Analyzer. The article specifies Genome Analyzer II and describes
computational extension of the alignments to 120 bases. The archive
supports the stored length, while the programmed instrument cycles and
occupied primer remain open. No reads were sampled.
[SRA experiment record](https://www.ncbi.nlm.nih.gov/sra/SRX012945)

## Standard kit chemistry review (2026-12-21)

🟢 Methods line 48: ten nanograms of MBD-isolated DNA were "processed with the
ChIP-Seq Sample Prep Kit (Illumina) following manufacturer’s protocol". The study
does not modify the kit chemistry.

🟡 Under the 2026-12-20 user rule for standard vendor chemistry, the page now draws
the legacy Illumina genomic adapter, PCR Primers 1.1 and 2.1 and the Genomic DNA
Sequencing Primer as inferred from the ChIP-Seq guide 11257047 Rev. A and the
Illumina adapter-sequence document. The final readout shows the P5/P7 library with
the Read 1 primer facing the genomic insert. The study kit revision, lot and
occupied ends are not stated; no sample index is reported, and SRA stores one
36-base read per spot.

Reference 26 (Lee et al. 2005, JBC, PMC1989680) is cited with COMPARE-MS only for
expressing and purifying the His-tagged MBD2-MBD protein. Its full text could not
be retrieved (not in the PMC open-access bucket; Europe PMC full text HTTP 500;
publisher HTTP 403). Protein production does not set any DNA sequence, end or
product, so it is outside the library-construct scope.

🟡 Published discrepancy: the MBD elution buffer is printed as "20 ml Tris (pH 8),
10 mM EDTA, 0.5% SDS and 500 µg/ml Proteinase K", whereas the lysis buffer in the
same Methods is "20 mM Tris (pH 8), 20 mM EDTA, 2% SDS and 0.5 mg/ml Proteinase K".
20 mM is the likely intended value. No molecular claim uses the Tris amount; the
page shows the discrepancy and the graph declares it.
