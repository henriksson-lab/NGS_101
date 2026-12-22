# FragSeq

**Defining source:** Underwood *et al.*, *Nature Methods* (2010),
doi:10.1038/nmeth.1529. The article and method overview were read.

## Evidence used

- 🟢 Purified nuclear RNA is refolded and partially digested with nuclease P1.
- 🟢 Nuclease P1 preferentially cleaves single-stranded nucleic acid, so mapped fragment
  termini report accessible RNA positions.
- 🟢 Digested and undigested-control fragments are converted with a small-RNA sequencing
  workflow and compared computationally.
- 🟢 The supplementary library methods specify ABI SOLiD Small RNA Expression Kit adapters ligated to fragments with 5′ phosphate and 3′ hydroxyl, then one sample-specific 3′ PCR primer (Supplementary Methods, “Library generation and high-throughput sequencing”). Supplementary Data File 4 is the authors' actual read-filter FASTA. Its named `P1` pattern is `NNNNNCCACTACGCCTCCGTTTCCTCTCTATGGGCAGTCGGTGATNNNNN`; `adaptor_bc1_P2` is `NNNNNGCGGAACCGGCATGTCGTCCCCGAATCTCTTACTCCTTGGGCCCCGTCNNNNN`. It also lists 15 other six-base barcode variants. The flanking `N` characters are filter-context wildcards, not claimed synthesized bases.
- 🟡 The filter FASTA gives study-specific sequence masks used for read
  processing. The ordered PCR primer family comes from the cited ABI
  manufacturer manual. Its relationship to the study-specific filter
  is described below.

## Cited SOLiD library preparation

The FragSeq Supplementary Methods pp. 21–22 names document
`cms_054973.pdf`. The current manufacturer host supplies the same document
as [ABI 4399434 Rev. C, April 2009](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/cms_054973.pdf).
Its pp. 4–5 and 9 describe a hybridizing adapter mix with degenerate ends,
then ligation to 5′ monophosphate and 3′ hydroxyl termini. Appendix A
(p. 21) prints the common P1 PCR primer and ten reverse primers with
sample-specific six-base barcodes. The FragSeq supplementary mapping
method locates its seed at the 5′ end of the cloned RNA, consistent
with the kit’s Mix A read orientation.

The kit pp. 11–12 assigns the priming strand to the adapter preparation:
the RT master mix adds ArrayScript, buffer, dNTPs and water. The model
carries the adapter-mix priming component into RT and uses the kit’s
subsequent RNase H treatment before PCR. The exact adapter and priming
strand sequences and their pairing registers are not printed in the kit
manual. The study's PCR primer-to-sample assignment is printed (next section).

The workflow on printed p. 6 shows separate splints at both RNA ends
with five degenerate bases drawn at each RNA-pairing footprint. Page 9
adds the ligation reagents after hybridization. FragSeq follows that order
for P1-treated, untreated and PNK-treated RNA. The model shows both
splinted nicks in the same ligation-ready assembly, then seals both
junctions and retains the 3′-side splint as the priming component. This
represents the compatible RNA class from each sample. It leaves the
physical oligo orders, complete stems and occupied bases unresolved.
[ABI 4399434 Rev. C, pp. 6 and 9](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/cms_054973.pdf#page=12)

### Kit P1 and FragSeq filter differ

ABI Appendix A p. 21 gives `{{= chem.P1_KIT }}`. FragSeq Supplementary
Data File 4 gives `{{= chem.P1_FILTER }}` for the P1 filter after removing
its masking Ns. The study filter lacks one C relative to the manufacturer’s
physical primer. The diagrams show the cited kit primer and tag the
resulting physical PCR end as inferred for this study.

### Sample barcodes (2026-12-20)

🟢 FragSeq Supplementary Table 1 (supplement-1 PDF p. 17) lists the six
samples by kit barcode number: P1 nuclease UNDIFF 2 and D5NP 5, untreated
control UNDIFF 7 and D5NP 8, PNK control UNDIFF 1 and D5NP 4 (six of ten
barcodes in one SOLiD3 run). 🟢 ABI Appendix A p. 21 prints the complete
3′ primers of all ten sets, e.g. set 2
`{{= chem.P2_KIT_PRIMERS[2] }}`. The diagrams draw the UNDIFF member of
each branch: barcode 2 (`{{= chem.p2_barcode(2) }}`), 7
(`{{= chem.p2_barcode(7) }}`) and 1 (`{{= chem.p2_barcode(1) }}`).

🟢 Data File 4 has 16 `adaptor_bcN_P2` masks. Read 3′→5′ (string
reversed, not reverse-complemented), records 1–10 equal the kit's ten 3′
primers, except record 5. It gives barcode `{{= chem.FILTER_BC5 }}`,
where the kit prints `{{= chem.p2_barcode(5) }}`. That barcode belongs to
the P1-treated D5NP sample, which is not drawn. The conflict is declared
as a source discrepancy on the page. The filter's `adaptor_primer`
motif is the reverse complement of the kit reverse-primer annealing
region. No public sequencing reads were sampled.

## Construct logic

FragSeq is the closest direct RNA analogue of a nuclease-accessibility assay: structure
determines enzyme access, and sequencing locates the resulting molecular ends. Unlike
ATAC-seq, the enzyme cleaves RNA rather than installing adapters in one reaction.

## Bounded curation round 4 (2026-10-16)

Inspected: Published PMC3247016 JATS67–75, FragSeq methodology and three parallel treatments.

Added the published PNK/ATP endogenous-break control as a third branch beside P1-treated and undigested samples; recorded20–100nt RNA selection and preserved SOLiD platform.

Deferred: Original supplementary detailed methods, explicit gel-selection steps, P1/PNK end-chemistry geometry, vendor oligos and run acquisition. This pass does not establish a complete source review or publication-wide absence.

## Native ownership migration, 2026-10-18

Sources read: Published PMC3247016 JATS Results FragSeq methodology69–73 and Fig1caption317; published supplementaryPDF Fig9 and Note1 mapping/trim-read definition215–231,377–485; published supplementary software filterFile.fasta records1–38 (analysis mask patterns, not oligo orders).

Removed rna_end_readout step/PCR recipes and unused generic workflows. Locally owns P1,undigested andPNK branches,20–100nt gel fractions, P1-generated5′P/3′OH and PNK end-processing semantics, end-compatible RNAadapter ligation, actual single-strandRTproducts and unavailablePCRgeometry on those realprecursors. Physicaloffsizegel fractions distinguished fromunligatedmaterial, whose recovery is unresolved. HistoricalSOLiD endpoint/individualPCRbarcoding remains source-limited with no fabricatedreagent sequences/cycles. FilterFASTA Ns are computationalpadding and were excluded from actual reagent states.

Model boundaries: HistoricalSOLiD adapter/RT/PCR species, precise multi-end ligationorder and nativegeometry, selected barcode/run cycles and linked detailed methods not followed beyond capped originals. Mandatory bundle oligo scraper was run and relevant original passages checked. This capped pass accepts no publication-absence claim.

## Independent review corrections, 2026-10-18

Independent reader inspected Published PMC3247016 Results69–73; published nmeth.1529_supp_NIHMS245940-supplement-supplement_1.pdf.txt Methods35–87. Published SupplementaryMethods places PNK before FlashPAGE20–100nt; specifies post-PCR6%nativeTBEgel selecting25–100nt inserts, equimolarpool, emulsionPCR and ABI SOLiD3 50bp reads. Actual first-strand PCR precursor/unligated fates are sound, but RT template RNA fate needs explicit unresolved output.

Each RT now outputs an explicit molecular RNA-template class with unresolved recovery, while PCR follows the cDNA target component. Moved PNK before FlashPAGE; added branch-specific post-PCR nativegel selection and physical excluded gel fractions. Separate barcoded species are pooled equimolarly, followed by a source-qualified emulsionPCR machinery boundary. Read1 has source50bp biological length; color-space cycle recipe/index acquisition remain unassigned. This correction used that bounded review and the existing source scope; no additional original was read by the implementation reviewer. No publication-absence claim is accepted.

## Recovery of footprint RNA before adapter ligation

The Supplementary Methods describe an EDTA stop and acid
phenol–chloroform extraction for the P1 reaction. Each of the three
RNA preparations then goes through two FlashPAGE stages. The first
removes sub-20 nt RNA. The longer run delivers the 20–100 nt fraction
into the anode cup, and ethanol precipitation recovers the RNA for
adapter hybridization. The post-PCR native TBE gel is a separate
size-selection step.
[FragSeq article and supplementary Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3247016/)


The published supplementary methods name emulsion PCR before SOLiD 3
acquisition. The Applied Biosystems SOLiD 3 Templated Bead Preparation
Guide PN 4407421B shows P1 DNA beads and two distinct ePCR primer roles.
The graph types the amplification with those guide-reference roles.
Study primer occupancy and the exact bead-bound product geometry remain
unresolved. [SOLiD 3 guide](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/4407421b.pdf#page=19)
