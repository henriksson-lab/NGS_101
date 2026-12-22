# scGR-seq

Defining original: **Integrated analysis of glycan and RNA in single cells**, DOI[10.1016/j.isci.2021.102882](https://doi.org/10.1016/j.isci.2021.102882).

Capped source/model pass,2026-10-29. Private and incomplete;no accepted source-absence claim. Structural graph checks are separate from chemistry/source completeness.

## Selected originals

- `j.isci.2021.102882_PMC8349903.xml`: Published Results88/Fig1 and Methods330–350: conjugation/quench/desalt/click/affinity/dialysis, cell stain/washes/pick/UV, tag supernatant versus RNA pellet, tag PCR/AMPure/MiSeq and GenNextRamDA/NovaSeq branches.
- `j.isci.2021.102882_supp_mmc2_TableS1.xlsx`: Published TableS1 rPVL row: full reporter DNA and22-base lectin identity. Original file is a member of the published mmc2 TablesS1–S15 archive, not an independently guessed download.
- `j.isci.2021.102882_supp_mmc2_TableS15.xlsx`: Published TableS15 printed primer header, i5/i7 families and cell barcode description. Exported worksheet name TableS11 does not override printed TableS15/file identity.

## Chemistry and limits

🟢 Source Results specifies photocleavable DBCO-NHS attachment to lectin amino groups followed by coupling to5′-azide DNA;Methods abbreviates the reagent name as DBCO-NHS. Exact linker catalogue/structure and photo-product formula are unassembled;the model does not claim ordinary DBCO itself is photocleaved. Lectin activation20°C1h is followed by Tris quenching20°C15min and SephadexG25 removal of excess reagent. AzideDNA coupling at4°C precedes sugar–Sepharose affinity purification,dialysis and10kDa concentration. Quenching alone is not removal.

🟢 The representative rPVL reporter is `CGACGCTCTTCCGATCTCTGTCGCCCTGAACAACGGCAATGGCAGTCAGATCGGAAGAGCACAC`;its TableS1 lectin identity is `TCGCCCTGAACAACGGCAATGG`. The input DNA carries5′azide. After click attachment the original azide is not presented as an unreacted terminal group;after UV the local5′remnant is explicitly unassembled,not assigned phosphate or hydroxyl by assumption. This label is a lectin identity,not a UMI or cell identity.

🟢 Cells receive41DNA-barcoded proteins0.5µg/ml4°C1h,three PBS/BSA washes,and visual single-cell picking after counting. Source365nm15W15min exposure releases reporterDNA. Source Fig1/Results explicitly recovers DNA-bearing supernatant after centrifugation and retains the same-cell pellet forRNA. The two fractions can carry soluble or cell-associated remnants;neither is asserted chemically pure. No DNA barcode is transferred into RNA as part of this separation.

🟢 Tag supernatant uses NEBNextUltraIIQ5 and i5/i7 well-index primers for20cycles98/65,then AMPureXP cleanup and MultiNA assessment. TableS15 calls the8X windows cell barcodes;they are sequencing index windows that identify cell wells,not molecular UMIs. The model carries those meanings without assigning particular experimental cells. Source reports MiSeqv2 50cycle kit and26bp paired-end reads;both printed statements remain explicit without a silent25bp substitution. Exact acquired index cycles/read primers are unassembled.

🟢 Cell-pellet RNA continues through GenNextRamDA-seqSingleCellKit as directed by the source,then PowerUpSYBR/CFXlibraryqPCR and NovaSeq6000S4,151bp paired-end. Whole historical kit/cDNA/library geometry and exact manufacturer operations remain unread. Existing RamDA-seq code is not imported solely because the product name matches.

Component ancestry: published Methods350 explicitly directs the RNA branch to the GenNextRamDA kit and Hayashi etal.2018 source. That establishes a branch-specific source referral,not full recipe equivalence with an existing module. scGlycan-seq-only,bulkGlycan-seq and jointscGR-seq remain branches of this one defining technology;bulk-only cell number is not silently assigned to the single-cell graph.

## Deferred

- Published mmc1 figures including detailed FigS1 linker depiction; its cached existence does not mean inspected
- Direct GenNextRamDA kit historical guide/revision and Hayashi2018 predecessor; complete RNA preparation/library steps
- Exact photocleavable linker/released DNA end chemistry and full PCR/read geometry
- Remaining linked originals and independent source review

## Validation

Local source transcription and physical branch/state tests are recorded in the source-review JSON. No finished library or full source review is claimed.

## Bounded unlinked-page adjudication (2026-10-30)

🟢 Published Methods340 places MultiNA size/quantity assessment after AMPure cleanup and before the source 4nM barcode-library sequencing preparation. Methods350 separately specifies PowerUp SYBR/CFX library qPCR with DNA standards and 10nM RNA-derived library sequencing preparation. The local model now separates analytical allocations, production libraries, loading allocations and untransferred stocks. Analytical amounts, loading volumes, dilution recipes and stock quantities remain unassembled; a concentration label does not supply an unreported material addition.

The actual PowerUp master-stock contribution exposes its co-present catalyst, dNTPs, buffer and SYBR reporter without fresh duplicate additions. Takara DNA standards remain a separate calibration preparation, never a spike into sample qPCR or production libraries. Calibration assay internals and the sample qPCR primer/amplicon geometry remain explicit limits. No exact analytical primer is borrowed from the preparative library.

The original required full-geometry/linked-original item remains uncovered. Historical GenNext RamDA RNA-library production, exact linker/released end chemistry and independent cell-library array allocations remain substantive limits. Existing runtime all-node inventory is not an independent curator review and is not used to promote this page. The source pass is closed on published main Methods328–350/Results88, original TableS1 header/rPVL row and TableS15 whole primer/index table; no other original or kit recipe is adopted. This is a verified private partial model, not a finished public schematic.

## Released tag PCR review, 3 December 2026

For the representative rPVL tag, the published i7 primer has a 19-base footprint on the released strand. Its first copy creates the complementary template for a 20-base i5 footprint. The two contacts belong to one physical PCR. The model computes an indexed product from those contacts and leaves the original organic remnant on the released template class.

## Same-cell RNA preparation and library handoff

The defining Key Resources Table identifies GenNext RamDA-seq RMD-101.
The scRNA-seq Methods (line 350) delegate that branch to the manufacturer
and cite Hayashi et al. (2018). The November 2020 RMD-101 manual,
sections 3.1–3.6, supplies inferred stages from lysis of the retained
cell through genomic DNA digestion, RT-RamDA, second-strand cDNA synthesis,
and cleanup. The manual then specifies a separate Nextera XT tagmentation,
neutralization, indexing and library cleanup. This cDNA library feeds the
study's separate qPCR allocation and paired 151-base sequencing.
[TOYOBO RMD-101 instructions 202011](https://www.toyobo-global.com/sites/default/static_root/products/lifescience/support/manual/RMD-101%20manual%28EN%29.pdf)

Hayashi's published Methods 182–184 describe the predecessor RT-RamDA
chemistry using its own enzyme and primer preparations. The graph takes
the commercial reagent roles from the manual. The actual study
manual revision, primer mix variant, sample index selections, exact
covalent products and read geometry remain open. No reads were sampled.
[Hayashi et al. (2018)](https://www.nature.com/articles/s41467-018-02866-0)

GEO GSM4587397 and GSM4587398 identify iPS A03 and A04 RamDA
libraries from the RNA branch. SRR11907647 and SRR11907648 are paired
NovaSeq 6000 runs averaging 302 bases per spot, consistent with the
151-base mates in the Methods. GEO describes trimming and mapping the
RNA reads against GRCh38. These records leave the glycan barcode library
and the native RamDA primer contacts unassigned. No reads were sampled.
[GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151642)
[NCBI run metadata](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX8454229%2CSRX8454230)


## Selected archive metadata

STAR Methods report paired MiSeq reads for the released tags and paired NovaSeq reads for the separate same-cell RNA library. Barcode analysis describes trimming three leading bases before matching lectin tags without assigning that operation to one mate. GSE151642 lists the RNA runs only for this comparison. iPS A03/A04 (GSM4587397/8) match SRR11907647/8, both paired NovaSeq deposits with an average of 302 bases per spot. That aggregate supports the pairing; the individual 151-base read settings come from the Methods. Glycan counts are distributed in supporting tables and these runs do not establish the MiSeq index mask. [GEO RNA series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151642)

The private lectin-tag view derives a representative indexed PCR duplex
from the two local copy steps supported by the published rPVL reporter
and Table S15 primer families. The 5′ photorelease remnant belongs to
the original reporter. The same indexed daughter view carries through
AMPure purification, separate MultiNA allocation and MiSeq submission.
The model leaves exact well assignments and acquired index roles open.
The separate RNA preparation is still bounded by the historical
GenNext RamDA kit and its occupied contacts.

## Matched RamDA read fields

Original SRA XML for iPS A03/A04 (SRX8454229/30) confirms each mate
stores exactly 151 bases in SRR11907647/8. This applies only to the
same-cell transcript branch. The early readout separately shows the
representative rPVL reporter library and the physically distinct i5/i7
well indexes. Historical primer contacts and physical index cycles
remain open. [A03 run](https://www.ncbi.nlm.nih.gov/sra/SRR11907647) · [A04 run](https://www.ncbi.nlm.nih.gov/sra/SRR11907648)

## Nextera XT RNA library (2026-12-20)

The remaining `unassembled` hold concerned the RNA branch's kit revision
and occupied primer sites. The RMD-101 manual continues the RamDA cDNA
through the standard Nextera XT route. Under the 2026-12-20
standard-chemistry rule the page now draws it 🟡 inferred: Tn5 joins
s5/s7 mosaic-end adapters with nine-base gaps, the gaps are filled at the
start of the index PCR, and Nextera XT i5/i7 primers add P5/i5 and P7/i7.
The NovaSeq readout uses the Nextera Read 1 and Read 2 primer sites.
Index members and index acquisition remain unreported, and so do the
library-quantification qPCR primers, which are recorded as a PCR primer
exception. The photocleavable linker remnant stays on the released tag
template and does not enter the indexed lectin library.
