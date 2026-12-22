# enTRAP-seq (oxidative DNA)

[Fang and Zou, published defining article](https://doi.org/10.1021/acs.biochem.9b00782), *Genome-Wide Mapping of Oxidative DNA Damage via Engineering of 8-Oxoguanine DNA Glycosylase*, online2019/issue2020.

**Update 2026-12-22:** the published article and both SI files are now on disk and read; see
"Published article and library chemistry" at the end. The early capped-pass paragraphs below
are kept as history.

🟢 The published ACS indexed identity, abstract and supporting-information index were inspected. The standard source fetch returned no open full text; direct publisher access returned403. The primary index lists a PDF containing materials/methods, model sequences and binding/enrichment assays, plus an XLSX of high-confidence peak annotations. No exact downloadable SI identity was verified in this capped pass. The whole-bundle mandatory scraper ran on the empty source bundle and returned no sequence; that is not evidence of sequence absence.

🟡 This remains an uncollected method identity. The discovery record proposes a noncovalent engineered hOGG1 binding/enrichment boundary, but complete chemistry originals have not been obtained/read here. No reaction graph, enzyme implementation, oligo ordering, ends or inherited recipe is fabricated from abstract/review descriptions. The unrelated plant ENTRAP-seq name is excluded.

## Needed and deferred

The actual published main/full Methods and its named materials/methods PDF supplement are needed. The exact supplement download URL remains unassigned; it is not guessed. Standard retrieval is recorded in the external manifest. Two source identities were exposed: primary article identity/abstract and embedded SI contents preview. These were inspected only in indexed primary material, not a complete source or absence audit. Vendor and linked predecessor chemistry remain unreviewed. No accepted missing-information claim.

## Follow-up library handoff check

The indexed published abstract locates the sequencing experiment in mouse embryonic fibroblast genomic DNA. The publisher’s supporting-information listing identifies a Methods PDF and a separate high-confidence peak annotation workbook. The Methods PDF itself and the full article could not be opened in this pass. The library input and reagent handoff therefore remain open. No reads were sampled while those procedural originals remain unread.

## Recovered original and first private workflow

The publisher's Figshare record identifies Supporting Information
bi9b00782_si_001.pdf by the parent DOI and file checksum. Pages S2–S3
describe the mouse genomic workflow, including fragmentation, model
spike-ins, the Fpg control allocation, matched input, metal-affinity
capture, wash and elution. The private page traces the untreated
enriched route and its matched input into separate size-selected
libraries. The selected DNA interval is from the synthetic OG
sequence 1 spike-in in Table S2. Its modified residue stays on the
physical DNA and has no assigned mouse genomic coordinate.

The study names NP604 and HiSeq X Ten. The kit's edition, library
oligos, occupied primer sites and complete read geometry remain open.
The separate Fpg control is reserved without assigning its downstream
chemistry in this preview. No reads were sampled.
[Original Supporting Information](https://doi.org/10.1021/acs.biochem.9b00782.s001)

## Library size selection and QC

The Supporting Information and deposited mouse sample record agree
on 0.55× and 0.2× post-PCR bead additions for the 300–500 bp
library. The inferred double-sided transfer keeps the first
supernatant and recovers the second bead-bound fraction in each
production stream. Capillary electrophoresis has its own analytical
aliquot. The exact NP604 adapter and PCR geometry remain open.
[Study sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4059846)

## Matched enriched library and vendor adapter reference

The MEF_enrich_1 sample matches SRR10067370. Its HiSeq X Ten archive
reports 150 stored bases for each mate. Both reads map copied genomic
DNA. The assay infers enriched regions from coverage relative to
controls, while the 8-oxoG label in the molecular view denotes the
original chemical lesion. The synthetic OG spike-in is a separate
molecule in the preparation.
[Selected GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4059847) · [Matched SRA run](https://www.ncbi.nlm.nih.gov/sra/SRR10067370)

Both the supplement and sample submission print NP604. The 2017
Vazyme catalogue gives the same product name under ND604. The
manufacturer's N805–N808 sheet shows one compatible architecture,
including the universal arm, fixed opposite flank and eight-base
index window. The preview labels this inference and checks the
compatible Read 1 contact. The actual kit revision, installed adapter
and index, native ligation junctions, Read 2 primer and reported index
acquisition remain open. No public reads were sampled.
[2017 Vazyme catalogue](https://www.interchim.fr/ft/S/SHVAZa.pdf) · [Vazyme adapter sheet](https://www.cellagentech.com/content/product_files/Vazyme/N805_N806_N807_N808_VAHTS_DNA_Adapters_Set3-Set6.pdf)


## Matched unenriched input archive

The authors designate GSM4059846 as MEF_input_1, with neither enrichment
nor Fpg treatment. Its original SRX6800996 experiment package links
SRR10067369. The run lists the HiSeq X Ten platform and stores two
150-base mates with zero length standard deviation. This is the
independent input library for the MEF_enrich_1 comparison. Instrument
cycle and index acquisition settings remain open.
[Author’s input sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4059846) ·
[Input run](https://www.ncbi.nlm.nih.gov/sra/SRR10067369)


## Published article and library chemistry (2026-12-22)

The user supplied the published *Biochemistry* 2020, 59, 85–89 Communication
(`user_entrapseq_bi9b00782.pdf`) and the ACS SI package: `bi9b00782_si_001.pdf`
(byte-identical, md5 d3065bf5…, to the Figshare copy read earlier) and
`bi9b00782_si_002.xlsx` (high-confidence OG peak annotation; analysis output, no
chemistry). The mandatory scraper ran on the whole bundle.

🟢 The article text (pp. 85–87) agrees with the SI route already modelled: K249Q hOGG1
binds 8-oxoG:C noncovalently (gel shift, ITC Kd ≈ 20 nM); the genomic workflow is
borohydride-free to avoid nonspecific cross-linking; MEF genomic DNA is fragmented
enzymatically; half the sample is pre-treated with Fpg as the excision control; peaks
are called enriched-vs-input and Fpg-sensitive. The borohydride trapping and the
Fpg/scOGG1 comparisons in Figures 1–2 are model-sequence development experiments, not
the genomic library route. The article adds no library oligo, adapter or read detail; it
defers methods to the SI. No published error or conflict was found.

🟡 Library construction: the SI says only "VAHTS Universal DNA Library Prep Kit for
Illumina (Vazyme, NP604) following the manufacturer's guidelines". Under the 2026-12-20
standard-vendor-chemistry rule the page now draws the standard kit workflow as
inferred: end repair and dA-tailing, TA ligation of an indexed Y adapter, bead cleanup
and PCR with outer P5/P7 primers. Adapter sequences are verbatim from the Vazyme
N805–N808 sheet for ND604 (Universal Adapter
`{{= entrap_seq.UNIVERSAL_ADAPTER }}`; DNA Adapter 96-X
`GATCGGAAGAGCACACGTCTGAACTCCAGTCAC-IIIIIIII-ATCTCGTATGCCGTCTTCTGCTTG`). Vazyme does
not print its PCR primer-mix sequences; the outer P5 and P7 primers are inferred, and
the 96-X member and index acquisition stay unassigned. The Read 1, Read 2 and i7 index
sequencing-primer contacts are computed on the inferred library. The Fpg-treated
control library follows the same route and is not drawn separately.
