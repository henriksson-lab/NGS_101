# LINNAEUS — RFP scars and transcriptome readout

Spanjaard et al. (2018), *Simultaneous lineage tracing and cell-type identification using CRISPR–Cas9-induced genetic scars*, [10.1038/nbt.4124](https://doi.org/10.1038/nbt.4124).

## Sources and conditional version

Selected originals: **accepted author manuscript PMC5942543**, Methods **Scar detection in bulk samples** and **Transcriptome and scar detection in single cells** (82–90), plus source recorder overview; **published publisher SI MOESM11**, Table 1, rendered original PDF p. 41, checked for actual primer row assignment/line wraps; and final publisher HTML, whose identity/abstract are accessible but whose body is explicitly a **subscription preview**, without final Methods. The manuscript SI is separately cached and was not substituted for the publisher SI. The standard fetcher and full-bundle oligo scraper were run, then the displayed primers were checked in the rendered published Table 1.

Operational graphs are conditional accepted-manuscript routes; the published SI primer inventory is separately qualified. Matching named components does not establish complete article-version equivalence. No current Chromium recipe is substituted for its unreviewed historical original. These capped checks do not establish a complete source/linked-material or missing-information review.

## Recorder context

🟢 The source uses Zebrabow M with **16–32 independently integrated RFP reporters**, scarred by a guide targeting RFP. This differs from a single compact multi-target GESTALT array. Reporter creation/scarring occurs upstream of library preparation. The model records inherited scars as structured lineage barcodes, independent of a present-cell identifier, transcript UMI and sample index. It does not predict scar sequences, integration positions, one unique scar per cell, or indel frequencies.

## Single-cell route

🟢 Historical Chromium PN-120233 encapsulates cells and barcoded beads, followed by lysis and polyT RT. Cell barcode, UMI and adapter components are stated, but their exact lengths/order and historical kit guide remain unassembled. After pooling and initial amplification, the **whole cDNA mixture is split in half**. The first half is fragmented and continued into a conventional transcriptome library. The second half is **unfragmented**, undergoing two RFP-targeted PCRs with nested forward primers and a reverse adapter primer. The allocation is not a physical purification of RFP versus other transcripts; source reaction mixtures remain heterogeneous until an actually described separation.

🟢 The source reports NextSeq 500 paired-end 75 and HiSeq 2500 paired-end 100, without resolving this generic model's exact sample/run-primer mapping. Scar and transcript reads retain matching cell/UMI identity. Computational scar truncation to 75 nt, error filtering and lineage-tree reconstruction do not physically trim DNA or remove molecules during preparation.

## Bulk routes

🟢 Genomic DNA: heat source samples in 50 mM NaOH at 95°C for 20 min, neutralize with one-tenth volume of 1 M Tris-HCl pH 8.4, and take 20 µL for barcoded RFP PCR. Neutralization is not a purification. Pool sample-barcoded PCR products, perform AMPure cleanup, then add Illumina adapters in a second PCR. Two symbolic samples/primer members show physical pooling without assigning particular experimental animals to those oligos. Untransferred lysate remains unresolved, not discarded by assumption.

🟢 Bulk RNA: source TRIzol isolation is followed by isopropanol precipitation, two 75% ethanol washes and air drying. Source polyT/SuperScript II RT at 42°C for 2 h precedes the same specifically cited bulk RFP PCR/pooling/cleanup/adapter-PCR route. It does not acquire a single-cell barcode or UMI merely because the single-cell assay uses them. Exact TRIzol phase chemistry and polyT primer length remain unassembled.

## Published primer inventory

| Published Table 1 input | Sequence, 5′→3′ |
|---|---|
| Single-cell RFP forward 1 | `{{= chem.RFP1 }}` |
| Single-cell RFP forward 2 | `{{= chem.RFP2 }}` |
| Single-cell reverse | `{{= chem.REVERSE }}` |
| Bulk reverse | `{{= chem.BULK_REVERSE }}` |
| Bulk forward 1 | `{{= chem.bulk_forward('a').top() }}` |
| Bulk forward 2 | `{{= chem.bulk_forward('b').top() }}` |

The forward bulk primers differ in their inline sample barcode. The displayed two members carry distinct source eight-base windows; no source-specific sequencer i5/i7 orientation is inferred from those inline sample tags. Canonical matching Read1/Read2 sequence regions are imported, without assuming a canonical full library recipe. The sgRNA-synthesis primers in the same table concern recorder editing and are not sequencing-library primers.

## Boundaries and remaining work

No scGESTALT/inDrops or CARLIN recipe is imported. Related recording concepts alone do not establish exact method ancestry. Full final-version Methods, historical Chromium chemistry/version, recorder/primer/product/end geometry, bulk adapter-PCR oligos, exact run/primer geometry, remaining original/linked sources and independent review remain pending. All previews are private and incomplete; no absent-information claim is accepted.

## Bounded publication follow-up (2026-10-30)

The associated accepted manuscript Methods82–90 provides the operational bulk and single-cell recovery routes. Published SI Table1p41 separately supplies selected source primers; it does not establish whole final/accepted Methods equivalence. The required `unassembled_source` historical-kit/final-version/whole-strand/read scope remains uncovered. Historical ChromiumPN120233 identity and full primer/product chemistry remain unassembled; changing an endpoint kind is not a substitute for that source/model work.

The limited provenance fix represents the bead oligo introduced once during encapsulation as a co-present produced component subsequently used by RT. This is bookkeeping of the same droplet mixture, not an isolated physical fraction or a second fresh bead addition. Cell-identity/UMI metadata remain attached to the retained oligo component; full historical body/order/widths are not supplied by platform name. The independent bulk-RNA route now types the source1mMdNTP contribution separately from SuperScriptII/RNaseOUT catalytic supplies, with packaging and per-base/total concentration convention unassigned. Literal per-variant reviewed input/step lists replace runtime graph enumeration.

The accepted operational sequence and published primer inventory remain separately qualified. Half of the amplified whole-cDNA mixture goes to transcriptome fragmentation and half remains unfragmented for nested scar PCR; this is an allocation, not perfect modality purification. Computational75nt trimming remains separate from reported sequencing runs. Two existing originals only; no new acquisition/source expansion, final-version equivalence or accepted absence finding. Private model and notes status retained.

## Historical PN-120233 transcriptome handoff

The accepted Methods names PN-120233 and delegates the fragmented transcriptome half to the manufacturer’s workflow. The [10x Genomics CG00026 Rev B guide](https://teichlab.github.io/scg_lib_structs/data/10X-Genomics/CG00026_Chromium_Single_Cell_3__Reagent_Kits_User_Guide_RevB.PDF) names that exact kit on its cover. Its introduction identifies a 14-nt cell barcode and a 10-nt randomer. The kit’s transcriptome read allocation in §5 is cDNA in Read 1, randomer in Read 2, cell barcode in i7, and sample index in i5. This allocation describes the vendor transcriptome library. The study’s exact multiplexing and the separate scar-library read layout remain open.

🟡 The private graph now applies the guide’s fragment size selection and end repair plus A-tailing to the transcriptome half. The representative duplex has one 3′ dA at each end. The guide places Read 1 adapter ligation and sample-index PCR after this preparation. The study-specific oligo strings, exact guide revision used, and full strand geometry remain open. The guide prose lists primer components together, while its final-library figure depicts the cell barcode between P7 and Read 2. The model uses the guide’s component widths without inferring the complete synthesized bead-oligo order. This bounded update covers only analytical library preparation from prepared zebrafish samples.

## Scar PCR product boundaries

The accepted Methods and published Supplementary Table 1 support the primer-derived ends of representative successful scar amplicons. The first unfragmented single-cell PCR leaves both original template contacts unresolved. Its duplex product class carries the copied end for the source reverse primer, so the second PCR verifies that one contact on the incoming duplex. The nested forward site and intervening reporter and Chromium barcode regions remain unresolved.

In the bulk DNA and RNA branches, the first PCR places distinct inline barcodes in the illustrated products. The pooled product class carries the common primer-derived ends and a variable inline barcode through AMPure cleanup. The second PCR draws this precursor. The exact adapter-addition primer identities and contacts remain open.

## Transcriptome ligation and indexing handoff

For the fragmented zebrafish transcriptome half, the accepted Methods
delegate library preparation to the PN-120233 Chromium workflow.
CG00026 Rev B §4.4 identifies the R1 Adaptor Mix and DNA ligase.
The guide separates the two post-ligation SPRIselect cleanups from
sample-index PCR, and lists the SI-PCR Primer and an individually
selected Single Cell 3′ Sample Index in that PCR. Two post-PCR
SPRIselect cleanups recover the sequencing library. The private
transcriptome workflow now shows these as separate operations.

The guide does not establish the study’s exact kit revision, original
R1 adapter orders, selected index or PCR landing positions. The
ligation and PCR panels preserve their actual operation types with
open geometries. This update covers the endogenous transcriptome
library handoff. [CG00026 Rev B, Library Construction](https://teichlab.github.io/scg_lib_structs/data/10X-Genomics/CG00026_Chromium_Single_Cell_3__Reagent_Kits_User_Guide_RevB.PDF)

## Larva 1 scar and transcriptome readouts

The GSE106121 family identifies Larva 1 scar as GSM2830049 / SRX3320753
and Larva 1 mRNA as GSM2830056 / SRX3320760. The scar runs SRR6211477
and SRR6211478 are paired HiSeq 2500. Each stores fixed fields of
130, 14 and 16 bases. Their XML lacks a per-field read specification. The
historical Chromium transcriptome read assignment above is a
vendor reference. Native field roles in the scar run remain open.

The cell barcode links the two libraries. Scar cDNA supplies lineage
evidence, while endogenous cDNA supplies cell-state evidence.
The UMI groups copies of a sampled transcript within a cell. The
75-base scar analysis window is defined computationally.
[Associated manuscript, Mapping and filtering of single cell scar data](https://pmc.ncbi.nlm.nih.gov/articles/PMC5942543/)
[Official GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106121)
[Official scar SRA run](https://www.ncbi.nlm.nih.gov/sra/SRR6211477)

## Published version of record read (2026-12-22)

The published article PDF (`user_nbt.4124.pdf`, Nature Biotechnology 36, 469–473) is now on disk. Its Online Methods sections **Scar detection in bulk samples** and **Transcriptome and scar detection in single cells** (text lines 776–820 of the `.txt` twin) agree with the accepted-manuscript text used above: alkaline DNA preparation and 20 µL PCR aliquot, RFP-specific barcoded primers, pooling, AMPure cleanup and a second PCR adding Illumina adapters; TRIzol RNA, polyT/SuperScript II RT at 42 °C for 2 h; Chromium PN-120233 capture, half/half split of the first-amplified cDNA, two nested RFP PCRs with a reverse primer "binding to the adaptor site", Bioanalyzer QC, NextSeq 500 2×75 and HiSeq 2500 2×100. The user-supplied MOESM11 SI is byte-identical to the publisher SI already read. No chemistry in the model changes; the published Methods are now the authority for these routes.

🔴 **Apparent conflict between kit and scar primers (published).** The Methods name PN-120233, which the vendor guide CG00026 Rev B identifies as the v1 Single Cell 3′ kit. In that kit the gel-bead primer carries P7 and Read 2 next to the 14-nt barcode, and Read 1 is added only after shearing (CG00026 Rev B lines 960–975, 2832–2835). The published single-cell scar primers (SI Table 1) instead use the 3′ 22 nt of TruSeq Read 1 as the reverse "adaptor" primer and put a Read 2 handle on the nested sense RFP primer. Both RFP forward primers are sense-strand reporter sequence pointing toward the poly(A)/bead end. On unfragmented v1 cDNA that end carries Read 2/P7, not Read 1, so the published reverse primer has no site there. The primer design fits a bead that carries partial Read 1. The model cannot assign the scar amplicon or its read layout until this is resolved. The SRA field widths (130/14/16 in both the Larva 1 scar and mRNA runs) do not resolve it. A bounded sample of SRR6211477 reads (does read 1 hold a 16+10 barcode/UMI next to partial Read 1, or does i7 hold a 14-nt barcode?) would. The conflict is recorded in `catalogue/published_discrepancies_extra.tsv`.

🟡 The bulk second-PCR primers are not printed. The bulk primer handles are TruSeq Small RNA adapter sequences (forward handle `CCTTGGCACCCGAGAATTCCA` = RA3 complement region used by RPI primers; reverse `GTTCAGAGTTCTACAGTCCGACGATC` = RA5). Under the standard-vendor rule, RP1 and an RPI index primer from the TruSeq Small RNA kit are the likely adapter-PCR primers. This is inferred and not yet modelled.

## Read check of the scar and transcriptome libraries (2026-12-23)

Bounded sample: the first 20,000 spots of SRR6211477 (Larva 1 scar, GSM2830049 / SRX3320753) and, as a control, of SRR6211485 (Larva 1 mRNA, SRX3320760). The download script, reads and manifest are in `/husky/temp/linnaeus_reads/`, outside the repository. The cited library method (PN-120233 guide CG00026 Rev B) was reviewed before sampling. The read headers name a NextSeq 500 instrument (`NS500648`) for both runs. Each spot stores three fields of 130, 14 and 16 bases.

- 🟢 (read observation) The 14-base field matches the Cell Ranger v1 whitelist `737K-april-2014_rc.txt` as written in 71.8% of scar spots and 71.9% of mRNA spots. Only 0.02% match as the reverse complement. The 16-base field matches the v2 16-nt whitelist in 0.005% of spots. No 16-nt v2 barcode followed by a 10-nt UMI is present.
- 🟢 (read observation) In the 16-base field, positions 1–10 are near-uniform: there are 14,329 distinct 10-mers in 20,000 scar spots. Positions 11–16 are not the poly(T) expected after a v1 Read 2 UMI. They are A-rich in the mRNA run (A in 90–96% at positions 11–13) and homopolymer-rich in the scar run.
- 🟢 (read observation) In the scar run, the 130-base field begins with the gene-specific 24 nt of published nested primer RFP2 (`GAGTTCAAGACCATCTACATGGCC`) in 87.7% of spots, and with its first 12 nt in 91.5%. No 15-nt TruSeq Read 1, Read 2, P5 or P7 probe and no published reverse primer occurs in that field, on either strand. The scar inserts are longer than 130 nt. In the mRNA run, the same field is cDNA, with the template-switch handle `AAGCAGTGGTAT` at the start of 1.5% of spots.
- 🟡 Consequence: both libraries carry v1 (PN-120233) gel-bead barcodes in the 14-cycle field, as CG00026 Rev B describes. This settles the bead question on the side of v1. The scar read starts at the base after the TruSeq Read 2 handle of RFP2, so it was probably primed from that handle.
- 🔴 What stays open: the published reverse primer `CTACACGACGCTCTTCCGATCT` shares its 3′-terminal 13 nt (`GCTCTTCCGATCT`) with TruSeq Read 2. It could therefore prime on the bead's Read 2 site. But that site lies between the UMI and the barcode, so the product would lose the barcode and P7, which the reads contradict. Three things are still unassigned: how the scar library keeps the v1 barcode, which oligo supplies the flow-cell ends at the RFP end, and the physical role of the 16-cycle field. The published discrepancy stands, now narrowed to the primer, with the kit settled. The page stays held.
