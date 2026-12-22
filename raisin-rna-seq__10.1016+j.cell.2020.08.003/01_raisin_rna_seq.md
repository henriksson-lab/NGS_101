# RAISIN RNA-seq — intact nuclei with ribosome-bound RNA

## Plate library construction and readout

The selected route follows mouse colon RAISINs sorted by well. RNA is purified with RNAClean, reverse-transcribed from the printed anchored oligo(dT) with the locked template-switching oligo, amplified with the single SMART primer and recovered twice with AMPure. At this point the retained product is amplified cDNA. Nextera XT (FC-131-1096) tags fragments of that cDNA. Their original full-length SMART ends and new fragment ends are distinct.

The cited Shekhar plate preparation delegates the base SMART-seq2
procedure to Picelli’s 2014 protocol. Steps 8–11 place the TSO in the
reverse-transcription mix before copying and switching. The diagram
carries the RAISIN-specified locked TSO through that same incubation.
Picelli’s enzyme and timing apply to the historical recipe. The selected
RAISIN preparation uses its stated Maxima enzyme and leaves the exact
incubation settings open. [Picelli et al., steps 8–11](https://link.springer.com/content/pdf/10.1038/nprot.2014.006.pdf) ·
[Shekhar et al., plate-based RNA-seq experiments](https://pmc.ncbi.nlm.nih.gov/articles/PMC5003425/)

The 2019 Illumina adapter table prints both transposase transfer strands. The model uses the named kit's s5 and s7 stock arms to show an illustrative fragment with opposite 5′ transfers and two nine-base gaps. The first extension in the cited Nextera XT reference fills the recessed 3′ ends before PCR cycling. The known stock windows remain visible through the indexed product. Their positions give compatible Nextera sequencing-primer contacts. [Illumina Adapter Sequences v11, pp. 3–4](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/media/documents/2019-illumina-adapter-sequences-1000000002694-11.pdf)

The study specifies custom barcode adapters and offers their sequences upon request. Exact adapter orders, outer 5′ and 3′ ends, and the number, width and register of the physical index windows remain open. NextSeq 500 with the 75-cycle high-output v2 kit establishes the sequencing platform and reagent capacity. The reported text leaves the actual acquisition cycles open. The sample pool combines 384 independently barcoded wells.

The Cell STAR Methods identify mouse SMART-Seq2 FASTQs in SCP1038, and the portal labels the mouse colon plate dataset with the `ss2` prefix. The file-list API returns HTTP 401. The complete mouse-only HCA index lists 171 FASTQs for the separate 10X v2 preparation. The matching plate run identity, mate layout and clipping remain open. [Single Cell Portal, SCP1038](https://singlecell.broadinstitute.org/single_cell/study/SCP1038/the-human-and-mouse-enteric-nervous-system-at-single-cell-resolution), [HCA project](https://explore.data.humancellatlas.org/projects/7be05025-9972-493a-856f-3342a8d1b183).

## Sources read

- 🟢 Drokhlyansky *et al.*, “The human and mouse enteric nervous system at single cell resolution,” *Cell* (2020), DOI `10.1016/j.cell.2020.08.003`, PMCID `PMC8358727` (defining paper and STAR Methods).
- 🟢 Shekhar *et al.*, *Cell* (2016), DOI `10.1016/j.cell.2016.07.054`, is the plate-library procedure explicitly cited by the defining paper's STAR Methods. Picelli *et al.*, SMART-seq2, DOI `10.1038/nmeth.2639`, is the earlier chemistry family; it is not the procedure directly cited at this point.

- Bounded pass 2026-10-17 (round breadth-first-13): published PMC8358727 JATS STAR Methods lines 1032–1039 (CST/TST composition), 1041–1054 (FACS into TCL/1% β-ME), 1056–1072 (whole-transcriptome amplification, library construction, sequencing), Key Resources 2915–2972 (Maxima H Minus EP0753, KAPA HiFi KK2602, RNAClean, AMPure XP, Nextera XT FC-131-1096, NextSeq 500 high output v2 75-cycle FC-404-2005) and 3030–3041 (Oligonucleotides); cited Shekhar *et al.* 2016 PMC5003425 JATS “Plate-based RNA-seq experiments” lines 288–294 (2.2× RNAClean, 21 cycles, 0.075 ng cDNA, ¼ Nextera XT volumes). Scraper hits at PMC8358727 lines 3225–3246 are unrelated Key-Resources template placeholders (siRNA, morpholino, GFP primer), and the Shekhar table at lines 276–284 holds Drop-seq oligos, not plate-library oligos. The author-manuscript PMC figure and table download routes were historically gated. The corresponding publisher Tables S1–S6 are cached separately; Figure S1’s exact PMC PDF route returned an HTML page on recheck (request 207).

## Molecular interpretation

- 🟢 RAISIN means **Ribosomes And Intact Single Nucleus**. Its CST extraction buffer contains 0.49% CHAPS, 146 mM NaCl, 1 mM CaCl2, 21 mM MgCl2 and 10 mM Tris pH 8.0; the isolated nucleus retains rough ER, attached ribosomes and ribosome-bound RNA.
- 🟢 In the plate implementation, one RAISIN is sorted into TCL with 1% β-mercaptoethanol. RNA is purified with RNAClean XP, reverse-transcribed from oligo-dT with Maxima reverse transcriptase (Key Resources: Maxima H Minus, EP0753) and a locked TSO, amplified for 21 cycles with KAPA HiFi HotStart ReadyMix, and the cDNA is purified twice with AMPure XP.
- 🟡 The cited Shekhar *et al.* plate procedure (the base the paper modifies) used 2.2× RNAClean SPRI beads without final elution, 0.075 ng cDNA per cell and ¼ of the standard Nextera XT volume for tagmentation and final PCR. The RAISIN paper does not restate these values, so they are inherited by citation, not confirmed for RAISIN libraries.
- 🟢 Amplified cDNA is converted with Nextera XT plus custom barcode adapters, pooled 384 wells at a time and sequenced on NextSeq 500 (Key Resources: high output kit v2, 75 cycles). 🟡 Acquired read/index allocation is unassigned in this model; the named kit alone does not assign a mask.
- 🟢 The paper also implements droplet RAISIN RNA-seq on GemCode v2. The separate MIRACL-seq page shows that endpoint because deliberate droplet overloading is MIRACL-seq's defining change.
- 🟢 The paper's Key Resources Table prints the reverse-transcription primer as `5′-AAGCAGTGGTATCAACGCAGAGTACT(30)VN-3′`, the locked template-switching oligo as `5′-AAGCAGTGGTATCAACGCAGAGTACrGrG+G-3′`, and the PCR primer as `5′-AAGCAGTGGTATCAACGCAGAGT-3′` (PMC8358727 full-text XML, Oligonucleotides table). Preserve `rG` and `+G` as written: they denote the ribonucleotide and locked-nucleotide chemistry at the TSO 3′ end.
- 🔴 The plate-library Methods state that custom Nextera XT barcode-adapter sequences are “available upon request”. Their exact members remain unassigned here; this statement is not a completed publication-wide disclosure audit.

## Final readout

The plate workflow is full-length SMART-seq2-like transcript capture from both nuclear RNA and ribosome-bound exterior mRNA. The current model shows candidate internal Nextera XT sites from the named stock. The native custom outer ends, index identities and acquired read mask remain open.

## Native graph migration (2026-10-18, batch04)

Inspected: Published2020 PMC8358727 Methods1032–1076 and KeyResources oligos3032–3040; explicitly cited Shekhar2016 PMC5003425 plateMethods288–294, contrasting adjacent Drop-seq reagents/run choices. Mandatory whole-bundle scraper completed; no preprint/vendor recipe substituted.

Removed queued Nextera endpoint/defaults and rare-cell workflow constructors. Native selected plate graph separates nucleus/ribosomes/RNA components, TCL lysis and purified RNA populations. Source modifiedRT/lockedTSO/PCR oligos are retained; a clearly inferred representative switched ssDNA preserves copied handle and known source primer relation, without attaching the physical TSO covalently. RNA templates and remaining TSO are molecular/unresolved. Actual switched ssDNA enters21cycle preamplification, whose source duplex products enter twoAMPure recoveries. Native tagged-strand classes, rather than expected final XT library, enter indexing PCR. Nonamplifying products and unselected particles are unresolved rather than falsely discarded. Custom XT endpoints have unknown sample-index features/widths; no default8nt indices or fixed36nt fragment length. Source75-cycle kit does not establish acquired read/index split. GemCode droplet RAISIN and cited predecessor run masks remain separate.

Deferred: Native switch junction heterogeneity/first-copy proof, exact custom XT adapter/index/primer members and gap geometry; exact acquired read/index allocation and native terminal cleanup scope remain unassigned. Shekhar0.075ng/quarter reactions are explicitly inherited plate scope, not Drop-seq primers or run recipes. This capped pass does not establish complete molecular proof or publication-wide absence.


## Plate cDNA preamplification

The published Key Resources Table prints the RT primer, locked TSO and single SMART amplification primer. The representative switched cDNA carries both primer sites, but the first extension starts on the copied TSO tract of the single strand. The resulting duplex supplies the two opposing sites within the same 21-cycle program. The RT-terminal-C register stays symbolic. The final custom Nextera XT oligos and acquired sequencing layout remain open.


The SMART PCR geometry uses the paired intermediate produced by the
first copy. The amplicon is derived from its inward primer sites and
carried through both reported AMPure XP recoveries. Native custom
Nextera XT index members and first-cycle contacts remain unassigned.

## Plate sample metadata and supplementary follow-up

Publisher Table S2 links mouse identifiers and sample identifiers to the
`Mouse Colon (Plate)` summary. It reports per-group counts and gene and
`nUMI` metrics. These are sample summaries. In the STAR Methods, the plate
FASTQ pipeline demultiplexes the well libraries and estimates transcript
abundance with RSEM. The explicit molecular UMI extraction belongs to the
separate droplet pipeline. The plate workbook does not establish a molecular
UMI, barcode position, library primer order, individual archive file, or
acquisition cycle schedule. [Publisher Table S2, Mouse Colon (Plate)](https://ars.els-cdn.com/content/image/1-s2.0-S0092867420309946-mmc2.xlsx) ·
[STAR Methods, Processing FASTQ reads into gene expression matrices](https://doi.org/10.1016/j.cell.2020.08.003)

Official BioStudies Figure S2 is the inspected author-manuscript attachment.
It shows reproducibility and downstream classification of the plate-based
atlas, including sample, age, sex, collection time and tissue position
annotations. The Shekhar attachment `NIHMS807574-supplement-13.xlsx` appears
beside a riboprobe-primer table caption in the author-manuscript JATS. The
actual linked workbook is a GO-PCA enrichment table with gene lists. Both
inspected originals have downstream analysis scope. [RAISIN supplementary Figure
S2](https://www.ebi.ac.uk/biostudies/files/S-EPMC8358727/NIHMS1728589-supplement-Figure_S2.pdf) ·
[Shekhar original supplement-13 workbook](https://www.ebi.ac.uk/biostudies/files/S-EPMC5003425/NIHMS807574-supplement-13.xlsx)

Publisher Tables S3–S5 report expression markers, differential-expression
statistics and inferred cell interactions. The sheet legends describe
downstream analyses. The plate library’s custom indexing orders remain open.
[Table S3](https://ars.els-cdn.com/content/image/1-s2.0-S0092867420309946-mmc3.xlsx) ·
[Table S4](https://ars.els-cdn.com/content/image/1-s2.0-S0092867420309946-mmc4.xlsx) ·
[Table S5](https://ars.els-cdn.com/content/image/1-s2.0-S0092867420309946-mmc5.xlsx)

The recovered author-manuscript Figure S3 shows expression distributions
across the annotated mouse colon neuron classes. Published Table S6
tabulates modeled singlet and multiplet rates for the independent
MIRACL-seq droplet assay. Neither supplies the plate adapter orders or
acquired positions. [Original Figure S3](https://www.ebi.ac.uk/biostudies/files/S-EPMC8358727/NIHMS1728589-supplement-Figure_S3.pdf) ·
[Publisher Table S6](https://ars.els-cdn.com/content/image/1-s2.0-S0092867420309946-mmc6.pdf)

Three recovered Shekhar attachments have distinct downstream roles.
The 16-page PDF is a clustering tutorial for a Drop-seq count matrix.
Workbook 9 contains Table S1, the Drop-seq cell quality table, and
workbook 10 contains Table S2, the marker and cluster-assignment sheets.
Those are the contents of the actual files. The manuscript’s inline
numbering associates the workbook filenames with different captions.
The identifiers and metrics in these workbooks describe the Drop-seq
comparison. The selected RAISIN plate adapter orders remain open.
[Clustering tutorial](https://www.ebi.ac.uk/biostudies/files/S-EPMC5003425/NIHMS807574-supplement-8.pdf) ·
[Quality metrics workbook](https://www.ebi.ac.uk/biostudies/files/S-EPMC5003425/NIHMS807574-supplement-9.xlsx) ·
[Marker and cluster workbook](https://www.ebi.ac.uk/biostudies/files/S-EPMC5003425/NIHMS807574-supplement-10.xlsx)

The recovered Shekhar attachments document the Drop-seq quality checks, cluster gene enrichment and the nested PCR used to make antisense FISH probe templates. The custom RAISIN plate oligo orders remain open. [Figure S1](https://www.ebi.ac.uk/biostudies/files/S-EPMC5003425/NIHMS807574-supplement-1.pdf), [Table S3](https://www.ebi.ac.uk/biostudies/files/S-EPMC5003425/NIHMS807574-supplement-11.xlsx), [Table S4](https://www.ebi.ac.uk/biostudies/files/S-EPMC5003425/NIHMS807574-supplement-12.xlsx).

Shekhar Figures S2–S4 show Drop-seq cluster comparisons and retinal marker validation. Their original panels clarify the scope of the comparison dataset. [Figure S2](https://www.ebi.ac.uk/biostudies/files/S-EPMC5003425/NIHMS807574-supplement-2.pdf), [Figure S3](https://www.ebi.ac.uk/biostudies/files/S-EPMC5003425/NIHMS807574-supplement-3.pdf), [Figure S4](https://www.ebi.ac.uk/biostudies/files/S-EPMC5003425/NIHMS807574-supplement-4.pdf).

RAISIN Figures S4 and S6 cover marker imaging and expression summaries. [Figure S4](https://www.ebi.ac.uk/biostudies/files/S-EPMC8358727/NIHMS1728589-supplement-Figure_S4.pdf), [Figure S6](https://www.ebi.ac.uk/biostudies/files/S-EPMC8358727/NIHMS1728589-supplement-Figure_S6.pdf).

RAISIN Figure S7 and Shekhar Figures S5–S6 document marker validation. [RAISIN Figure S7](https://www.ebi.ac.uk/biostudies/files/S-EPMC8358727/NIHMS1728589-supplement-Figure_S7.pdf), [Shekhar Figure S5](https://www.ebi.ac.uk/biostudies/files/S-EPMC5003425/NIHMS807574-supplement-5.pdf), [Shekhar Figure S6](https://www.ebi.ac.uk/biostudies/files/S-EPMC5003425/NIHMS807574-supplement-6.pdf).

RAISIN Figure S5 concerns droplet MIRACL-Seq. Shekhar Figure S7 concerns retinal expression and marker validation. [RAISIN Figure S5](https://www.ebi.ac.uk/biostudies/files/S-EPMC8358727/NIHMS1728589-supplement-Figure_S5.pdf), [Shekhar Figure S7](https://www.ebi.ac.uk/biostudies/files/S-EPMC5003425/NIHMS807574-supplement-7.pdf).
