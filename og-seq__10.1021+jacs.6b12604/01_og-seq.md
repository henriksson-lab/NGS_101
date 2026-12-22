# OG-seq

Defining DOI: https://doi.org/10.1021/jacs.6b12604

Ding et al. (2017), Sequencing the Mouse Genome for the Oxidatively Modified Base 8-Oxo-7,8-dihydroguanine by OG-Seq.

## Source scope

🟢 Associated accepted author manuscript PMC5440228, rationale and chemical enrichment (text 24–32), genomic library and readout (32–36). Full published article comparison remains open.

🟢 The published ACS Supporting Information PDF was validated against its publisher-provided MD5 and inspected at pp. S2–S3. It identifies the genomic workup, the Swift library kit, and the original sequencing deposit. The previously gated NIHMS DOCX is a separate manuscript-version supplement. [Published Supporting Information](https://ndownloader.figshare.com/files/7563712).

## Selected genomic enrichment route

1. 🟢 Genomic DNA from mouse embryonic fibroblasts is sonicated near150bp before chemical labeling. WT and Ogg1-knockout are biological input branches, not an in-vitro glycosylase pretreatment invented here.
2. 🟢 Mild oxidation with K2IrBr6 in the presence of an amine-terminated biotin-PEG reagent (BTN) traps an oxidized-OG intermediate as a stable amine conjugate. The genomic SI explicitly refers to the preceding AP labeling reaction, which supplies the oxidant, BTN and conditions. The genomic SI adds the prelabeling buffer exchange and post-release concentration steps. OG is a reactive base class, not an assigned genomic coordinate; no conversion yield or complete selectivity is predicted. The adduct is not drawn as unchanged OG and no detailed constitutional structure is invented.
3. 🟢 Recover biotinylated strands using streptavidin magnetic beads. The selected DNA and its complementary strand are distinct molecules associated by pairing, not one covalent polymer.
4. 🟢150mMNaOH20°C10min releases the complementary strands while the labeled adduct strand remains bead-associated. These complementary strands, not the modified biotin-bearing strand, provide the NGS library substrate. Amine adducts are source-described as stable to release conditions. Capture/alkali fractions remain explicit; complete purity is not assumed.
5. 🟢 The Swift Accel-NGS 1S Plus kit prepares approximately 10 ng of released complementary strands for HiSeq 125-cycle paired-end v4 sequencing. Historical guide steps are modeled; the study-specific kit revision, full oligos, index assignments and read geometry remain open. The untreated fragmented-WT input control is source-positive but not merged into this selected enrichment branch.
6. 🟢 Enrichment is interpreted at approximately150bp region scale against input, not at exact OG base resolution. Read letters come from the complementary DNA and do not chemically encode a retained OG adduct. Alignment, repeat processing and peak calling occur computationally.

## Boundary and lineage

The private partial model preserves oxidized-OG/amine-biotin tagging, association and complementary-strand release. It cannot validate complete adduct chemistry, capture yield or whole-library sequences. It covers the published Supporting Information and remains private pending study-specific library geometry.

The main text explicitly builds on the Greenberg chemical-tagging approach (ref17, Bajacan et al.2014 DOI10.1021/tx500120p), with commercial BTN and a selected K2IrBr6 oxidant here. This is component-scoped chemical precedent, not an imported NGS preparation; that original remains deferred. Antibody control enrichment is a separate comparison, not a parent recipe. Full Supporting Information/VOR, historical ssDNA-kit documents, remaining controls and independent review remain open. No confirmed missing-information claim is accepted.


## Historical public-page source hold (2026-10-30)

The actual normal graph still requires `supporting_information`, which remains
unaccounted for, as well as a sequencing terminal. This hold concerns an actual
unreviewed original and genomic preparation scope, not a demand for a literal
whole-library reconstruction. The required source item was neither excluded
nor marked covered by the main article's coarse pathway. No model code changed.

The sole validated local original is the associated accepted manuscript
[PMC5440228](https://pmc.ncbi.nlm.nih.gov/articles/PMC5440228/), external
`jacs.6b12604_PMC5440228.xml(.txt)`, headerNIHMS860150 and main24–36. No complete
accepted/final-version equivalence is asserted. The actual linked
[NIHMS860150 Supporting Information DOCX](https://pmc.ncbi.nlm.nih.gov/articles/instance/5440228/bin/NIHMS860150-supplement-Supporting_Information.docx)
is only a manual “Preparing-to-download” manifest row, with no validated local
body. Genomic chemical conditions, reaction/workup fractions and historical
ssDNA-kit identity remain required source obligations. The5mMK2IrBr6/20mMBTN,
pH8/75°C30min conditions in the main refer to synthetic optimization samples;
they cannot automatically be promoted to the genomic recipe before SI review.

The main positively supports sonication to about150bp, oxidative amine-BTN
tagging, streptavidin capture, release of complementary DNA by150mMNaOH at20°C
for10min, ssDNA-kit library construction and HiSeq125cycle paired-endv4. That
evidence does not waive the required SI item. WT-MEF enrichment, Ogg1-knockout
enrichment and fragmented, unlabeled WTinputcontrol remain distinct
preparations; the control's library-strand handling is not assumed identical
to complementary-strand release.

Chemically, tagging produces an oxidizedOG/amine-BTNadduct, not unchangedOG.
The tagged lesion-associated strand remains bead-bound while complementary
DNA enters the sequencing-library preparation. Complement-derived sequence
is not a retainedOGchemical base or a base-exact lesion call: the method's
reported regional enrichment is around150bp. No perfect capture/purity/yield
or complete adduct constitution is claimed.

The bounded preflight ran the mandatory bundle scraper
(`/tmp/unlinked-og9-scraper.log`), checked source pointers and independently
confirmed the actual gate failure. Zero oligo hits is not evidence of absent
disclosure. Two existing source-boundary/no-finished-marker checks passed;
chemistry5unresolved/0contradictory. This documentation-only adjudication did
not repeat tests or builds and fetched no new original.

## Published supplement and library workflow (2026-12-03)

The validated publisher PDF is ACS Figshare 4643818, file 7563712, with resource DOI `10.1021/jacs.6b12604`, supplement DOI `10.1021/jacs.6b12604.s001` and MD5 `8e45e3752c45fff130cc545da31054a8`. Pages S2–S3 specify Covaris fragmentation, centrifugal concentration and Bio-Spin P-6 buffer exchange before labeling. The genomic section directs the labeling reaction to the preceding AP section. Its post-release steps are Bio-Spin P-6 exchange and Zymo ssDNA/RNA concentration. The synthetic AP assay specifies a 30-minute room-temperature alkali release. The main genomic workflow independently specifies 10 minutes at 20 °C, the condition used for this selected workflow. [Published Supporting Information](https://ndownloader.figshare.com/files/7563712).

The published supplement identifies Swift Accel-NGS 1S Plus. The historical DL-IL1SP-12/48 manufacturer manual gives Adaptase installation of a truncated 3′ adapter, complementary extension, 5′ adapter ligation, SPRI separations and indexing PCR. Its appendix gives candidate single and dual index sequences. The study-selected format and members, complete adapter and primer sequences, and exact read geometry remain unassigned. The preview shows the `TTAGGG` repeat unit reported among the WT sequencing reads as a representative library insert motif. Fragment context and the exact lesion position remain unspecified. [Swift 1S Plus manual](https://www.genetargetsolutions.com.au/wp-content/uploads/2015/05/Accel-NGS-1S-Plus-DNA-Library-Kit-for-Ilumina-Platforms-Manual.pdf).

ENA identifies paired WT-MEF run SRR5140161 under PRJNA359996, with SRR5140160 as the untagged control and SRR5140162 as the Ogg1-knockout run. A bounded FASTQ range request to the ENA file host failed to connect. An SRA Toolkit attempt for the first 1,000 WT spots returned no reads before timeout. No adapter motif or read layout was inferred from these attempts. [BioProject PRJNA359996](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA359996).

The historical Swift guide's “Data Analysis and Informatics” section (printed
p. 10) places the untrimmed Adaptase tail at the start of Read 2. Read 1 can
reach it near the end when the read spans the insert. These are kit-level
predictions. The observed study-specific tail, adapter and exact trimming
remain unresolved.

The matched WT-MEF run SRR5140161 reports 42,908,708 reads for each
of its two populated mates. Both mates have a mean of 125 bases and zero
standard deviation. These run-level statistics establish the deposited
length across the whole run. The separate prior subset supports a
mate-1 start composition bias, with the physical tail orientation
and occupied sequencing sites still open.
[SRA run statistics](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR5140161&rettype=full&retmode=xml)

## Genomic workup and paired-end endpoint

The published supplement separates Centricon-10 concentration from
Bio-Spin P-6 exchange before labeling. After alkaline strand release, it
again separates Bio-Spin P-6 exchange from the final Zymo concentration.
The graph now preserves the retained DNA and distinct physical reject
fractions at each of these boundaries, then passes the concentrated
complementary strand through Qubit assay allocation and the subsequent concentration-based allocation of approximately 10 ng for library preparation. The fate of any remaining stock is unassigned. The Supporting Information specifies an Illumina HiSeq “125 cycle paired-end v 4” run and supports explicit Read 1 and Read 2 acquisition. Index acquisition and the exact Swift primer and adapter contacts remain unresolved. No public reads were sampled in this review.
[Published Supporting Information, pp. S2–S3](https://ndownloader.figshare.com/files/7563712)

## Extension-assisted 5′ ligation

The Swift guide’s overview and ligation section specify a synthesized
strand that assists addition of the second, truncated adapter to the 5′ end
of the genomic strand. The model pairs an internal window of that copy
to the released mouse DNA before ligation and marks the second adapter’s
sealed attachment on the recovered genomic strand. The copy is drawn
locally because its terminal extent, the second adapter’s strand order and
the exact chemical end register remain unassigned. The guide names Enzyme
B3 in the same ligation mixture. [Swift 1S Plus manual, pp. 5 and 8](https://www.genetargetsolutions.com.au/wp-content/uploads/2015/05/Accel-NGS-1S-Plus-DNA-Library-Kit-for-Ilumina-Platforms-Manual.pdf#page=7)


## PCR input and indexing reagents

The historical Swift DL-IL1SP-12/48 manual’s *Indexing PCR* section
offers one R1 reagent for SI-IL1SP-12A or separate D50X and D7XX reagents
for DI-IL1SP-48. The appendix reports the index motifs. The study supplement
names the 1S Plus kit and delegates to the manufacturer's protocol but
does not identify the indexing option used. The model exposes the two primer
functions from one inventory with stock allocation unresolved. PCR takes
the eluate of post-ligation SPRI, which already carries both truncated arms.
Neither the index motifs nor the downstream read direction establishes a
primer annealing tract on that molecule. The template and contact
availability are shown at the PCR step.
[Swift 1S Plus manual, pp. 9 and 11–12](https://www.genetargetsolutions.com.au/wp-content/uploads/2015/05/Accel-NGS-1S-Plus-DNA-Library-Kit-for-Ilumina-Platforms-Manual.pdf#page=11)

The selected WT-MEF workflow begins with a cell pellet. Desferal and
butylated hydroxytoluene are added during preparation to limit further
oxidation. Genomic DNA extracted with the QIAGEN DNeasy Blood & Tissue Kit
then supplies Covaris fragmentation. The study supplement specifies these
operations but does not state the extraction kit edition.
[ACS Supporting Information, p. S2](https://ndownloader.figshare.com/files/7563712)

## Extension primer region

The historical Swift DL-IL1SP-12/48 manual's Protocol Overview and Extension
sections place complementary copying after Adaptase attaches the truncated
3′ adapter. The extension panel draws the inferred local primer contact at
that adapter and the copy across the intervening tail into genomic DNA.
The adapter and primer bodies and drawn lengths remain symbolic. Enzyme W4
and Buffer W3 are identified by the manual. It does not specify which other
stock supplies the primer body.
[Swift 1S Plus manual, pp. 5 and 7](https://www.genetargetsolutions.com.au/wp-content/uploads/2015/05/Accel-NGS-1S-Plus-DNA-Library-Kit-for-Ilumina-Platforms-Manual.pdf#page=7)

### Delegated WT-MEF DNA recovery

The supplement names QIAGEN DNeasy Blood & Tissue extraction for the
antioxidant-treated cell pellet. The July 2006 handbook's cultured-cell
spin-column procedure supports the inferred lysate, silica-retained DNA,
and washed-column eluate that feeds Covaris fragmentation. The study's
kit revision, column allocation and any deviations from the handbook
remain unassigned. The supplement directly reports paired-end 125-cycle
acquisition, which is now recorded for both read roles.
[QIAGEN handbook, pp. 25–27](https://owl.fish.washington.edu/halfshell/bu-git-repos/LabDocs/protocols/Commercial_Protocols/Qiagen_DNeasy_Blood_and_Tissue.pdf#page=25)
[ACS Supporting Information, pp. S2–S3](https://doi.org/10.1021/jacs.6b12604.s001)

The Swift 1S Plus manual's Indexing PCR section adds Enzyme W4 with
Reagent W2, Buffer W3 and low-EDTA TE to the post-ligation SPRI eluate
and its selected indexing reagents. The PCR panel now identifies those
separate contributions. W2 composition, indexing oligo selection and
both occupied primer contacts remain unassigned.
[Swift 1S Plus manual, Indexing PCR, p. 9](https://www.genetargetsolutions.com.au/wp-content/uploads/2015/05/Accel-NGS-1S-Plus-DNA-Library-Kit-for-Ilumina-Platforms-Manual.pdf#page=10)

### WT-MEF acquisition record

The official NCBI RunInfo for PRJNA359996 distinguishes WT-MEF
OG-enriched SRR5140161 (SRX2458869, SAMN06198809) from input
SRR5140160 and Ogg1-knockout SRR5140162. The selected WT-MEF record
reports a paired HiSeq 2500 run with 10,727,177,000 bases across
42,908,708 spots, an average of 250 bases per spot. This corroborates
the supplement's two 125-cycle reads. The record leaves the indexed
oligo assignment and trimming open. No reads were sampled.
[Official NCBI study RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA359996) ·
[ACS Supporting Information, p. S3](https://doi.org/10.1021/jacs.6b12604.s001)

### WT-MEF input comparison after acquisition

Supporting Information p. S3, Data analysis, maps FASTQ reads to NCBI37/mm9 with NovoAlign and calls enriched regions with MACS 2.03 using the input sample as control. This records the analytical handoff between the two deposited libraries. The Swift library stock and exact occupied primer contacts remain open. [Published Supporting Information](https://doi.org/10.1021/jacs.6b12604.s001)

### Terminal composition in the deposited WT-MEF mates

The published Supporting Information specifies paired 125-cycle
acquisition and names Accel-NGS 1S Plus. Swift technical note 16-0853
(04/16) describes a variable low-complexity Adaptase tail normally
visible at the start of Read 2 in the kit reference. In the first
1,500 complete pairs of SRR5140161, with matching spot identifiers,
the 125-base deposited mate 1 had 1,208 G and 289 A calls at its first
base. At position 16, all four bases were common. The first base of
mate 2 had all four bases represented (336–487 calls each).
The mate-1 bias is consistent with a terminal low-complexity tract.
The observed archive orientation differs from the vendor reference.
The occupied study primer, exact tail sequence and length, and the
study's trimming decisions remain open.
[Swift 16-0853](https://doczz.net/doc/8123629/accel-ngs-1s-plus-and-methyl-seq--tail) ·
[ENA SRR5140161](https://www.ebi.ac.uk/ena/browser/view/SRR5140161)


### Checkpoint 13380

The ACS supplement pp. S2–S3 identifies the retained complementary DNA as the Swift library input and reports paired 125-cycle sequencing. The preview now places the archived mate-1 composition finding beside the kit-reference Read 2 tail position. These support different assignments, so the exact study orientation and Swift indexing stock remain open. No reads were resampled in this pass. [ACS Supporting Information](https://doi.org/10.1021/jacs.6b12604.s001) · [Selected run](https://www.ebi.ac.uk/ena/browser/view/SRR5140161)

## Source status, 2026-12-21

(Superseded 2026-12-22, see below.) The author-manuscript Supporting Information is superseded by the published ACS Supporting Information, which has been read. The JACS version of record (https://doi.org/10.1021/jacs.6b12604) returned a Cloudflare challenge, so the page stays disabled. The Swift 1S Plus indexing-stock hold falls under the standard-vendor rule once the version of record is read.

## Published version of record read, 2026-12-22

The user supplied the published *J. Am. Chem. Soc.* 2017, 139, 2569–2572 Communication
(`user_ogseq_ja6b12604.pdf`) and its Supporting Information
(`user_ogseq_ja6b12604_si_001.pdf`, byte-identical, md5 8e45e375…, to the ACS Figshare copy
already read). The mandatory scraper ran on the whole bundle.

🟢 The published text matches the PMC author manuscript used for the model: K₂IrBr₆
(5 mM) oxidation with 20 mM amine-terminated biotin (BTN) in 100 mM NaPi pH 8 at 75 °C;
sonication to ~150 bp; streptavidin capture; release of the complementary strands with
150 mM NaOH at 20 °C for 10 min; ~10 ng of ~150-mer complementary DNA submitted; HiSeq
125-cycle paired-end v4; "a single-stranded DNA adaptor kit"; input from fragmented,
unlabelled WT-MEF DNA; 89/90/110 million reads; mm9 and MACS 2.0. A numeric comparison of
the two texts found no difference. There is no published-vs-manuscript chemistry
difference and no published error.

🟡 Library chemistry now drawn (2026-12-20 standard-vendor rule). The SI names Swift
Accel-NGS 1S Plus, used by the core "following the manufacturer's protocol". The Swift
manual states that the kit uses Illumina-compatible adapter sequences (oligo copyright
Illumina), and its single-index Reagent R1 indexes are TruSeq LT 6-nt i7 indexes. The page
draws the truncated 3′ adapter as the full TruSeq Read 2 site, the truncated 5′ adapter
as the Read 1 site, the Reagent Y1 extension primer as their complement, and
TruSeq-type indexing primers (P5 + Read 1 site; P7 + i7 + Read 2 site). All are marked
inferred: Swift does not print the truncation points or the primer orders.

Judgement call: the study does not name its indexing stock. The single-index Reagent R1
form is drawn as the representative. The dual-index D50X/D7XX form follows the same
route and read interpretation and only adds an i5 window between P5 and Read 1. Neither
index read is analysed by the study.

The tail-orientation discrepancy (Swift reference: start of Read 2; deposit: start of
mate 1) stays visible on the page and in the readout table.
