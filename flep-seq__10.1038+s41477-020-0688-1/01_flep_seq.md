# FLEP-seq

Jia et al. (2020), *Post-transcriptional splicing of nascent RNA contributes to widespread intron retention in plants*. [Publisher record](https://doi.org/10.1038/s41477-020-0688-1)

## RNA 3′ end to cDNA handoff

The author lab hosts a typeset copy of the defining study. Its DOI, title and authors match the publisher record. The copy has placeholder publication dates on its final pages, so the recorded source is the accessible typeset copy. Chemistry was checked in Methods under “Adapter ligation and cDNA synthesis” and “Library construction and sequencing using Nanopore and PacBio.” [Author-lab copy, Methods](https://xialab.scau.edu.cn/_upload/article/files/9b/0a/3727c75c40dc9523d930fc087600/7b0b450c-5f31-4585-8985-816ca5f4effd.pdf#page=7)

🟢 The source ligates the preadenylated adapter `5′-rAppCTGTAGGCACCATCAAT–NH2-3′` to rRNA-depleted chromatin-bound RNA using truncated T4 RNA ligase 2. The printed variant and catalogue number differ (see below). Cleanup with the named Zymo RNA Clean & Concentrator-5 kit supplies purified, linker-bearing RNA for the next reaction. The ligated linker follows the original RNA end, including any endogenous poly(A) tail.

🟢 First-strand synthesis uses the source replacement for SMART CDS Primer II A, `5′-AAGCAGTGGTATCAACGCAGAGTACATTGATGGTGCCTACAG-3′`.

🟡 The primer’s 3′ end, `ATTGATGGTGCCTACAG`, is the reverse complement of the 17-base linker body. Its upstream `AAGCAGTGGTATCAACGCAGAGTAC` segment supplies a 5′ tail on the first-strand DNA. Read from that primer’s 5′ end toward its extension, the handoff is 5′ tail → linker complement → RNA-derived cDNA. Endogenous poly(A), when present on the RNA, is copied after the linker-bound primer as poly(T). Both tailed and untailed RNA can use the same linker landing.

🟢 Purified double-stranded cDNA is the physical input to the Nanopore and PacBio library preparations. The paper describes sequencing DNA through Nanopore and using the RNA 3′ linker-derived sequence to orient analysis. It describes separately prepared Illumina libraries in another Methods subsection.

## Private molecular preview

The local graph models the compatible RNA 3′ end and the activated, 3′-blocked linker as separate inputs. It tracks the covalent junction through cleanup and computes the primer landing and first-strand extension from the recovered ligated RNA. The selected precursor stops within first-strand synthesis. Transcript-specific bases and the native tail are symbolic, and both platform-specific preparations remain source obligations.

## Remaining source work

The exact SMARTer PCR cDNA Synthesis Kit (Takara 634926) versioned reagents and template-switch/PCR geometry, PacBio Iso-Seq optimization checklist PN 101-070-200 Version 05, Oxford Nanopore SQK-LSK109 1D Lambda Control Experiment protocol and PacBio SMRTbell Template Prep Kit 1.0-SPv3 remain to be checked. These are source obligations for a finished molecular page. The 42- and 30-nucleotide cDNA adapter definitions given in the analysis Methods are read-filter targets. The 42-nucleotide target has the same length as the ordering primer. Length alone does not establish exact sequence identity or orientation.

## Supplement scope

Supplementary Figure 2 describes read processing, and Supplementary Figure 4 describes PolyAcaller. The supplementary workbook’s first table reports Illumina library statistics. The defining Methods supplies the native linker and primer evidence for the long-read preparation. The earlier attempts to retrieve full Methods from the publisher itself encountered an access gate.

The manufacturer indexes a user manual and separate SMARTer II A and PCR Primer II A component documents for catalog 634926. Oxford Nanopore also retains the named SQK-LSK109 protocol, whose overview lists end preparation, adapter attachment and flow-cell loading. Match the study-era revisions and source substitutions before assigning exact molecules or stock amounts. [Takara kit documents](https://catalog.takara-bio.co.jp/com/manual_info.php?unitid=U100006353) · [Oxford Nanopore kit protocol](https://nanoporetech.com/document/lambda-control-sqk-lsk109/)

## Historical reference for the template-switch handle

🟢 The defining Methods preheats RNA and the activated linker together,
then adds the truncated ligase. The private graph now preserves the
unligated material at that handoff.

🟡 The historical Clontech SMARTer PCR cDNA Synthesis Kit (634926) manual,
PT4097-1 v040114, shows template switching during the first-strand reaction.
Its component table prints `AAGCAGTGGTATCAACGCAGAGTAC` followed by six
undisclosed positions for SMARTer II A. The private graph carries the
reverse-complemented disclosed handle onto the selected first-strand product.
The added nucleotides, compatible binding register, and copied junction
remain symbolic. The manufacturer's component index links to the kit
manual and to a PCR Primer II A safety data sheet. The direct links did
not provide readable documents in this pass. The historical manual was
read from a mirror. The exact kit lot, FLEP PCR geometry and both long-read
library assemblies remain source obligations. [Clontech manual, pp. 3, 5–6 and 10–12](https://device.report/m/a31c6ba7a96ab077eba4b41a0262e1f3916ee91163d872c2d24aa1c9c8722247.pdf)

No public sequencing reads were sampled.

## Production cDNA and cleanup

The defining Methods (author-lab PDF text lines 1272–1281) assigns
cycle optimization and TA-cloning/Sanger quality control to the pilot
material. Production PCR consumes the remaining cDNA, using the
optimized cycle count, and its duplex product passes through two
separate VAHTS DNA Clean Beads purifications. The historical SMARTer
manual names one PCR Primer II A species for its default preparation.
The cycle count, complete primer sequence, occupied sites, and both
platform-specific library structures remain open for this study.

## MinION end preparation

The study directs its MinION cDNA to the SQK-LSK109 Lambda control
procedure. The 23 May 2018 checklist identifies combined DNA repair and
dA tailing followed by AMPure XP cleanup. The private model follows the
study cDNA into those stages and shows the two predicted 3′ dA
overhangs. The checklist's Lambda and control DNA allocations do not
establish cDNA allocations. The exact study checklist revision, motor
adapter contact and assembled library remain open.
[Oxford Nanopore 2018 checklist](https://nanopore.yilimart.com/static/images/media/1D%20Lambda%20Control%20Experiment%20%28SQK-LSK109%29.pdf)

## MinION adapter ligation and recovery

Pages 3–4 of the dated SQK-LSK109 Lambda checklist describe ligating
the AMX adapter mix to the recovered, end-prepared DNA and using
AMPure XP to recover the ligated material. The private graph follows
those operations from the study's cDNA and shows one inferred
compatible dA:dT contact and adjacent join. The adapter's full strands,
the complementary strand's seal, and occupancy at either end remain
unassigned. The checklist offers two wash alternatives, and the study
does not identify the one used. The MinION acquisition terminal uses
the reported cDNA library. Study loading details and complete motor
geometry remain unresolved. [Oxford Nanopore checklist, May 2018](https://nanopore.yilimart.com/static/images/media/1D%20Lambda%20Control%20Experiment%20%28SQK-LSK109%29.pdf)

The source-specific PacBio library construction remains separate.
The particular Iso-Seq PN 101-070-200 Version 05 checklist and the
SMRTbell Template Prep Kit 1.0-SPv3 protocol remain unread. No public
reads were sampled.


## Linker inventory and catalogue discrepancy

The Methods add the activated linker before heating and cooling. The
subsequent reaction consumes that same linker with the RNA, ligase,
buffer, PEG 8000 and RNaseOUT. The graph follows the linker through the
joint treatment and retains the linked RNA through recovery.

The Methods label the ligase K227Q and list NEB M0242. NEB's M0242
specification describes truncated T4 RNA ligase 2 and lists K227Q
separately. The graph uses the shared activated-end ligation and leaves
the exact variant open. The NEB S1315 specification confirms the
linker order, 5′ activation and the 3′ amine block. The study's
handling governs the reaction shown.
[Author-lab Methods](https://xialab.scau.edu.cn/_upload/article/files/9b/0a/3727c75c40dc9523d930fc087600/7b0b450c-5f31-4585-8985-816ca5f4effd.pdf#page=7) ·
[NEB M0242](https://www.neb.com/en/products/m0242-t4-rna-ligase-2-truncated) ·
[NEB S1315](https://www.neb.com/en-us/products/s1315-universal-mirna-cloning-linker)

## MinION loading handoff

The defining Methods specify 100–200 fmol of purified double-stranded
cDNA and refer directly to the SQK-LSK109 1D Lambda Control Experiment.
The dated May 2018 checklist describes mixing the recovered AMX
library with Sequencing Buffer and Loading Beads in a new tube before
loading onto the primed flow cell. The private graph now follows that
named workflow through loading and covers the MinION assembly source
obligation at that scope. Study-specific flow-cell model, actual
loading amounts, wash alternative and motor structure remain open.
The separate Iso-Seq optimization and Sequel II source obligations
remain uncovered.
[Defining Methods](https://xialab.scau.edu.cn/_upload/article/files/9b/0a/3727c75c40dc9523d930fc087600/7b0b450c-5f31-4585-8985-816ca5f4effd.pdf#page=7) · [Oxford Nanopore checklist, pp. 4–5](https://nanopore.yilimart.com/static/images/media/1D%20Lambda%20Control%20Experiment%20%28SQK-LSK109%29.pdf#page=4)

### PCR primer reference on the copied switch handle

The period SMARTer manual names PCR Primer II A. An earlier Clontech
Super SMART manual prints a compatible primer of that name. Its
23-base sequence pairs to the projected SMARTer switch copy entering
production PCR. This is a comparator for one contact. The actual FLEP-seq
primer order and opposite PCR footprint remain open.
[Clontech PT3656-1, p. 9](https://www.takara.co.kr/file/manual/pdf/PT3656-1.pdf#page=9)

### MinION priming and library loading

The cited SQK-LSK109 Lambda checklist CDE_9062_v109_revA_23May2018, pp. 4–5, distinguishes buffer priming with Flush Buffer and Flush Tether through the priming port from library transfer through the SpotON sample port. The private preview models both handoffs. The exact study flow cell and checklist revision remain open. The accessible Iso-Seq checklist marked PN 101-070-200-02 differs from the Methods-cited Version 05, so its pilot PCR settings do not supply the study-specific schedule.

### PCR cycle decision and quality control

The defining Methods report that optimization establishes the production
PCR cycle count, and that the pilot amplicons undergo gel recovery for
TA cloning and Sanger quality control. The graph now routes the cycle
decision into production PCR on the remaining cDNA, while the pilot
material follows its own recovery. The cited Iso-Seq checklist Version 05
and the study-specific schedule remain open.
[Published Methods, Library construction and sequencing](https://xialab.scau.edu.cn/_upload/article/files/9b/0a/3727c75c40dc9523d930fc087600/7b0b450c-5f31-4585-8985-816ca5f4effd.pdf#page=7)

The defining long-read library Methods state a separate 1 µg
double-stranded cDNA input for SMRTbell Template Prep Kit 1.0-SPv3
and Sequel II. The graph shows that branch independently of the
MinION allocation. The supplier's currently located Iso-Seq Express
checklist has a different product number from 101-070-200 Version 05.
The specific SMRTbell procedure and the older pilot PCR checklist
remain open source items.
[Defining Methods](https://xialab.scau.edu.cn/_upload/article/files/9b/0a/3727c75c40dc9523d930fc087600/7b0b450c-5f31-4585-8985-816ca5f4effd.pdf#page=7) ·
[Iso-Seq Express checklist](https://www.pacb.com/wp-content/uploads/Procedure-Checklist-Iso-Seq-Express-Template-Preparation-for-Sequel-and-Sequel-II-Systems.pdf)

## Molecular state follow-up

The production PCR and both bead cleanups now carry a paired cDNA
placeholder into the MinION aliquot. The graph is scoped
to MinION. The study describes a separate 1 µg duplex cDNA allocation
for Sequel II through the SMRTbell Template Prep Kit 1.0-SPv3. This
secondary route remains in the notes pending its exact checklist. The
shared source-cited PCR-cycle optimization and historical SMARTer kit
assignments remain open.

The pilot PCR, cycle-choice aliquot, gel recovery and TA cloning now
carry the same representative duplex state through the physical QC
branch. Its ends remain unresolved. The source identifies the shared
cycle-optimization guide as PacBio PN 101-070-200 Version 05. Searches
located citations to that edition but yielded no reviewable original.
[Defining typeset Methods](https://xialab.scau.edu.cn/_upload/article/files/9b/0a/3727c75c40dc9523d930fc087600/7b0b450c-5f31-4585-8985-816ca5f4effd.pdf)

## The MinION cDNA boundary in the private preview

Jia et al., Methods, “Adapter ligation and cDNA synthesis,” names the RNA
3′ linker and prints the replacement RT primer. The Nanopore data analysis
locates the 3′ adapter, uses its position to orient the read, and estimates
the length of the poly(A) or poly(T) interval from measured pore signal
between the adapter region and the mapped transcript. The final library
drawing marks the linker-derived duplex interval and where the tail would
fall for a tailed transcript. The motor-adapter depiction still comes
from the historical LSK109 comparison and remains inferred for
SRR10538401. The cited PacBio pilot PCR procedure is PN 101-070-200
Version 05. The manufacturer URL did not provide that original.

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 The AMX top strand now starts with the `AATGT` bases of ONT's Dorado SQK-LSK109 front template (`AATGTACTTCGTTCAGTTACGTATTGCT`, class b: Dorado v0.7.0 `AdapterDetector.cpp` l.49 and the Dorado 2.1.0 custom-primer documentation), followed by the 22-nt arm and the 3′ dT; the 22-nt partner strand comes from the rear template. Drawn inferred for the study's R9-era kit (SQK-LSK109). The `AMX strand continuation` placeholder is replaced by the 22-nt partner on the cDNA strand and the AATGT + arm on the adapter strand (disabled page).

🔴 Still not published by ONT (class e): the motor protein and its loading, the leader and spacers 5′ of the drawn start, any modifications, and the partner strand's 3′ continuation or tether contact. The WO2018060740 SK007 patent adapter (class c) is not drawn as kit sequence. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.

## Source obligations closed for the MinION route (2026-12-21)

🟡 SMARTer kit chemistry. The study used Takara 634926 "with minor
modifications" and replaced only the CDS primer. The printed replacement
primer begins with the same `AAGCAGTGGTATCAACGCAGAGTAC` SMART handle as
the kit's switch oligo, so a single PCR primer of the 5′ PCR Primer II A
family can prime from both ends of the cDNA. The page draws the primer as
`AAGCAGTGGTATCAACGCAGAGT`, inferred from the Clontech Super SMART manual
PT3656-1, p. 9. This is standard vendor chemistry, so the exact kit
revision is not required (user rule, 2026-12-20). Clontech does not
disclose the 3′ terminal bases of the SMARTer II A oligo. They remain a
labelled open component. Two retries on 2026-12-21 for the 634926 manual
(Takara x33052 and the device.report mirror) returned HTTP 403. The
earlier reading of PT4097-1 v040114 recorded above is still the kit
reference.

The Iso-Seq PN 101-070-200 Version 05 checklist only sets the pilot PCR
cycle count. That count is a reaction condition and does not change the
drawn molecule. The study does not modify vendor chemistry here, so the
unavailable Version 05 (HTTP 404) is not needed. The production cycle
count is unreported.

The Methods write "T4 RNA ligase 2, truncated K227Q (NEB, M0242)". NEB
sells M0242 as T4 RNA ligase 2, truncated, and lists the K227Q variant as
a separate product. The page and `catalogue/published_discrepancies.md`
record this conflict. Both enzymes join the preadenylated linker to the
RNA 3′ end, so the drawn product does not change.
