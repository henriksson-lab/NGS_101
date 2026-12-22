# SMiLE-seq identifies binding motifs of single and dimeric transcription factors

DefiningDOI: 10.1038/nmeth.4143. The version-of-record Online Methods were read on 2026-12-21 (see the last section); no accepted absence claim.

Selected sources and actual access:

- https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.4143/MediaObjects/41592_2017_BFnmeth4143_MOESM206_ESM.pdf — `nmeth.4143_41592_2017_BFnmeth4143_MOESM206_ESM.pdf.txt`: Published SI Fig1 setup and Fig5a four-step heterodimer capture caption; original PDF Fig. 5 p. 5 and Supplementary Table 6 pp. 10–11 rendered and inspected
- https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.4143/MediaObjects/41592_2017_BFnmeth4143_MOESM207_ESM.xlsx — `nmeth.4143_41592_2017_BFnmeth4143_MOESM207_ESM.xlsx.txt`: Published Table1 header only: TF/ORF/protein class/seed identities; gene bodies not curated as library oligos
- https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.4143/MediaObjects/41592_2017_BFnmeth4143_MOESM208_ESM.xlsx — `nmeth.4143_41592_2017_BFnmeth4143_MOESM208_ESM.xlsx.txt`: Workbook header only: predictive AUC comparison/data; detailed rows not read as reaction chemistry
- https://www.nature.com/articles/nmeth.4143.pdf — `user_smile_nmeth.4143.pdf.txt` (publisher PDF downloaded by the user, 2026-12-21): Fig. 1 legend and the complete Online Methods

🟢 The published SI supplies a real microfluidic preparation front end. This entry is the2017TF-binding method,not the unrelated single-cell PacBio WGS method sharing the Smile-seq name. Fig1 identifies aPDMSchip bonded to plasma-activated glass with flow/control microvalves.

🟢 Fig5a originalPDFp5 was rendered and inspected. Step1 immobilizes biotinylated anti-eGFP antibody under the button. Step2 introducesTF1-eGFP,TF2-mCherry,andCy5-labelled **double-stranded DNA**. Step3 mechanically traps source complexes under a flexiblePDMSmembrane and observes fluorescent dimer formation. Step4 washes away outside-button unbound material and molecular complexes while the selected membrane-protected preparation remains. The original diagram clarifies which physical fraction is protected;this is not a prediction of perfect dimer assembly,affinity,occupancy or trapping specificity.

🟢 The local typed inventory distinguishes duplexDNA/Cy5 fromTF/eGFP orTF/mCherry and antibody/biotin. These fluorescent labels are notDNAsequence barcodes,UMIs orcopied nucleotides. Cy5's attachment position remains open. Supplementary Table 6 gives the representative duplex sequence below.

The main article's downstream release/processing/library sequencing operations remain behind the actual main-source barrier. The companion author protocol below supplies a scoped continuation from the retained membrane-protected fraction. It does not borrow HT-SELEX,Bind-n-Seq or a modern commercial kit. No finished public schematic or complete molecular-read claim is made.

Published Table1 header identifies TFcoding ORFs and motif/experiment metadata;those gene bodies are not the randomized binding library or PCRprimer inventory. The other inspected workbook header identifies performance-comparison data. Header inspection is not full molecular curation or a two-reader irrelevance audit.

Potential component ancestry:Fig1 cites Zimmermann,Hunziker andDelamarche2008 for capillary valves;this is a source-scoped device component reference,not fullNGSlibrary inheritance. No recipe was imported and the predecessor original was not followed in this capped pass.

Deferred sources/questions:

- Defining published main Methods: surface preparation, study-specific bait assignment, GA2seq primer orders and acquisition
- Complete Cy5 attachment site, duplex ends and antibody/surface immobilization chemistry; these are questions,not invented missing-disclosure documents
- Other SI figures/tables/code and source-linked molecular predecessors remain unreviewed; no full source or absence audit

Mandatory standard primer scraper completed;source pointers were verified only in the scopes stated. No complete source/absence audit or two-reader irrelevance decision claimed.

## Bounded publication follow-up (2026-10-30)

The inspected published SI Fig1 setup and Fig5a (text3–9/59–64; actualFig5p5) support the physical antibody-surface preparation, loading of TF1-eGFP/TF2-mCherry/Cy5-dsDNA, trapping, fluorescence observation and washing. They do not supply the defining main's release, recovery, PCR or sequencing-library production. The required `unassembled` original/geometry item remains uncovered. The current molecular endpoint is not promoted to a library merely because it follows captured DNA.

The limited fixes distinguish physical surface/complex preparation from DNA chemistry: source-positive surface/loading boundaries are explicitly opaque physical operations; trapping and fluorescent observation do not claim copied/ligated DNA. A literal curator-reviewed capture inventory replaces runtime graph enumeration. The unread library continuation is deliberately outside that reviewed capture list. Exact immobilization/linkage, full DNA bait/dye placement and downstream library chemistry remain unresolved.

One existing published SI original was reread in this bounded pass, with its actual figure inspected. Defining main Methods remain unread under the historical standard-manifest limitation; no new acquisition/current access claim, absence audit or full-source coverage. Private model and notes status retained.


## Companion author protocol

The [January 2017 Protocol Exchange version](https://protocolexchange.researchsquare.com/article/nprot-5373/v1.pdf)
describes downstream handling in steps 3.5–4.3. Proteinase K releases DNA
from the retained protein–DNA complexes. The outlet eluate enters PCR
with the GA2seq forward and reverse primers, followed by MinElute recovery
and contribution to a sequencing pool. This supplies a private downstream
route alongside the published capture figure.

## Published bait and PCR template

🟢 Supplementary Table 6 (original PDF pp. 10–11) lists Adaptor FW,
the R30_B1 barcode pair, the randomized binding interval and Adaptor RV
in that order. The model displays the R30_B1 duplex as a representative
bait and carries it to the outlet eluate entering GA2seq PCR. Fig. 5
includes an analytical application to the human ARNTL:CLOCK heterodimer.
The example bait is not assigned to a specific heterodimer.

🟡 The separately listed Cy5 primer pairs with the terminal 20 bases of
Adaptor RV. (Superseded 2026-12-21: the published Methods show it primes
Klenow synthesis of the bait's second strand; see below.)
Actual GA2seq primer orders, full amplicon boundaries, index assignment
and acquisition remain open. No public reads were inspected.

## Original-study MAX read archive

The primary project SRP073361 contains SRX1706846/SRR3405065 (MAX replicate 1)
and SRX1706847/SRR3405067 (MAX replicate 2). Both experiment records specify
single-end Illumina HiSeq 2000. Replicate 1 stores a fixed 101-base read.
Replicate 2 has one populated field with mean 84.58 bases and standard
deviation 1.07 and an empty second field. These are stored lengths. The
30-base binding interval belongs to the trimmed analysis. The assignment
of the representative Table 6 bait, raw direction and index to an exact
archived read remain open.
[Defining accession list](https://www.nature.com/articles/nmeth.4143) ·
[MAX replicate 1](https://www.ncbi.nlm.nih.gov/sra/SRR3405065) ·
[MAX replicate 2](https://www.ncbi.nlm.nih.gov/sra/SRR3405067)

## Access check (2026-12-20)

The defining publisher article was requested again from nature.com (HTML and
PDF routes). Both returned the subscription page without Methods, and Europe
PMC has no open full text. The source hold therefore stays and the protocol
remains disabled. An interactive institutional browser download of the
published Methods would unblock the next review.


## Published Online Methods (read 2026-12-21)

The user supplied the Nature Methods version of record
(`user_smile_nmeth.4143.pdf`). Its Fig. 1 legend and Online Methods
(`.txt` lines 110–150 and 1568–1900) are now the main authority, together
with Supplementary Table 6. The user copy of MOESM206 is byte-identical to the
Springer copy. These sections answer most of the questions left open above.

🟢 **Bait synthesis.** The randomized libraries were ordered as single-stranded
oligos (Table 6 design). The `/5Cy5/CAA GCA GAA GAC GGC ATA CG` oligo primes
complementary-strand synthesis by Klenow 3′–5′ exo– in NEBuffer 2 after a
94 °C denaturation and 50 °C annealing. The duplex is purified by MinElute,
diluted 1:10 and mixed with poly-dIdC competitor. So Cy5 sits on the 5′ end of
the copied strand, at the Adaptor RV end of the bait. The model computes the
Klenow product from the Table 6 oligo with `PrimerExtension`. 🟡 Klenow exo–
can add a non-templated 3′ A; this is not modelled.

🟢 **Capture.** Factor and bait (plus an optional partner factor) are
incubated for 30 min before loading (up to 180 min for KRAB zinc fingers).
Chip priming layers BSA–biotin, neutravidin and anti-GFP antibody
(Abcam ab6658) from inlets 1–4. The complexes are trapped under the button
valves, unbound material is washed away, and Proteinase K in TE releases the
bait into the Outlet 2 tube.

🟢 **Library PCR and sequencing.** KAPA HiFi PCR with GA2seq FW and GA2seq RV
(17 cycles), MinElute, then sequencing as a 2–4% spike-in on HiSeq or
NextSeq 500 lanes loaded with other libraries carrying compatible Illumina
adapters. Reads are demultiplexed by the reciprocal 7-bp barcodes and
trimmed to the 30-bp randomized interval.

🔴 The GA2seq FW/RV sequences are not printed. The Methods refer to
Supplementary Table 6 for primers, but that table lists only the bait parts
and the Cy5 primer. 🟡 The model draws GA2seq FW as Illumina PCR Primer 1.1
(the P5 tail plus the Adaptor FW arm, `illumina.NEBNEXT_UNIVERSAL_PRIMER`) and
GA2seq RV as the 20-nt Adaptor RV contact (the Cy5 primer's bases without the
dye). The reasons are that Adaptor FW and Adaptor RV are the Illumina genomic
adapter arms, that the bait lacks P5, and that the spike-in had to cluster and
read with standard Illumina libraries. Adaptor RV already ends in the 20-nt
P7 contact. Read 1 is drawn as the standard Illumina Read 1 primer on
Adaptor FW. All of this is standard vendor chemistry (user rule 2026-12-20).
Any 3′ continuation of the real GA2seq RV order is still open. A bounded
read-start check on SRP073361 could confirm the Read 1 side; no reads were
sampled.

**Published internal conflicts** (declared as `SourceDiscrepancy` and shown
on the page):

- PCR extension: 72 °C for 60 s (procedure, library amplification step 1)
  versus 72 °C for 90 s (detailed protocol step 3).
- Elution timing: press Elute about 40 min after loading and wait 30 min
  (procedure, SMiLE steps 5–6) versus about 30 min after loading and collect
  about 20 min later (detailed protocol step 2).

Cited references 17, 18, 43 and 44 concern chip fabrication and valve
operation, not library chemistry. The PWM archive MOESM209 holds motif
matrices only.
