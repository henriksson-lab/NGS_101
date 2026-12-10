# SMiLE-seq identifies binding motifs of single and dimeric transcription factors

DefiningDOI: 10.1038/nmeth.4143. Capped source pass;no accepted absence or finished public schematic.

Selected sources and actual access:

- https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.4143/MediaObjects/41592_2017_BFnmeth4143_MOESM206_ESM.pdf — `nmeth.4143_41592_2017_BFnmeth4143_MOESM206_ESM.pdf.txt`: Published SI Fig1 setup and Fig5a four-step heterodimer capture caption; original PDF Fig. 5 p. 5 and Supplementary Table 6 pp. 10–11 rendered and inspected
- https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.4143/MediaObjects/41592_2017_BFnmeth4143_MOESM207_ESM.xlsx — `nmeth.4143_41592_2017_BFnmeth4143_MOESM207_ESM.xlsx.txt`: Published Table1 header only: TF/ORF/protein class/seed identities; gene bodies not curated as library oligos
- https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.4143/MediaObjects/41592_2017_BFnmeth4143_MOESM208_ESM.xlsx — `nmeth.4143_41592_2017_BFnmeth4143_MOESM208_ESM.xlsx.txt`: Workbook header only: predictive AUC comparison/data; detailed rows not read as reaction chemistry
- Unavailable: https://doi.org/10.1038/nmeth.4143 — journal article; no open full text found (publisher page only)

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
Adaptor RV. The model shows this pairing in a detail view. The table
does not assign a physical dye attachment site in the modeled duplex
or establish that the Cy5 primer is a GA2seq amplification primer.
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
