# APEX-seq

Fazal et al.(2019), *Atlas of Subcellular RNA Localization Revealed by APEX-seq*. DOI https://doi.org/10.1016/j.cell.2019.05.027 .

🟢 Associated accepted manuscript PMC6786773, provenance71; Results93–99 direct RNA labeling versus protein crosslink capture, Methods223/229/245/249 inspected. Main published VOR applicability unverified; linked NIHMS chemistry supplements are gated. Automatically fetched preprint454470 is superseded and not read or used. Mandatory full acquired-bundle scraper run; relevant sequencing preparation uses named historical kit, while extracted5S/qPCR sequences belong to validation, not sequencing-library adapters. No absence claim.

The source-qualified route uses APEX2-expressing cells, BP500µM30min37°C, then H2O2final1mM1min. Quench5mMTrolox/10mMascorbate/10mMazide, wash3times with Trolox/ascorbate DPBS. Harvest/pellet cells, RNeasyPlusMini RNA extraction with gDNA-eliminator column and RWT wash substitution. Neither microscopy fixation nor the separate dot-blotDNase/UV procedure is inserted into the sequencing route.

Direct RNA labeling is distinct from APEX-RIP protein labeling and formaldehyde capture. Guanine/phenol adduct characterization and selected RT stops are validation evidence, not a guarantee of RNA site specificity or an obligatory sequence mismatch. The exact RNA-adduct structure and copying distribution remain unassembled.

Source RNA is captured on Pierce streptavidin magnetic beads2h4°C and washed3times inB&W. ProteinaseK/sarcosine42°C1h then55°C1h liberates RNA-containing preparation; physical bead/protein remnant removal is not inferred from proteolysis alone. RNA Clean&Concentrator-5 purification follows. TruSeqstrandedmRNA preparation includes polyA selection; MiSeqQC precedes HiSeq4000PE75. Total-RNA MITO experiments omit polyA selection as a separate branch. Historical kit internals and exact oligos/strand/read geometry remain unreviewed and opaque. No whole-recipe import from APEX-RIP.

## Bounded publication follow-up (2026-10-30)

The required `pending_vor` and `pending_kit` items remain uncovered. Associated-manuscript223/245/249 supports the direct RNA-labeling, capture and library/QC route, but does not establish whole final-Methods or historical-kit geometry. A named TruSeq library class is not a waiver of those source obligations. The poly(A)-selected route remains distinct from the MITO total-RNA alternative.

The limited fixes represent BP, H2O2 and Trolox/ascorbate/azide quench supplies as actual molecular contributions, with separate stated conditions. APEX2 remains expressed in the source cells rather than becoming a fresh free-enzyme addition. The source medium replacement before quench has a physical reject; subsequent washes/extraction retain their own physical fractions. Proteinase treatment does not automatically remove or reverse a direct RNA-bound label. Historical TruSeq supplies are molecular inventory with internal packaging/geometry unresolved.

MiSeq library-QA material is now separated from retained library stock, followed by a selected HiSeq4000 contribution and unresolved untransferred stock. The source greater-than80% unique-read criterion is analytical QA, not physical removal of sequence reads or an invented molecular purification. No RNA Bioanalyzer step was added: Methods245 says this RNA was typically not bioanalyzed.

A literal reviewed subset covers the source-supported preparation and allocation steps while leaving the full historical library handoff and final-version scope unresolved. Same one associated-manuscript original only; no new acquisition or expanded reading. Six affected checks and a temporary private render pass; no public builder or completion marker. Notes status remains a source-scope hold.


## Publication readiness

The author lab's copy of the Cell version of record confirms the poly(A)-selected library, MiSeq library QC and HiSeq 4000 paired-end 2 × 75 reads. The final publication contains a kit discrepancy. The APEX-seq library-preparation Methods describe TruSeq Stranded mRNA and explicitly call the libraries stranded. The Key Resources Table names TruSeq RNA Sample Preparation v2 and gives RS-122-2001. Illumina's specifications list RS-122-2001 under RNA v2 and different catalog numbers for the Stranded mRNA family. [Published Cell article](https://static1.squarespace.com/static/5cb63ceb0b77bd52bea84443/t/6228e7185945fa24ab28fe46/1646847779526/Atlas%2Bof%2BSubcellular%2BRNA%2BLocalization%2BRevealed%2Bby%2BAPEX-seq.pdf)

Both named kit manuals support poly(A) RNA selection on oligo(dT) beads followed by elution. The preview shows a representative eight-base local duplex to illustrate that shared step, with full RNA-tail length and bead-oligo sequence unassigned. The exact kit, downstream strand chemistry, adapter/index assignments and applicable extraction/workup details remain under review. [Stranded mRNA guide](https://crtp.ccr.cancer.gov/wp-content/uploads/fsgc-protocols/truseq-stranded-mrna-sample-prep-guide-15031047-e.pdf) · [RNA v2 guide](https://dnatech.ucdavis.edu/sites/g/files/gdvnsk15531/files/inline-files/004.TruSeq_RNA_SamplePrep_v2_Guide_15026495_A.pdf)

Both candidate kit guides describe blunt cDNA receiving one dA on each 3′ end
before adapter ligation. The preview now shows that shared, inferred geometry
with unknown cDNA bases. The guides differ in how the duplex is prepared, and
the study's kit discrepancy still prevents assigning strand chemistry or the
exact adapter and index.

### Conditional finishing from the Methods-named kit

The historical TruSeq Stranded mRNA guide 15031047 Rev. E, pp. 28–40, describes ligation at a complementary 3′ dA/dT contact, AMPure recovery, adapter-directed enrichment PCR, and post-PCR cleanup. The preview follows those operations conditionally into the study's separate MiSeq quality check. The Key Resources Table specifies TruSeq RNA v2, so the exact study kit, adapter arms and occupied PCR sites remain unresolved. [Stranded mRNA guide](https://crtp.ccr.cancer.gov/wp-content/uploads/fsgc-protocols/truseq-stranded-mrna-sample-prep-guide-15031047-e.pdf)

🟢 STAR Methods select libraries for HiSeq 4000 based on the separate MiSeq acquisition and its unique-read criterion. The retained library stock enters the production run after that check. The original does not establish a loading split or an untransferred fraction.

## RNA QC source scope

STAR Methods (PMC6786773 JATS lines 245–249) distinguish typical handling of recovered RNA (advanced as-is) from the Bioanalyzer RNA integrity demonstration in Figure S2G (caption line 533). The published library method names TruSeq Stranded mRNA, while the Key Resources Table lists TruSeq RNA Sample Preparation v2. The conditional finishing schematic preserves this unresolved kit identity. The integrity control does not define a routine library RNA QC step.

## Source follow-up

An official GSE116008 record, GSM3207009, identifies the nuclear-fractionation comparator and names TruSeq generically. This is a separate preparation with RNeasy. Its library metadata cannot adjudicate the exact TruSeq lot or revision of the APEX-enriched sample. The current Cell/PMC supplemental retrieval routes did not expose a procedural original that resolves the discrepancy. [GEO GSM3207009](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3207009).

### Conditional Stranded mRNA cDNA preparation

The Methods-named Stranded mRNA guide connects final poly(A) elution
with fragmentation and random priming. Its next stages produce an
RNA–cDNA hybrid, replace the RNA with a dUTP-marked second strand,
and recover blunt cDNA with AMPure before adenylation. The preview
now carries that conditional lineage through those reactions and keeps
the published disagreement with the RNA v2 kit visible.
[Illumina guide 15031047 Rev. E, pp. 19–27](https://crtp.ccr.cancer.gov/wp-content/uploads/fsgc-protocols/truseq-stranded-mrna-sample-prep-guide-15031047-e.pdf)

The conditional TruSeq Stranded mRNA route stops ligation before two separate AMPure XP recoveries. The first recovery eluate enters the second recovery. The second recovery feeds the PCR. This follows the Add STL and Clean Up ALP sections of the manufacturer’s Rev. E reference. The Methods/Key Resources Table kit conflict remains open. [Illumina TruSeq Stranded mRNA guide](https://crtp.ccr.cancer.gov/wp-content/uploads/fsgc-protocols/truseq-stranded-mrna-sample-prep-guide-15031047-e.pdf).

The official NES cytosol target records identify TruSeq Stranded mRNA for
both selected replicates. This supports the kit family named in STAR
Methods and the separate MiSeq quality check followed by HiSeq 4000 paired
75-base sequencing. The schematic displays the different kit name printed
in the Key Resources Table. Study kit revision and native oligo contacts
remain open. [Target 1](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3206960) ·
[Target 2](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3206961)

The Target 1 run SRR7367284 stores two fixed 76-base mates on HiSeq 4000.
The paper reports a 2 × 75 run. The archive alone cannot explain the
one-base difference or establish how the sample index was acquired.
[Target 1 sequencing run](https://www.ncbi.nlm.nih.gov/sra/SRR7367284)

The RNeasy Plus Mini guide supports retention of the gDNA Eliminator
flow-through before binding RNA to a separate column. The model uses the
study's RWT substitution and separates RNA integrity assessment from the
material entering enrichment. The later Zymo RNA cleanup of the
Proteinase K preparation follows the reviewed kit-family reference.
[RNeasy Plus Mini Quick-Start Protocol](https://www.qiagen.com/en-US/resources/download/Protocols/rneasy-plus-mini-kit-en)

Zymo’s manual v2.2.1 gives the binding-buffer and ethanol conditioning,
column retention, separate prep and wash buffer passes, and water elution.
The study names the kit family. The exact SKU, manual revision and use of
optional DNase treatment remain unassigned. [Zymo manual, p. 3](https://digitalassets.avantorsciences.com/adaptivemedia/rendition?clid=SAPDAM&id=0db09cef8e53e53ad7e8cdc55e42c2fcbfe2eee8&prid=original&vid=8372d42d2fb275d282dd041873d5366a76ad4340)

The guide-based model separates the dUTP nucleotide supply from the enzyme. Uracil in the second DNA strand stays with the ligated precursor; the amplified daughter depicts the same local adapter–cDNA boundary. Both independently archived NES cytosol targets store fixed 76-base mates on HiSeq 4000, compared with the paper’s reported 75 cycles per end. [Published APEX-seq](https://doi.org/10.1016/j.cell.2019.05.027) [Target 1](https://www.ncbi.nlm.nih.gov/sra/SRR7367284) [Target 2](https://www.ncbi.nlm.nih.gov/sra/SRR7367285)


### 2026-12-21 library and source review

The thirteen gated NIHMS supplements are author-manuscript copies of the
published Cell supplements. Their JATS captions identify them as
Table S1 (RT-qPCR, IVT-template and 5S gDNA-block primers for validation),
Tables S2–S6 (mapping and analysis results) and Figures S1–S7. None carries
library chemistry; the final Cell STAR Methods and the TruSeq Stranded
mRNA guide cover the library.

The adapters, PCR primer roles and sequencing primers are standard
Illumina TruSeq Stranded mRNA chemistry. Following the 2026-12-20
standard-chemistry rule they are drawn 🟡 from Illumina adapter
documentation (`lib/illumina.py`) with the kit named. The final library
is copied from the dU-free first strand: P5 and the Read 1 site, the
adapter-derived T, the cDNA insert, the A followed by the Read 2 site
and indexed arm, a placeholder six-base index, and P7. Read 1 therefore
reports the RNA-antisense first strand. The study index member and
index-read cycles are not reported. The PCR Primer Cocktail oligo order
is not printed by Illumina, so the PCR footprints stay undrawn.
