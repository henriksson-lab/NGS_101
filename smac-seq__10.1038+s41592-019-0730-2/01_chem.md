# SMAC-seq: source-qualified private model

Shipony et al. (2020), **Long-range single-molecule mapping of chromatin accessibility in eukaryotes**, Nature Methods. [Defining paper](https://doi.org/10.1038/s41592-019-0730-2).

The named SQK-LSK108 kit has a documented AMX 1D dT overhang. Its manufacturer describes the same adapter stock on dA-tailed genomic DNA. This supports a conditional local contact in the selected GM12878 view. The study-selected genomic guide revision, ordered adapter strands, occupied end and seal remain open. [Oxford Nanopore AMX 1D reference](https://patents.google.com/patent/US11085078B2/en)

Sources read: associated manuscript PMC7968351 Results58–68 and Methods134–168; published supplementary PDF MOESM1 cover and Table1. The associated manuscript is explicitly qualified; the final article has not been inspected in this pass. Published SI identifies actual nanopore datasets, controls and GM12878 m6A-SMAC; its remaining figures are not exhaustively reviewed. No preprint or later2022 detailed protocol was merged. Mandatory scraper:0 sequences in0 sequence-positive files. This does not establish oligo absence.

🟢 The yeast method adds both m6A and5mC accessibility marks before native long-DNA readout: M.CviPI plus EcoGII exposure, reagent replenishment, then M.SssI. This combined chemical-mark preparation, not just the ONT platform choice, distinguishes the entry. Results explicitly identify NOMe-seq/dSMF as conceptual predecessors; inheritance is limited to accessibility methylation strategy, never the whole library recipe.

🟢 Yeast: cells are harvested/washed, spheroplasted with Zymolase/DTT, washed, lysed on ice and nuclei pelleted/washed. Initial200U M.CviPI plus200U EcoGII/SAM0.6mM/sucrose300mM reacts30°C7.5min. Then128pmolSAM and “another100U of enzymes” are added and incubation repeats. The split of those100U between the two enzymes remains unassigned. Subsequent60U M.SssI/128pmolSAM/10mMMgCl2 reacts30°C7.5min. Equal-volume stop stock precedes MagAttract HMW DNA extraction. Buffers and carryover are retained in graph mixtures until actual source separation.

🟢 Human GM12878 is a separate source route: nuclei preparation, EcoGII only200U/SAM0.6mM inCutSmart/sucrose,37°C10min,0.2%SDS stop and HMW isolation. Do not add the yeast CpG/GpC treatment to it. Naked-DNA controls are separate preparations at half reaction volume and enzyme amounts; the current graph does not silently pool controls with chromatin.

🟢 Source HMW DNA goes through historical SQK-LSK108 Ligation Sequencing Kit1D, followed by R9.4MinION sequencing for up to48h. Exact historical kit originals, adapter ends, ligation junctions and operational read geometry are unassembled. The kit remains an opaque component. The ONT route is not converted to bisulfite/PCR merely because the paper also includes separate PBAT comparator experiments. Albacore/Tombo processing is computational and does not destroy unwanted DNA in the preparation graph.

🟡 `SelectedModifiedStrand` stores caller-selected m6A/5mC coordinates without changing ordinary DNA bases; it rejects wrong substrate bases, defaults to inferred and does not predict accessibility, marking efficiency, enzyme specificity or endogenous/exogenous origin. Marks do not establish that every nucleotide was accessible or modified. Full reaction validation and a two-reader absence audit remain open. No public schematic is promoted.


## Historical end-preparation reference, 2026-12-03

The [publisher-formatted version of record](https://static1.squarespace.com/static/5d93d88fcd5ddb320534ef42/t/5e4c824aa9ac1a30bee40bb4/1582072435345/Shipony%2BNature%2Bmethods%2B2020)
confirms SQK-LSK108 and the separate yeast and GM12878 exposure branches.
The [historical ONT same-kit control guide](https://nanopore.yilimart.com/static/images/media/1D%20Lambda%20Control%20Experiment%20%28SQK-LSK108%29.pdf)
identifies Ultra II end repair and dA tailing ahead of adapter ligation.
[NEB’s E7546 component documentation](https://www.neb.com/en/products/e7546-nebnext-ultra-ii-end-repair-da-tailing-module)
describes the resulting 5′ phosphorylated and 3′ dA-tailed ends.

The private model uses this evidence for an inferred shared-kit precursor
in both genomic routes. Its native duplex has one 3′ dA at each opposite end
and an unassigned internal sequence and methylation pattern. The exact
genomic guide revision, adapter sequence, ligation and recovery remain open.

## Historical ligation stock and cleanup

The published Methods name SQK-LSK108 for native genomic DNA.
The historical same-kit control guide, CDE_9001_v108_revV_18Oct2016,
pp. 3–4, identifies AMX 1D and Blunt/TA Ligation Master Mix as
separate additions after end preparation. It then describes AMPure
recovery with ABB washes and ELB elution. The private model now
shows the separate adapter and ligase stocks and the subsequent
cleanup. These assignments follow the historical kit reference.
The exact genomic-guide revision, AMX strand order, ligation-facing
ends and sealed native junction remain unresolved. No reads were sampled.
[Defining SMAC-seq article](https://doi.org/10.1038/s41592-019-0730-2)
[Historical SQK-LSK108 guide](https://nanopore.yilimart.com/static/images/media/1D%20Lambda%20Control%20Experiment%20%28SQK-LSK108%29.pdf#page=3)

The SQK-LSK108 1D Lambda Control guide, “AMPure XP bead binding,” distinguishes the magnet-retained fraction, two ABB washes, and clear ELB eluate. The graph depicts those three operations as a same-kit comparator after the native DNA adapter stage. The study’s exact genomic-guide revision, formulation and adapter junction remain open.


## Human and yeast readouts

The GM12878 Results and Methods describe the EcoGII-only experiment and its human accessibility profiles. The common Nanopore data processing paragraph explicitly names sacCer3. The graph assigns that reference to yeast and leaves the assembly used for the selected human branch open. The linked SRA BioProject PRJNA594057 contains yeast records. The authors list a separate GM12878 download. The archive index was inspected without retrieving reads. [Author archive listing](https://zoharshiponh.s3.amazonaws.com/NMETH_2020/index.html)


## Version-of-record confirmation and human nuclei recovery

The typeset final article identifies the GM12878 route, MagAttract 67563,
SQK-LSK108 and MinION R9.4 in its Methods. The GM12878 paragraph describes
one spin after detergent lysis, cold wash-buffer resuspension, a second
spin, then resuspension into the EcoGII reaction buffer. The two spins
now retain nuclei in separate physical recovery steps in the model.
Published Supplementary Table 1 places the mean 5,106-base read length
with the human m6A-SMAC dataset. This is a dataset statistic.
The MagAttract edition and applied nuclei pretreatment, historical
genomic SQK-LSK108 guide revision, AMX donor and junction remain open.
No raw reads were sampled.
[Typeset author-hosted article](https://static1.squarespace.com/static/5d93d88fcd5ddb320534ef42/t/5e4c824aa9ac1a30bee40bb4/1582072435345/Shipony%2BNature%2Bmethods%2B2020) ·
[Supplementary Table 1](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41592-019-0730-2/MediaObjects/41592_2019_730_MOESM1_ESM.pdf)

## Native human marks carried into sequencing

Supplementary Figures 71 and 72 report endogenous CpG methylation and
m6A accessibility profiles from the human GM12878 SMAC-seq dataset.
Figure 73 compares accessibility at transcription start sites. The graph
and preview now both select that human route. The labeled native DNA
interval stays visible through the SDS stop, DNA recovery and library
handoff. Its bases and positions of individual marks remain unknown.

QIAGEN’s October 2017 MagAttract 67563 handbook gives distinct blood and
tissue pretreatments. The paper does not identify an applicable variant for
the stopped GM12878 nuclei. The checked Oxford Nanopore community route
did not return the genomic SQK-LSK108 instructions. The same-kit control
comparison remains conditional and supplies no study-specific AMX strand
or occupied junction. No raw reads were sampled.
[Published Supplementary Figures 71–73](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41592-019-0730-2/MediaObjects/41592_2019_730_MOESM1_ESM.pdf) ·
[QIAGEN MagAttract HMW DNA handbook](https://www.mun.ca/osc/media/production/memorial/academic/faculty-of-science/ocean-sciences/media-library/jsantander/MagAttract_HMW_DNA_.PDF)

## Publication review, 2026-12-21

🟢 The Methods isolate HMW DNA with MagAttract 67563 and build libraries with
SQK-LSK108 "following the manufacturer's instructions"; sequencing used R9.4
MinION flow cells for up to 48 h. 🟡 Under the 2026-12-20 vendor-chemistry rule the
ONT ligation chemistry is drawn without an exact genomic-guide revision: end
preparation adds a 3′ dA to each strand, and the R9-generation adapter top strand
(AATGTACTTCGTTCAGTTACGTATTGCT, ONT Dorado LSK109 template) and its 22-nt partner
are shown sealed to each genomic 5′ end, marked inferred. 🔴 ONT does not publish
the motor protein, leader or the partner strand's 3′ continuation. The MagAttract
pretreatment choice does not change the recovered duplex.
