# PHOTON: selected cell preparation

Rajachandran et al. (2025), **Subcellular level spatial transcriptomics with PHOTON**, DOI: 10.1038/s41467-025-59801-3.

## Scope and sources

🟢 Published article PMC12078482, Fig.1 and Methods192–222; published Supplementary Information MOESM1, Table1, original PDF p6. Source text and the whole original table were inspected. Two originals; source investigation closed. The automatically fetched 2024 preprint is superseded and unused. Mandatory scraper ran, and its pointers were checked against these sources. This is a selected capped pass, not a full linked-source or missing-information audit.

## Distinct preparation

🟢 Fixed/permeabilized cells receive both oligo-dT and random-hexamer RT primers. Each carries a fluorescent photocleavable 5′ linker, four N-POM-caged thymidines and an internal biotin-dT. ROI light treatment uncages bases and exposes the primer-derived cDNA 5′ phosphate. After proteinase-K lysis and column purification, a preannealed splint/P7 handle is ligated, and biotinylated cDNA is captured on streptavidin beads. Continued cDNA extension/template switching occurs after capture. This differs from installing photogated transposase adapters on genomic DNA.

## Oligos and local geometry

🟢 Table1 NPOM-RT common ordering, preserving modifications:
`/5Alex546N//iSpPC/G/iNPOM-dT/C/iNPOM-dT/CG/iNPOM-dT/GGGC/iNPOM-dT/CGGAGATGTGTATAAGAGACAG/iBiodT/`
followed by the literal tail `TT TTT TTT TTT TTT TTT TTT TTV N`. NPOM-RT-Random shares the body and ends in `NN NNN N`. Random priming degeneracy is not a source-declared UMI.

🟢 Splint: `CCGAGCCCACGAGACTCGGACGATCATGGG`.
P7 handle: `CAAGCAGAAGACGGCATACGAGATCCCATGATCGTCCGA`.
TSO: `AAGCAGTGGTATCAACGCAGAGTGAATrGrGrG`.
PCR_TSO: `AAGCAGTGGTATCAACGCAGAGT`.
PCR_P7: `CAAGCAGAAGACGGCATACGAGAT`.
The table's unblocked control RT oligos are not substituted for experimental caged primers.

🟡 The local Scene computes pairing of the two 15-base splint arms to the RT-derived 5′ handle and P7-handle 3′ tail, placing an adjacent nick. This models source-known ligation-ready ends; complete RNA/cDNA, sealed product, uncaging efficiency and recovery remain unassembled.

## Order and physical fates

🟢 Main192–222: .4%PFA10min → PBS washes → .5%Triton15min → PBS → RT30minRT/overnight37°C → ROI405nm → PK55°C30min → NucleoSpin → splinted ligation → streptavidin capture/washes → continued RT/TS → washes → five-cycle Q5 amplification → 2.5µl analytical qPCR allocation → additional production cycles → collect supernatant/.8×AMPure → NexteraXT → .7×SPRI → analytical QC → selected DASH route → PK → .8×SPRI → sequencing.

🟢 Adapter annealing makes 50µl stock; only 10µl enters ligation. The model keeps the 40µl remainder. The 2.5µl qPCR assay is not returned to production; its one-third-saturation signal determines additional cycles. Capture/workup washes remove physical fractions without asserting perfect chemical selection. The second source RT-labelled stage is represented as continued extension/template switching with TSO as acceptor, not a newly supplied RT primer. Continued PCR consumes the existing production reaction and adds no second Phusion/Q5 stock.

🟢 The selected HeLa SG route uses DASH. The mitochondrial RNA experiment instead uses SEQuoia RiboDepletion; that alternative is not merged. Cas9 digestion products remain in the mixture until actual workup. Read filters are computational rather than physical DNA depletion.

## Endpoint and limits

🟢 The source names NexteraXT, NextSeq2000 or NovaSeqXPlus; specific index primers, guide panel, complete kit internals, product/primer/read geometry and cycle masks remain unassigned locally. No predecessor kit constructor is imported to fill them. No sequence/reagent absence is claimed. Linked cited-component/vendor originals remain unreviewed within this capped pass.

## Source-qualified public preparation page

Source-qualified public page adds literal stage/reagent inventory with original selected SourceItem retained and covered. Same RT/TS/Q5 supplies expose enzyme, nucleotide and buffer components without fresh duplicate additions. Actual post-WTA Qubit and separate final post-DASH TapeStation allocations preserve analytical/production separation; pre-DASH TapeStation is distinct. Prepared HeLa SG input boundary, exact modified Table1 oligos/local splint, actual10of50ul stock and retainedPCR/no freshenzyme are preserved. Historical NexteraXT/RNP/full occupied cDNA/read geometry remain unassembled. No broad unread obligation was removed.

The public page includes a preparation overview, known molecular components, read scope and a collapsed complete workflow with unresolved-chemistry warnings. Full occupied molecules are not supplied as invented biological sequences. This page is a capped source-supported preparation declaration, not a full linked-original or missing-information audit.


## 2026-11-17 — dual photocaging, local ligation and amplification walkthrough

🟢 Re-read published PMC12078482 Fig.1 and main65–78/Methods192–222, and
inspected the actual Supplementary Table1, PDFp6. Mandatory primer scraper rerun.
Two-original capped pass; not a complete linked-source or missing-information audit.

The page now has eleven connected visible molecular steps plus whole source
modified oligo orders. The minimum poly(A) binding view distinguishes the RNA
priming tail from the dual-caged handle and internal biotin-dT. The randomN6 primer
is a separate priming class, not a UMI. Illumination exposes5′phosphate and uncages
four N-POM-dTs so the source splint can pair. Selected SG laser settings are kept
separate from ovarianGC and25mW characterization experiments.

🟡 Conditional P7-handle–RT prefix–RNA/switch–copiedTSO references check both
actual PCR primer footprints for both oligo(dT)- and random-primed classes. These
are expected end structures, not proof of occupied tissue photoproducts or complete
RT/template-switch reactions. Biotin is attached to the original RT primer, not the
incoming P7 handle; biotin capture alone cannot chemically distinguish every
ligated from unligated biotin-bearing species. PCR additionally requires the P7
arm. DNA copying does not replicate the internal biotin modification.

The workflow keeps the adapter10-of50µl stock allocation, analytical2.5µl qPCR
sample, continued production-PCR mixture and subsequent physical recovery clear.
Earlier pass on the final kit library: historical NexteraXT
loaded ends/index polymers, Tn5 integration/gap filling and full acquired read masks
are unassembled. DASH shows cut and uncut classes followed by ProteinaseK and
actual bead cleanup; it does not make guide sequences, cut coordinates or perfect
fragment depletion up. The mitochondrial SEQuoia branch is not merged into the
selected HeLa-SG route.

## Whole-transcriptome amplification handoff

The typed graph now traces the switched cDNA into the initial PCR. PCR_TSO has a local landing on the copied switch arm, and PCR_P7 has a landing on the first daughter’s complementary P7 interval. The representative amplified material remains in the retained production stock after the separate qPCR sample is removed. Whole switch junctions and later Nextera XT geometry remain open.

## Nextera XT stages before the post-PCR cleanup

The published PHOTON Methods defer preparation of the recovered host
cDNA to Nextera XT FC-131-1024 and specify the subsequent SPRIselect
cleanup. Illumina’s 15031942 v07 guide separates tagmentation,
neutralization, and PCR with the two index primer classes. The graph
now shows those operations before the study’s cleanup. The guide
serves as a kit reference. Actual adapter contacts, index members,
cycle counts and the study’s guide revision remain open.
[Published PHOTON Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12078482/)
[Illumina Nextera XT guide v07](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_nextera/nextera-xt/15031942_07_nextera-xt-product-documentation.pdf)

### Analytical PCR and retained production stock

The published Methods distinguish the 2.5 µl supernatant aliquot and its separate 7.5 µl analytical master mix from the retained production reaction. The analytical mix supplies PCR_TSO, PCR_P7, SYBR Green and Q5. Only the qPCR-derived cycle count feeds back to production; the analytical reaction does not. After additional production cycles, the soluble PCR products proceed through 0.8× AMPure XP recovery before Nextera XT preparation.


## Sequencing the retained Nextera XT library

The PHOTON Methods explicitly name Illumina Nextera XT FC-131-1024 after
WTA recovery. The [XT guide revision 07](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_nextera/nextera-xt/15031942_07_nextera-xt-product-documentation.pdf)
and [Illumina Adapter Sequences v22](https://support-docs.illumina.com/SHARE/AdapterSequences/1000000002694_22_ilmn-adapter-sequences.pdf)
support a representative heterotypic Nextera library. The displayed ends
use the paired Nextera S5 and S7 arms and the P5/i5/S5 and P7/i7/S7 PCR
primer families. The diagram shows eight-base index examples. The
study-selected index kit, pair and exact cDNA junctions remain open.
The uncaged P7 handle used for WTA is a separate earlier stage.

Index PCR completes both flow-cell ends before 0.7× SPRI recovery.
In the selected HeLa route, DASH cleaves the targeted library
molecules. The illustrated intact class retains the full indexed arms
through the proteinase treatment, 0.8× SPRI selection and post-DASH
analytical aliquot. The readout shows this retained class. The
inferred standard Nextera sites place both reads at the insert.
The Methods name NextSeq 2000 or NovaSeq X Plus and report paired
reads, followed by adapter and Q25 trimming and a 35-base retention
threshold. The threshold is part of processing. The study-selected
acquisition and cycle mask remain open.
