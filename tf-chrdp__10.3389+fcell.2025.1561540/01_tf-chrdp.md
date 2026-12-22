# TF-chRDP: shared p53 chromatin capture, separate DNA and RNA libraries

Defining published original: Ning et al., [Frontiers2025 DOI10.3389/fcell.2025.1561540](https://doi.org/10.3389/fcell.2025.1561540).

## Sequencing boundary review — 2026-12-19

Methods 3.13 and 3.18 use BGI Tn5 LS-EZ-E-00009O and Vazyme TD202 for
both independent preparations. A contemporaneous paper from the same
research group names the exact BGI enzyme and prints ME, ME_A and ME_B
in Table 1. Its probe-labeling workflow supports the compatible
mosaic end and the S5/S7 handle sequences. The fluorophores are
specific to the probe workflow. TF-chRDP leaves its sequencing adapter
loading and stock orders open.
[Yang et al. 2025, Table 1 and §§4.3–4.4](https://pmc.ncbi.nlm.nih.gov/articles/PMC11901021/)

Vazyme’s S603 v9.1 guide prints complete compatible N5/N7 primer
families and lists TD202 among the compatible stocks. The TD202
v24.1 insert independently gives eight-position index families and
their orientation conventions. The manufacturer notes a July 2024
index-set update, and N501 from the earlier v5.1 example is absent
from the v24.1 list. The diagrams therefore show both compatible
fixed P5/P7 termini and the index widths with the exact members
unassigned.
[Vazyme compatible primer orders](https://cellagentech.com/content/product_files/Vazyme/S603_Hyperactive_pA-Tn5_Transposase_for_CUT%26Tag.pdf)
[Vazyme TD202 v24.1](https://www.biorbyt.com/images/pub/media/additional_documents/New_site/Manual/vazyme/TD202.pdf?timestamp=20260128)
[Vazyme TD202 revision history](https://bio.vazyme.com/product/187.html)

Each open route shows a representative inferred S5/S7 tagmented
duplex with two nine-base gaps, the productive copy completion in the
72 °C indexing hold, and P5/P7 incorporation with the indexed
primers. The confirmed PE150 acquisition and the inferred read
contacts are shown for both finished libraries. The study's
Data availability statement provides no raw-run accession. No reads
were sampled. Exact sample indexes, index cycles and the experimental
loaded adapter composition remain open.

## Inspected source and boundary

🟢 Published main PMC11925928, actual header/reagents/Methods265–479/Results497–503 and originalFigure1 PDFp9. This is one original, with XML/PDF representations, already selected and closed by the coordinator in `/tmp/ngs43-root-originals.tsv`; implementation rereads the same original only. Mandatory bundle scraper returned0hits, which is not an oligo-absence claim. Historical Tn5/index-kit/mix manuals and any linked supplements remain ordinary unread. No whole canonical Nextera/Illumina oligos are borrowed.

The selected HCT116/5-FU/p53 route starts with same-treatment cells, applies FA then EGS dual-crosslinking, and captures intact protein/DNA/RNA complexes. Three physical post-IP allocations supply DNA, RNA and LC-MS/MS; these are separate fractions, not a single molecule with joined DNA/RNA/protein sequence tags. Protein output is retained as an analytical fate, not a fabricated NGS library.

## Shared preparation and real fractions

🟢 Source culture receives375µM5-FU for9h. Per-dish references are20ml1%FA20min, glycine1.74ml2.5M10min, washes, then20ml2mMEGS45min and the same glycine quench/washes. Approximately20million cells per dish are pooled by treatment, then30million-cell samples are selected. Dish multiplicity and aggregate reagent amounts are unassigned rather than inventing a one-dish30million-cell preparation.

🟢 Prepare150µlProteinGbeads per antibody and50µlpreclear beads per source sample; prewash each three times. Anti-p5310µg binds washedIPbeads in500µl0.1%Triton/DPBS8h4°C. Nuclear lysis/permeabilization precedes three actual1ml sonication tubes per sample; source suspensions are recombined before clarification. Recovered chromatin1ml-tube distribution and subsequent aggregate IP allocation convention remain unassigned.

🟢 After preclearing, allocate **two10µl controls**, one DNA and one RNA, before IP. Actual remaining chromatin enters washed antibody-bound beads overnight4°C; excluded supernatant and low-salt/high-salt/TE wash fractions stay explicit. Only after washing are actual bead-associated complexes allocated into the three DNA/RNA/protein tubes, with unassigned fraction sizes.

## Separate downstream routes

🟢 DNA and DNAQC use65°Covernight ProteinaseK decrosslinking, magnetic removal of production beads, Zymo DNA purification,15µlelution and14µlcollection. Production and QC DNA remain separate. DNAQC supplies source Tn5-testing reactions and analytical fragment/quantity checks.

🟢 RNA and RNAQC instead use50°C45min ProteinaseK,95°C10min, chill and500µlTRIzol. Chloroform extraction retains400µlaqueous fraction, followed by600µlEtOH and miRNeasy micro purification. Actual80µlDNaseincubationmix is the same physical stock containing DNase andRDDbuffer, not an added fresh enzyme plus duplicated whole mix. Source RWT flow-through is reapplied once, then discarded; RPE/EtOH washes and14µlelution precede65°C15min DNase inactivation.

🟢 Select13µlRNA, add1µl50ng/µl random hexamers and1µl10mMdNTPs. RandomN6 is a primer family, **not a deduplication UMI**. First-strand SSIII reaction totals30µl; second-strand synthesis uses actual E.coliDNApolymeraseI/RNaseH/DNAligase at16°C2h, then3.3µlT4DNApolymerase12°C15min and10µl0.5MEDTA. Source294µlAMPure1.8×,14µlelution/12µlcollection and Qubit/Qsep precede RNA-control testing or RNA-library preparation.

🟢 Section3.18 explicitly reuses local3.13 tagmentation/PCR/size selection for RNA-derived double-stranded cDNA. The DNA-testing recipe specifies0.33µlTn5 and8µl4ngDNA. Optimized production dose/transfer conventions and RNA testing amounts remain unassigned; those reference numbers are not asserted as measured optimized amounts. Catalyst and functional DNA-adapter inventory come from the same actual selected transposome stock; unknown whole adapters are not separate fresh reagents. Source25µlHigh-Fidelity2×PCRMasterMixM0541 supplies enzyme/nucleotide/buffer components from that same physical allocation. Indexone(i7)/Indextwo(i5)1µl each have unassembled whole orders/selected values. Source DNA-testing reference programme:55°C10min tagmentation;3µl0.2%SDS37°C5min/RT5min/ice>5min; PCR72°C3min/98°C30s/eightcycles98°C15s60°C30s72°C3min/72°C5min.

🟢 Testing uses input-control DNA or input-derived cDNA and1×AMPure cleanup, ending as QC. Production uses the corresponding captured DNA or RNA-derived cDNA. After adjusting PCR product100µl, add61µlAMPure and RETAINsupernatant; add19µl more to that fraction, giving0.8× relative to the original100µl, and RETAINbeads. Elute8µl, collect6µl, quantify and select a loading aliquot, retaining unused stocks. Both independent libraries have NovaSeq6000PE150 acquisition; they are not physically combined with each other or their controls in this graph.

## Molecular limits

Whole loaded Tn5 adapters, indexed primer bodies, historical kit formulations, exact substrate sequences/crosslinks, transcript priming sites, genomic target junctions and complete read landing remain unassembled. Protein fraction is a non-NGS assay continuation outside this model, not a QC control. Source programme reuse is local and explicit; it does not establish equal DNA/cDNA substrates or products. Testing thresholds are source empirical calibration criteria, not imposed perfect yields. No full-molecule/absence audit or source-missing claim.

## Public workflow scope

The source-qualified page now links the shared capture to the independent DNA and
RNA-derived sequencing preparations. Its explicit source inventory follows the
published Methods3.1–3.18, including control/production arms; adding an unreviewed
input or operation still fails the normal publication gate. Terminal analytical
aliquots are typed as QC, while the protein fraction remains an unresolved non-NGS
assay continuation. Whole kit oligos, molecular products and occupied sites remain
unassembled and visibly qualified; page publication does not establish those claims.


## Visible molecular walkthrough — 16 November 2026

🟢 Re-read the published Methods3.3–3.9 and3.13–3.18 and rendered Figure1 (PDFp9). The public page now leads with three connected workflows: shared capture, DNA recovery/library construction, and separate RNA recovery/RT/second-strand/library construction.

🟡 The drawings are explicit molecule classes, not fabricated sequence-bearing substrates or simulations. Crosslinked DNA/RNA are associated through the captured protein complex, not covalently ligated into a sequencing chimera. Random hexamers are primers, not UMIs. RNA first-strand and second-strand synthesis precede DNA tagmentation. Chromatin DNA and RNA-derived cDNA remain separate labelled branches; no physical library pooling is invented. Exact Tn5 transfer/gap geometry, whole index/adapter orders, crosslink atoms, primer occupancy and residual species remain unresolved. The process graph's completeness and source-review status are unchanged.

The historical source test Tn5 amount is not assigned as an optimized production dose. Two-stage bead selection retains the first supernatant then the second bead-bound fraction. Figure1's molecular order is explained in the page rather than replaced by the graph of inventory components and controls, which stays available in details.


## Representative TD202 indexing product

The defining equipment list names Vazyme TD202, and Methods 3.13 and 3.18 use Index one and Index two for the DNA and RNA-derived routes. The [manufacturer’s TD202 v5.1 guide](https://cellagentech.com/content/product_files/Vazyme/TD202_TruePrep_Index_Kit_V2.pdf#page=1) gives N501 as `TAGATCGC`. The two PCR views show that interval as an inferred representative i5 member, with its complementary strand computed. The exact study revision, selected index pairs, full primer bodies and their footprints remain open.

## The RNA-derived substrate for tagmentation

The RNA and input-control routes now retain the random hexamer
contribution from priming into SuperScript III reverse transcription.
The first-strand preparation enters the same-tube RNase H, DNA
polymerase I and DNA ligase reaction. The named Second Strand Buffer
(10812-014) is intended for this second-strand reaction. Section 3.16
then adds T4 DNA polymerase M0203S, whose manufacturer documents
blunt-end repair. The model carries an inferred blunt duplex through
the EDTA stop, cleanup and allocations into tagmentation. The selected
view leaves residual RNA, occupancy, phosphate state and the actual
distribution of cDNA ends open.
[Published Methods 3.15–3.18](https://doi.org/10.3389/fcell.2025.1561540) · [Second Strand Buffer guide](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/10812014_Second_Strand_Buffer_man.pdf) · [NEB M0203](https://www.neb.com/en-us/products/m0203-t4-dna-polymerase)


The random hexamers and nucleotides added before heating remain in the same priming mixture for first-strand synthesis. Neither appears as a fresh RT addition.
