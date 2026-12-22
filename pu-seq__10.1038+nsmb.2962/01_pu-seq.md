# Pu-seq

Defining DOI: https://doi.org/10.1038/nsmb.2962.

## Selected sources

- `nsmb.2962_PMC4789492.xml.txt`: Associated author manuscript EMS61634 Methods105–119/Fig1d–e. Original alkali→dUTP-complement→NEBNextUltra→delayedUSER→PCR library differs from registeredribosemethods; finalVORapplicability unreviewed.
- `nsmb.2962_supp_NIHMS61634-supplement-2.doc.txt`: AssociatedSI identity/selectedFig1–4captions only. Related replicationresults and mutantclasses; no full sourceversion equivalence or librarydetail inferred.
- `nsmb.2962_41594_2015_BFnsmb2962_MOESM16_ESM.pdf.txt`: PublishedSI DOIidentity and Fig1–4captions, Tables2–3scope. Publishedoriginal identified; data/results captions not treated as absentchemistryproof.

## Source-known preparation and physical readout

🟢 AssociatedEMS61634 Methods115: earlylogS.pombe cells,QIAGEN100/GGenomic-tipDNA.20µgDNA0.23MNaOH55C2h;10µgssDNA2%TBEgel100V2h/acridineorange5µg/ml2h/destainovernight;300–500bp gelregion,NucleoSpinrecovery. Hydrolysis3′ofembeddedrNMP supplies upstreamrNMP2′,3′cyclicphosphate and downstreamDNA5′OHclasses (Fig1d), not an RNaseH2-created3′OH. Exact endpopulations/backgrounds remain unassigned.

🟢100ngssDNA BioPrimeDNA LabellingSystem complement withdUTP substitutingdTTP→AMPureXP/PicoGreen/Bioanalyzer.20–60ng forNEBNextUltra DNA kit: manufacturer endclean/adaptorligation expresslyWITHOUT USER, followed by250–600bp AMPuresizeselection, THEN USERenzyme, THEN13cyclePCR withmultiplexingindexprimers, finalAMPureXP. Source100bpPEHiSeq2500 or150bpPENextSeq500. No genericcanonicaladapterpolymers or unknownindexmember is invented; original kit oligos and complete rungeometry remain unassembled.

USER treatment can generate physical dU-copy fragments; source does not make them disappear beforePCR. Templates/remnants survive the reaction boundary until actualcleanup, with susceptibility/recovery unquantified. A local exact-substrate helper derives alkaline upstream/downstream partitions and a selecteddUTP complement; it does not guarantee completecopy or perfect strandremoval. SourceR1start maps a downstream5′end; inference of adjacentupstreamrNMP and polymeraseusage is distinct from firstphysicalreadbase and chemicalidentity.

Boundary checked against alreadycurated originals: HydEn-seq ligates directly to a hydrolysis-derived downstream5′end and usesT7DNApolymerase complementarysynthesis; emRiboSeq usesRNaseH2/new3′OH and blockedfirstadapter/IonTorrent; Ribose-seq usesAtRNL self-circularization retainingterminalrNMP and2′phosphateprocessing. Pu-seq instead creates adUTP-bearingcomplement beforeIlluminaadapterinstallation and delayedUSER; it is admitted for this preparation distinction, not polymerasemutants/species alone. The detailed2015NatureProtocols10.1038/nprot.2015.116 is a linkedsource, not anotherprotocolentry. Exact historicalBioPrime/NEBNextUltra editions and directly citedZhang2012 *Strand-specific libraries for high throughput RNA sequencing (RNA-Seq) prepared without poly(A) selection*, DOI10.1186/1758-907X-3-9 (mainref39), remain ordinary deferredreading; no unavailableoriginalclaim is made for them.

PublishedSI MOESM16 has matchingDOI/identity but this does not prove the associatedmainMethods equal finalVOR. No extra original chasing beyond this bounded source scope.

## Review boundary

Mandatory whole-bundle oligo scraper run; nohits are not evidence of missingsequence. Capped source pass only, with source-linked targets above. No missingclaims accepted and no independentabsenceaudit. Source-owned private graph/preview remains incomplete, with explicitunreviewedSourceItems and no finishedmarker.

## Bounded unlinked-page adjudication (2026-10-30)

🟢 Associated manuscript115 specifies20ug genomic DNA for alkaline treatment,10ug ssDNA for the gel,100ng selected ssDNA for BioPrime copying, then analytical quantification/sizing before **all20–60ng** converted DNA enters NEBNext library preparation. The graph now traces those source allocations through their actual producer stages. Early untransferred stocks have unassigned amounts and may be zero; no positive remaining quantity is invented. Separate PicoGreen and Bioanalyzer analytical fractions are retained as QC. All post-QA20–60ng feeds NEBNext directly: there is no extra loading/input remainder at that boundary.

NaOH is a molecular contributor separate from the source55C2h environment. BioPrime copying exposes actual dATP/dCTP/dGTP/dUTP and generic copying/priming/buffer functional classes without inventing enzyme identity, primer sequence, priming positions or premix packaging. The later USER contribution is an enzyme catalyst. Separate PCR functional supplies retain unknown composition; the copy-stage dUTP substitution is not silently assigned to PCR. Final known DNA-library kind survives cleanup. USER fragments and original/copy templates are not deleted by the enzyme step.

The original historical_assembly SourceItem remains required and uncovered. Exact BioPrime/NEBNext/Zhang2012 originals, final-VOR applicability, full adapter/end/primer/USER-substrate geometry and study index member remain unresolved. No canonical kit recipe, source absence, generated source inventory or endpoint-only promotion is claimed. SourcePE100HiSeq2500/PE150NextSeq500 contexts stay explicitly qualified; no new original was read or acquired during implementation.

## Bounded BioPrime and strand-selection review — 2026-12-03

🟢 The deposited author manuscript, Methods “Library production and sequencing,”
specifies BioPrime according to the manufacturer’s instructions with a dUTP
substitution and subsequent AMPure cleanup. The matching Invitrogen BioPrime
DNA Labeling System catalog 18094-011 instruction sheet (18094011.pps, 7 February
2006, p. 1 Description, Components, and Labeling Protocol) identifies the random
DNA octamer pool and Klenow large fragment. 🟡 The model uses those kit roles as a
catalog-matched inference because the study does not identify a revision. The
octamer pool has no fixed member or mapped annealing position. The study's
dUTP mix and cleanup take precedence over the guide's biotin-dCTP probe workflow.
[Invitrogen instructions](https://assets.fishersci.com/TFS-Assets/LSG/manuals/18094011.pdf)

🟢 Zhang et al. 2012, Methods “Library preparation” steps 3 and 7–9, confirms the
adapted strategy of marking the copy strand with dUTP and targeting it after
ligation and before PCR. Their cDNA route uses UDG and its own Y-adapter and
indexed primers. Pu-seq explicitly substitutes the NEBNext workflow with delayed
USER and kit multiplexing primers. The Zhang oligos cannot establish the Pu-seq
oligo identities. [Zhang et al. original](https://link.springer.com/article/10.1186/1758-907X-3-9)

The publisher article returned an access error during this pass. Final-version
chemistry confirmation, the study-era NEBNext Ultra kit manual, the exact adapter
and USER opening geometry, indexed primer members and the later Pu-seq protocol's
applicability remain open. No reads were sampled while the procedural source
review is open. The random pool does not supply a fixed sequence for publication.

The original NEBNext Ultra kit family’s E7370 manual, Figure 1 and §1,
describes end repair, 5′ phosphorylation and opposed 3′ dA tails.
The private schematic uses that family-level evidence for an inferred
selected duplex of original DNA and dU-bearing copy entering ligation.
The study’s historical revision and exact adapter strands remain open.
The study’s insert selection still precedes USER, as its Methods specify.
[NEBNext Ultra E7370 manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7370.pdf?rev=4d4a0afe71a14d33a4ca5457312493ae#page=2)


## Adapter terminus in the delegated kit family

The PU-seq Library production and sequencing Methods delegate end cleaning and
ligation to NEBNext Ultra and postpone USER until after insert selection.
The E7370 manual, revision 9.1_1/23, Figure 1, shows the optional uracil-loop
NEBNext adapter pairing a terminal 3′ dT with the fragment’s 3′ dA. Section
2.1 identifies separately supplied oligo packs. Sections 2.4–2.5 apply the
vendor’s immediate USER treatment only to that adapter family. The reference
panel illustrates the vendor terminus. The precise historical oligo set,
ligation junction and products of the study’s delayed USER treatment remain open.
[PU-seq, Library production and sequencing](https://pmc.ncbi.nlm.nih.gov/articles/PMC4789492/)
[NEBNext Ultra E7370 manual, Figure 1](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7370.pdf#page=2)

The kit-family ligation schematic distinguishes the Blunt/TA Ligase Master Mix
from the Ligation Enhancer following the E7370 manufacturer manual. The study
specifies its own timing for USER, after insert selection. The exact study oligo
pack and its ligation junction remain open.
[NEBNext Ultra E7370 manual, Adaptor Ligation](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7370.pdf?rev=6c6cfdc629034e509e51ad54719d22b4#page=3)

The selected 250–600 bp insert class is physically separated after adapter ligation and then enters the delayed USER reaction. The model retains the regional paired insert through PCR and submission. A later Pu-seq study identifies NEB E7645S and E7335 for one adapted workflow. The 2015 actual kit and oligo assignments remain open. [Later Pu-seq library methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7974630/).

An NEB E6000 reference names several compatible adapter packs and records
a lot-dependent primer change for E7335. The later Pu-seq study’s E7335
citation cannot identify which oligo pack and lot the 2015 libraries used.
The selected insert now stays paired through size recovery and enters the
delayed USER reaction with its dU copy. Full adapter and primer assignments
remain open.
[NEB reference, §§1.5 and 1.8](https://www.neb.com/en/protocols/2014/05/27/protocol-for-use-with-nebnext-dna-library-prep-reagent-set-for-illumina-e60001?pdf=true)

## Archived wild-type sequencing comparison

The associated Methods, Library preparation and sequencing, names
100-base paired HiSeq 2500 and 150-base paired NextSeq 500 routes. The
original GSE62108 deposit includes the wild-type S-phase example
GSM1519719/SRX727124. Its paired HiSeq 2000 run SRR1605697 reports
2749132866 bases across 26952283 spots, a mean of 102 bases per spot.
The archive example is scoped to the wild-type comparison. Exact
individual mate lengths, cycles and the run assignment for the selected
library remain open. No reads were sampled.
[Original archive run](https://www.ncbi.nlm.nih.gov/sra/SRR1605697)
[Associated article](https://pmc.ncbi.nlm.nih.gov/articles/PMC4789492/)

## Version of record and Nature Protocols companion — 2026-12-22

This section supersedes the open questions above about version-of-record
applicability, the adapter and the PCR primers.

Sources read (user downloads in the external source directory):

- `user_nsmb.2962.pdf.txt`: Daigaku et al., NSMB 22:192–198 (2015), version of
  record. Methods, Library production and sequencing and Analysis of polymerase
  usage; Fig. 1d–e legend; Accession codes (GSE62108). 🟢 The library Methods are
  word-for-word the author manuscript text used before: 0.23 M NaOH, 55 °C, 2 h;
  10 µg on a 2% TBE gel; 300–500 bp; BioPrime with dUTP for dTTP; all 20–60 ng into
  NEBNext Ultra without USER; 250–600 bp AMPure insert selection; then USER and 13
  PCR cycles with multiplexing index primers; 100-bp PE HiSeq 2500 or 150-bp PE
  NextSeq 500. The 5′ end of R1 is the 5′ end of the alkali-hydrolysed ssDNA.
  The version of record does not cite the Nature Protocols paper (published later).
- `user_daigaku_41594_2015_BFnsmb2962_MOESM16_ESM.pdf.txt`: published SI; same
  content as the cached MOESM16 copy (results figures and tables, no library chemistry).
- `user_puseq_nprot.2015.116.pdf.txt`: Keszthelyi et al., Nat Protoc 10:1786–1801
  (2015), the same group's detailed protocol for the method "developed for use in
  S. pombe" in the defining paper. Introduction, Fig. 3 legend, Reagents, Steps 18–61,
  Troubleshooting, Timing.
  - 🟢 Reagents: NEBNext Ultra DNA library prep kit **E7370S**, NEBNext multiplex
    oligos for Illumina **E7335**, BioPrime 18094-011, dUTP R0133, AMPure XP.
  - 🟢 Introduction and Fig. 3: the end-repaired duplex is ligated to **hairpin
    adapters that contain a uracil at the apex** of the loop. USER cleaves the dU
    copy and the loop apex, leaving the original strand "tagged at both ends, with
    the 5′ and the 3′ tags being distinct"; primers R1 and R2 (universal and index
    primers) then amplify it.
  - 🟢 Step 31–32: NEBNext End Repair buffer and End Prep enzyme mix; the 3′ overhang of
    the original strand beyond the random-primed copy is digested (Fig. 3).
  - 🟢 Steps 33–35: NEBNext adapter for Illumina, 15 µM diluted to 1.5 µM, Blunt/TA
    ligase master mix. Step 47–48: USER, NEBNext High-Fidelity 2× PCR master mix,
    Universal PCR primer and a sample-specific index primer, 37 °C 15 min then 13 cycles.
  - Scraper: 0 oligo hits in the whole bundle; the protocol prints no sequences,
    only catalogue numbers.

🟡 Model: the adapter is the standard NEBNext uracil-loop adaptor and the PCR primers
the E7335 Universal PCR Primer and a 6-nt Index Primer (index member unassigned).
Their bases come from `lib/illumina.py` (NEB oligo-kit orders) under the 2026-12-20
standard-vendor-chemistry rule, marked inferred. After USER the original strand reads
5′-[Read 1 arm]-original 5′ end…insert dA-[Read 2-side arm]-3′, so Read 1 starts at
the base immediately 3′ of the hydrolysed ribonucleotide, as the analysis requires.
The dU copy is fragmented; the PCR contact is on the original strand.

Differences between the two papers (protocol versions, not errors): Nat Protoc uses
0.3 M NaOH (defining: 0.23 M); for size-selected ssDNA it copies with T4 DNA polymerase
in NEB 2.1 buffer with 8N primers, keeping BioPrime Klenow only for non-size-selected
DNA (defining: BioPrime for gel-selected DNA); it combines USER and PCR in one tube.
The model follows the defining article throughout. Nat Protoc Step 63 trims one base
from the 5′ end of reads during alignment (`--trim5 1`); this is an analysis setting
and is not modelled.

Apparent published errors (in `catalogue/published_discrepancies.md` via the graph):

- Nat Protoc gives the post-ligation insert window as ~250–6,000 bp (Steps 36–46
  heading) and ~250 to ~5,600 bp (Timing) for a 0.35×/0.26× AMPure selection; the
  defining paper gives 250–600 bp. The model uses 250–600 bp.
- Article: HiSeq 2500 for 100-bp PE reads; SRA SRX727119/SRX727120: HiSeq 2000.

- Nat Protoc Step 19A(ii) stains with "0.5 µg/ml acridine
orange solution (2,000× dilution in water from 10 mg/ml stock)"; a 2,000× dilution of
10 mg/ml is 5 µg/ml, the defining paper's value. Declared on the gel step and shown on
the page; the model uses 5 µg/ml.
