# HiCuT — bounded published-source preparation

[Defining publication](https://doi.org/10.1371/journal.pgen.1010121). Two closed published originals: PMC8979432 main135–159 (chemistry143/147/151/153/157) and originalS4Table`s010.pdf` actualp1. Whole-bundle scraper `/tmp/ngs39-hicut-scraper.log` run before handoff; actualS4render independently inspected. No vendor/predecessor/new original followed.

🟢 HiCuT combines in-situ contact ligation with antibody-directed pAG-Tn5 targeting/tagmentation and indexed library amplification. Plain **dATP**, not biotin-dATP, is used in contact fill-in; no biotin-junction pulldown is inserted. ConA attaches nuclei for washing; it is not a physical antibody IP. Selected CTCF branch represents the preparation; PolII/H3K27ac and cell types are branches rather than extra methods. Complete occupied contact molecules, native fragment ends and loaded transposome oligo bodies remain unassembled.

🟢 Source100,000cells fixed.5ml1%formaldehyde10minRT/.2Mglycine5minRT+15minice; wash.05%BSA/PBS and2000g5min. Then3mMDSG500µlPBS40minRTrotation/.4Mglycine5min, repeatBSA/PBSwash. Hi-Clysis10mMTris8/10mMNaCl/.2%Igepal/proteaseinhibitor30minice;2500g5min/washNEBuffer3.1. BSA is an actual molecular carrier/additive, not an unexplained condition label.

🟢 Nuclei161µlNEBuffer3.1+19µl1%SDS65°C10min/ice;21.5µl10%Triton37°C15min900rpm. Add20µl10UµlDdeI/4µl50UµlDpnII/2µl1×NEBuffer3.1,37°C3h orovernight with30son/4minoff900rpm;65°C20min. Source calls35µl fill master:18.75µl.4mMdATP;.75µl dTTP/dGTP/dCTP at10mMeach;5µlDNApolI,37°C2–3hrotation. Listed nucleotide-volume wording/remaining balance is retained without inventing water or normalizing total. Actual332.5µl ligationmaster60µl10×T4buffer/50µl10%Triton/6µl10mgmlBSA/2.5µl400UµlT4ligase/214µlwater,RT2–3h. Pellet/wash200µlexchangebuffer, resuspend100µl. Select25µl; remaining75µl is not silently consumed or discarded.

🟢 Activate10µlConA beads with2×100µlactivationbuffer, resuspend100µl and add to25µlnuclei;RT10min, magnet/remove supernatant. Add50µlantibodybuffer/1µgCTCFprimary,2hRT orovernight4°C; magnet/remove supernatant. Add50µllowsaltdigitonin/.25µgsecondary,RT30min; wash2×200µl. Add50µlhighsaltdigitonin/2.5µl20×CUTANApAG-Tn5,RT1h/wash2×200µl. This loaded source complex contains enzyme and oligos but their whole sequences/ends are not inferred from commercial brand or PCR tails.

🟢 Tagmentation50µlbuffer10mMMgCl2/37°C1h, **remove this supernatant**. Retained material is resuspended in50µlReleaseBuffer, which literally lists10mMTAPS8.5, **0.2mMEDTA and22.5mMEDTA**, .5%SDS and1µl20mgmlproteinaseK. Both EDTA descriptors remain explicit, with intended concentration unassigned.58°C1h/68°C2h, then **collect the new release supernatant** for ZymoD5210/elute21µl. The removed tagmentation supernatant and collected release supernatant are different fractions.

🟢 PCR source adds2µluniversali5, barcodedi7 at10µM with **volume unspecified**, and25µlCUTANAHighFidelity2×master. The one actualmaster supplies polymerase/nucleotide/buffer components; no duplicate fresh reagents are invented. Initial58°C5min/72°C5min/98°C45s;18cycles98°C15s/60°C10s/72°C1min. AMPure size selection has no assigned ratio in this pass; elute15µlQiagenbuffer. SeparateactualQubit/qPCR analytical aliquots, retained production/loadingstock and untransferred stock. NextSeqPE75; complete readlanding/index-cycle/mature-library structures remain unassembled.

🟢 S4 universal i5 sequence wraps within its **same Sequence cell**: first55nt plus`GTGTAT` gives61nt. The final6nt are neither a separate barcode-column value nor an asserted publication error. Whole source order:

```
AATGATACGGCGACCACCGAGATCTACACTAGATCGCTCGTCGGCAGCGTCAGATGTGTAT
```

🟡 Its computed parts are canonicalP5 + fixedi5`TAGATCGC` + NexteraS5 + first10ntME. Each i7 isP7 + selected8ntsampleindex + NexteraS7 + first7ntME. These are local sequence decompositions, not proof of complete loaded-Tn5 oligos or an inherited vendor recipe. S4 contains12unique i7 orderings; printedi7_11 andi7_12 rows repeat identically. The model permits source-listed indexes without assigning a study-specific member; N8 means unassigned sampleindex, not degenerate synthesis or UMI. A narrow universal-i5 text-guard exception covers extraction of the wrapped cell, backed by the complete printed source fixture and actualp1 image; shared parser unchanged.

Full reagent factories, exact loaded pAG-Tn5 structures, occupied contact/junction/library products, final primer landing and cleanup yields remain unassembled. This capped private partial model is not a complete source/chemical review or accepted missing-information audit.

## Local PCR primer intervals

Table S4 gives the i5 and i7 primer sequences, ending in 10 and 7 bases of the mosaic end respectively. The private model pairs each terminal interval to its inferred complementary template in a separate view. Full priming spans, loaded transposase oligos and the connection through a single contact fragment remain open.

## Post-tagmentation fill-in before cycling

The published “Library amplification” Methods lists two initial holds at
58 °C and 72 °C before the 18 PCR cycles. EpiCypher’s period CUT&Tag
Protocol v1.4 (10 June 2020), §VI 38a–b, identifies the matching holds as
fill-in and extension. The model now follows the Zymo-recovered DNA
through these holds and then into amplification. Both operations reference
the original 25 µl master-mix components and the same primer additions.
The HiCuT Methods supply the PCR schedule and their separate Zymo
purification; the comparison does not assign the vendor’s direct-to-PCR
handling, cleanup ratio or i7 addition volume to the study.
[EpiCypher v1.4 protocol](https://d1lqgfmy9cwjff.cloudfront.net/bio/pdf/admin/ep_CUTANA_CUT%26Tag_protocol.pdf)

The PCR input records the post-fill DNA mixture, with the Table S4
mosaic-end contacts kept as separate conditional reference views. Full
occupied primer sites, the loaded transposase oligos and complete final
library remain open. The sequencing plan now records the published
75 cycles on each mate. Index-read cycles and study-selected i7 members
remain open. No study reads were sampled.
[Published HiCuT methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8979432/)

## Tagmentation with the retained transposase

The published “Chromatin cleavage and tagmentation” Methods apply the
loaded CUTANA pAG–Tn5 before two high-salt washes. Tagmentation then
uses the retained bead-associated preparation and a new magnesium
buffer. The graph identifies the retained catalyst and oligo components
as the same stock used for targeting. The removed tagmentation
supernatant and the subsequently collected release supernatant are
separate physical outputs. Loaded oligo orders and occupied DNA ends
remain unresolved.
[Published HiCuT Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8979432/)

### DNA release before column purification

The [published HiCuT Methods, Chromatin cleavage and tagmentation](https://pmc.ncbi.nlm.nih.gov/articles/PMC8979432/) remove the tagmentation supernatant, incubate the retained material with Proteinase K and Release Buffer, then collect a new DNA-containing supernatant for column purification. The model represents the protease treatment and the later physical transfer separately.

The main article lists 0.2 and 22.5 mM EDTA in the same paragraph and
specifies 1 µL of 20 mg/mL Proteinase K. The accompanying step-by-step
protocol gives a single EDTA concentration of 22.5 mM and specifies 1 µL
of 10 mg/mL Proteinase K. The model uses that protocol's Release Buffer
recipe. The concentrations actually used for the selected run remain open.
[Published step-by-step protocol](https://journals.plos.org/plosgenetics/article/file?type=supplementary&id=info:doi/10.1371/journal.pgen.1010121.s011)

The published In situ contact generation Methods (PMC8979432, line 147)
separates the DdeI/DpnII digestion from a 65 °C heat-inactivation hold
before adding the DNA polymerase I fill-in mix. The schematic now shows the
digested chromatin passing through that hold before fill-in. Occupied cut
sites, fragment classes and any residual enzyme activity remain unassigned.


## Predecessor contact chemistry

The cited in situ Hi-C and Hi-C 3.0 papers establish overhang fill-in followed
by ligation in nuclei. Hi-C 3.0 uses DdeI and DpnII with biotin-14-dATP.
HiCuT specifies both enzymes but uses unmodified dATP in its local fill reaction
and passes the contact substrate into directed tagmentation. The graph shows one
representative blunt DpnII end with its filled GATC sequence. The actual joined
genomic fragments, cleavage sites and loaded adapter structures remain open.
[In situ Hi-C](https://doi.org/10.1016/j.cell.2014.11.021) ·
[Hi-C 3.0](https://doi.org/10.1002/cpz1.198)

## Period pAG–Tn5 adapter reference

The supplier's 20× CUTANA pAG–Tn5 data sheet for catalog 15-1117, lot 20142001-C1, names the two adapter orders and the 5′-phosphorylated reverse oligo. The private model pairs each long strand to its shared reverse partner as a conditional vendor-lot view. The studied reagent matches the named product family and stock concentration. The defining Methods give neither a catalog number nor a lot, so the exact study stock, retained adapter occupancy and occupied PCR geometry remain unresolved. The Qubit and qPCR allocations are now typed as QC material. Source inventory coverage is still required for publication. [Period EpiCypher data sheet](https://d1lqgfmy9cwjff.cloudfront.net/bio/pdf/admin/ep_15-1117_datasheet.pdf)

The study calls the cleanup “ChIP DNA Clean & Concentrator” and specifies
catalogue number D5210. Zymo's D5210 Zymo-Spin ChIP Kit manual section 5 and
its separate Clean & Concentrator guide both describe spin-column binding,
washing and elution. The graph follows the D5210 purification subsection for
the column workup and uses the study's 21 µL eluate. The number of study
elution passes remains open.
[Zymo D5209/D5210 manual](https://files.zymoresearch.com/protocols/_d5209_d5210_zymo-spin_chip_kit.pdf)
[Zymo D5201/D5205 guide](https://files.zymoresearch.com/protocols/_d5201_d5205_chip_dna_clean_concentrator_kit.pdf)

🟢 Published Library amplification Methods report Qubit fluorometry and qPCR using Illumina primers after 15 µL recovery from AMPure XP. The indexed library retained after analytical allocation proceeds to paired-end 75-base NextSeq sequencing. Exact assay primer orders, assay volumes and loading allocation remain open.

### Checkpoint 3880 source follow-up

The author’s GSE186011 series identifies GSM5628866 and GSM5628867 as the two GM12878 CTCF replicates. RunInfo links them to paired NextSeq 500 runs SRR16356490 and SRR16356489, averaging 149 and 150 deposited bases per spot. These metadata corroborate the paper’s paired acquisition and leave primer and index geometry open. [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186011) [Official RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=GSE186011)

## One conserved PCR mixture across the two initial holds

The defining Library amplification section adds the primers and the
CUTANA master mix once, before the two initial holds and enrichment
cycles. The graph now carries the declared primer, enzyme, nucleotide
and buffer components into the cycling stage from that same reaction.
The drawn flow makes no second physical addition and preserves the
unknown native post-fill sequence and contact geometry.
[Published HiCuT Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8979432/)

The original Methods distinguish each fixation from its glycine quench, and SDS permeabilization from its Triton quench. These are now separate operations. T4-mediated joining of filled DNA ends is represented as proximity ligation, with the exact native contacts unresolved. [Published Methods, cell fixation and in situ contact generation](https://pmc.ncbi.nlm.nih.gov/articles/PMC8979432/)


## Source-supported indexed library

🟡 The preparation names preloaded 20× CUTANA pAG–Tn5. The period data sheet
for 15-1117 lot 20142001-C1 gives the canonical S5 and S7 prefixes, the
19-base mosaic end and its 5′-phosphorylated partner. The A prefix is
`TCGTCGGCAGCGTC`. This corrects the former A-arm transcription. The
diagram follows one inferred contact-bearing molecule with one of each
arm. The two nine-base recesses are calculated from the displayed
stagger and the gap-fill product carries both ends into PCR.

Both reported S4 primers match this filled fragment at their 3′ ends
through the corresponding handle and partial mosaic-end sequence. The
universal i5 contact includes the first ten mosaic-end bases and the
indexed i7 contact includes seven. Reciprocal copying produces the
displayed P5 and P7 library ends. The compatible Read 1 and Read 2 sites
are computed on the recovered library. The depicted insert length and
contact location are illustrative. The historical Tn5 lot, actual loaded
read primers and selected i7 member and acquisition remain open.
[Published HiCuT Methods and S4 Table](https://doi.org/10.1371/journal.pgen.1010121)
[Period EpiCypher data sheet](https://d1lqgfmy9cwjff.cloudfront.net/bio/pdf/admin/ep_15-1117_datasheet.pdf)

## Analytical qPCR primers and PCR conditions (2026-12-20)

🟡 The Methods quantify the library by "qPCR against Illumina primers" (published Library
amplification, JATS line 157) without printing them. Under the 2026-12-20 standard-chemistry
rule the model draws them as the standard Illumina library-quantification primers, the 5′ parts
of the flow-cell sequences: `{{= illumina.KAPA_LIBRARY_QUANTIFICATION_PRIMERS[0] }}` (P5) and
`{{= illumina.KAPA_LIBRARY_QUANTIFICATION_PRIMERS[1] }}` (P7), with exact geometry on the
analytical aliquot of the indexed library. The Methods report no qPCR kit, assay volume or
cycling program. The PCR primer amounts, fill-in holds and cycling program are now condition
inputs rather than reaction or primer labels. The study still does not report which Table S4
i7 member each sample used.
