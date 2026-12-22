# MALBAC-DT — research notes

Authority (published version first): Chapman, Lee, Cai, Ma, Li, Sun, Xie, "Correlated gene
modules uncovered by high-precision single-cell transcriptomics", *PNAS* 119, e2206938119
(2022), [10.1073/pnas.2206938119](https://doi.org/10.1073/pnas.2206938119),
[PMC9907105](https://pmc.ncbi.nlm.nih.gov/articles/PMC9907105/). The directory is named for
the superseded preprint (Chapman, Lee *et al.*, bioRxiv
[10.1101/2019.12.31.892190](https://doi.org/10.1101/2019.12.31.892190), v1 posted 2 Jan 2020);
an earlier version of these notes misattributed it to "Chen *et al.*".

## Sources read (2026-10-17 bounded pass)

- PNAS JATS (PMC Cloud) Materials and Methods "MALBAC-DT Protocol" (`.xml.txt` lines 195–247),
  "Automated MALBAC-DT Protocol" (lines 249–251), "Sequence Processing" (lines 257–259); Results
  "Development of MALBAC-DT" (lines 115–121); Fig. 1D legend (line 109).
- PNAS SI Appendix (`supp_pnas.2206938119.sapp.pdf.txt`): Figs S1–S10 and Tables S1–S3 only
  (performance and module tables, lines 165–276); no methods or oligo table.
- Preprint v1 Methods (lines 697–871) only to confirm supersession. The preprint says Ix-Tru2
  replaces the Nextera **S5XX** primer; the published text says **S7XX**. This is an ordinary
  revision change and the published value is used.
- `tools/scrape_primers.py` over the whole bundle: 0 sequences.

## Evidence

- 🟢 Cells are sorted into 3 µL lysis buffer (SSIV buffer, ICA-630, betaine, SUPERase In,
  0.2 µL 50 µM RT-An primer, dNTP); 72 °C 3 min, then SuperScript IV RT at 55 °C 10 min.
- 🟢 Fig. 1D: the RT primer is poly-T with a cell-specific barcode and UMI. Sequence
  Processing: UMIs follow the (HBDV)<sub>5</sub> RT-An pattern (20 nt); consensus UMIs must
  differ from the (VDBH)<sub>5</sub> RT-Bn pattern at ≥3 bases.
- 🟢 Excess RT primers are degraded with Exo I (37 °C 30 min, 80 °C 20 min); the Exo mix also
  contains 0.2 µL 50 µM RT-Bn. 🔴 RT-Bn's molecular role is not stated.
- 🟢 Amplification: GAT-7N + GAT-COM, Deep Vent (exo-) in ThermoPol; 10 MALBAC looping cycles
  (4→65 °C ramp, 95 °C, 58 °C), then PCR steps 12–16 written "Goto 13 17×"; then Tru2-Gn-RT and
  five more cycles of steps 12–15.
- 🟢 Original plate: 8 row RT3-An primers and 12 column Tru2-Gn-RT primers (inner/outer
  barcodes demultiplexed per cell). Automated plate (K562): 96 well-specific RT3-An and one
  Tru2-G-RT; 15 amplification cycles + 5.
- 🟢 1 µL per well is pooled and purified with 0.8× AMPure; the Nextera kit tagments, and Ix-Tru2
  primers replace the Nextera S7XX primer to select the barcoded 3′ ends. The automated
  plate used Vazyme TruePrep and NovaSeq 2 × 150 bp with a custom Read 2 primer.
- 🔴 Exact native RT-An, RT-Bn, GAT-7N, GAT-COM, Tru2-Gn-RT and Ix-Tru2 strands remain unassigned in this model; the linked automated-protocol identity is unresolved. No complete absence claim is accepted.

## Model (derived)

- 🟡 Source-named native Nextera/S5XX plus Ix-Tru2 regions define the original route; a full canonicalP5/i5/S5/ME shell is not assigned. AutomatedTruePrep/customRead2 remains distinct. Transcript and identifier read roles are interpreted with physical primer sites unassigned.
- 🟡 Displayed internal identifier/handle region order remains inferred. No physical P7 end, fixed index width or exact native primer sequence is assigned from primer names alone.

## Open questions

- Oligo sequences and barcode lengths; the cited automated protocol (reference 33 in the
  Methods resolves to an unrelated p53 paper in the reference list).
- Whether "Goto 13 17×" means 17 or 18 PCR cycles; read lengths of the original-plate run.

## Protocol boundary

MALBAC-DT applies MALBAC-style amplification to digital transcriptomics and is separate from
the MALBAC single-cell DNA protocol.

## Native graph migration (2026-10-18, batch04)

Inspected two published originals: PMC9907105 JATS originalMALBAC-DT Methods195–247,
automated249–251, SequenceProcessing257–259 and earlierFig1D/Results109–121; original
SI Appendix contents/FigsS1–S10/TablesS1–S3 headings/performance tables165–276.
Mandatory bundle scraper returned zerohits, which does not establish publication-wide
absence. Superseded preprint was not re-read or used. Linked automated-protocol
reference33 identity remains unresolved; the original cited protocol stays deferred.

The local graph separates originalU2OS/HEK293T Nextera/S5XX+Ix-Tru2 from automatedK562
TruePrep/customRead2. Originalenzyme/primer identities are not copied into unnamed
automatedRT/Exomix/PCRmastermix formulations. Original10loopingcycles precede a distinct
PCR phase (printedGoto13 seventeen times); actual looping-cycle/sscDNA populations
enter PCR, followed by source5cycle Tru2 completion. Automated15+5cycles remain separate.
RNA templates, cDNA and primer/hydrolysis/nontarget populations remain distinct and
carry through Tn5; finalPCR exposes unresolved carried-species fates. Nonamplification
and computational UMI/barcode filters do not physically discard molecules.

Source-known inner/outer barcode and consensusUMI feature identities persist through
intermediate populations. Their displayed region order is inferred, not established
from primer names. The20nt length derives from the reported consensus(HBDV)5pattern;
that does not establish the physicalRTprimer sequence/orientation. Native kit ends,
index widths/P7 shell and physicalRead1/Read2 sites remain unassigned. Automated2×150
is positive; originalreadmask and both index acquisitions are unassigned. Original
0.8×pooling is not silently assigned to the automatedsummary; its recovery is bounded.
No prior broad missing-oligo statement is promoted to confirmedabsence.


## Original plate RT window

The original U2OS/HEK293T route now shows the poly-T RT-An primer paired to a local
poly(A) window on the transcript and preserves the primer-derived dT region on
first-strand cDNA after excess-primer digestion. Figure 1D and the published
original-plate Methods establish the priming region and identifier roles. The
diagram leaves the actual tract length and the native order of the identifier
regions open. [Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC9907105/)

Chapman's dissertation, Fig. 5.7 and section 5.3.1, describes a historical
MALBAC-DT implementation with six-base cell identifiers and an RT-Bn
mispriming control. Its reported three final cycles differ from the
published original-plate five cycles. The model uses the published procedure
and leaves study-specific oligo assignments open. [Author dissertation](http://nrs.harvard.edu/urn-3:HUL.InstRepos:42015177)

## Original-plate pooling before Nextera

The published original-plate Methods specify combining 1 µL from each well
and purifying the combined material with 0.8× AMPure before Nextera
tagmentation. The graph follows one representative well aliquot and the
other original-plate contributions into the same pool. It carries the
recovered fraction into tagmentation and tracks the untransferred well
stock and bead workup fractions separately. The automated K562 route
uses a distinct TruePrep preparation. Its summary does not give the
original-plate recovery details.

## Conditional automated-plate recovery

Tan et al. describe a separate automated MALBAC-DT preparation that
shares the K562 report’s 15-cycle amplification, five further
Tru2-G-RT cycles, TruePrep library construction, and custom Read 2.
Their STAR Methods describe pooling well contributions, taking part
of the pool, and purifying it with 0.8× AMPure before TruePrep. The
schematic shows that sequence of physical operations as an inference
for the K562 workflow. The defining paper leaves the K562 transfer
volumes and exact workup assignment unresolved. Its reference 33
does not identify the automated methods source.
[Tan et al., STAR Methods](https://sunneyxielab.org/data/publications/2021/tan2021cell.pdf#page=22)


The original amplified plate enters −20 °C storage before withdrawal of the well contributions. The stored molecular state retains the Tru2-completed cDNA population.

In the published PNAS article, the Automated MALBAC-DT Protocol refers to reference 33 for the detailed procedure. Its bibliography identifies reference 33 as Fischer et al. (2016), DOI 10.1093/nar/gkw523, an analysis of transcription-factor target gene networks. The schematic uses the PNAS Methods’ named TruePrep route and leaves the exact vendor edition and delegated automated steps unresolved.

### Original plate mixture after Tru2 PCR

The original plate procedure adds Tru2-Gn-RT and runs five PCR cycles before
storing the plate and pooling the wells for bead purification. The completion
view now carries the previously drawn RT-An first strand as a possible
retained class alongside the Tru2-bearing products. The retained fraction and
native Tru2 contact remain open.
[Published original MALBAC-DT Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9907105/)

## Original U2OS readout and primer evidence

The published MALBAC-DT article cites Chapman’s earlier transcriptome
amplification. Its *Primer sequences* section prints GAT-7N and
GAT-COM, sharing a 27-base common handle. Their names and roles agree
with the original MALBAC-DT Methods. The schematic uses these as
inferred historical orders and follows the handle into one copied
cDNA class. The productive sites on individual molecules and the
Tru2 primer orders remain open.
[Cited Chapman 2015 original](https://doi.org/10.1371/journal.pone.0120889)

The original plate uses Nextera and retains S5XX when Ix-Tru2 takes
the place of S7XX. The period Illumina table gives the S5 transfer
strand and the S5XX primer family with an eight-base index window.
The diagram follows that compatible arm into the selected original
library with its P5 terminus. The native Ix-Tru2 end and exact sample
index stay open. The S5 model applies only to the original Nextera
route. The automated TruePrep library retains its own terminal limits.
[Illumina Adapter Sequences, October 2015, Nextera and index tables](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf)

The deposited original U2OS library 210_1 is paired-end HiSeq 2500.
Both mates are included in the depicted readout, with the compatible
Read 1 contact on S5. Individual read lengths and index acquisition
remain unassigned. The automated K562 report remains paired 150 bases
on NovaSeq with custom Read 2. No read sequences were sampled.
[Official U2OS experiment SRX15262748 and run SRR19197940](https://www.ebi.ac.uk/ena/browser/view/SRX15262748)

## Original U2OS archive checks

The PNAS original preparation specifies a Nextera kit with a local
Ix-Tru2 PCR replacement. The period Nextera DNA and Nextera XT
guides place index-PCR completion after transposase tagging. The
XT inventory identifies the S5XX i5 series supported by the printed
Illumina oligo table. The exact study kit box and the substituted
Ix-Tru2 order remain open.
[Nextera DNA v01](https://assets.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_nextera/nexteradna/nextera-dna-library-prep-reference-guide-15027987-01.pdf) ·
[Nextera XT v03](https://genome-test.med.harvard.edu/documents/libraryPrep/IlluminaNexteraXTProtocol.pdf)

The original NCBI run package identifies `SRR19197940` as U2OS 210_1
and lists an original submitted mate pair with the shared stem
`PR10_XXL_801_S1_L001`. Both stored reads have a fixed 151 bases across
240,255,475 spots. The original-file list has no separate index file or
submitted adapter or primer order. The graph follows the partial
S5-bearing product through library PCR to the matched HiSeq 2500 handoff.
It leaves the reciprocal transferred strand, gap placement and occupied
Ix-Tru2 contact open.
[NCBI original SRR19197940 package](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR19197940&rettype=full&retmode=xml)

The published analysis uses the inner and outer barcodes to assign reads
to cells. It then removes barcode, adapter and UMI sequence before
alignment. This processing is distinct from the original-file and cycle
information in the archive.
[PNAS Sequence Processing](https://pmc.ncbi.nlm.nih.gov/articles/PMC9907105/)

The first 3 MiB of each archive FASTQ mate gave 29,226 matched pairs
for U2OS 210_1 and 30,709 for 210_6. Both mates contained 151 called
bases. At Q20, five and 33 Read 1 records carried complete P7,
respectively. All five 210_1 records had adjacent `ATCACG`; 32 of
the 210_6 records had adjacent `CGATGT`. The latter 31 full technical
windows also corroborate a TruSeq-class arm before the index. None
of the P7-positive pairs has a paired poly(A)/poly(dT) tract under
the tested windows. The recurring technical intervals remain
unassigned to a productive Ix-Tru2 junction. A small number of
Read 2 records show the opposite S5 arm, and the precise occupied
Read 2 primer and original index acquisition are still unknown.

## Original U2OS Tru2-side layout

The PNAS disclosure points to the inventors' published patent application.
Its cover identifies it as WO2018222548 A1, PCT/US2018/034689. The
published paper transposes the last two digits in the abbreviated
application number. Figure 3 shows that the Tru2-bearing side already
has the Read 2 priming region, column barcode and RT3 interval before
tagmentation. The row barcode, UMI and poly(dT) tract lie farther
toward the insert. The figure puts gap repair on the tagmented side and
places the S5XX and Read 2 index primers on opposite sides in the final
PCR. This supports an inferred role-level view of the PNAS reaction
that substitutes Ix-Tru2 for S7XX. Its sample index sits beyond the
earlier Read 2 priming region on the expected P7 side. The figure's
“Index2” and “Index1” name those positions and do not assign index
acquisition to U2OS 210_1.

The original-plate diagram now shows inferred gap repair before the index
PCR. Figure 3 supports the order of those molecular stages. After PCR,
inventor Example III and the period Nextera DNA guide both recover the
library with beads. The diagram shows that recovery as inferred for the
PNAS U2OS route and carries the retained product into sequencing. The native
gap register, reagent identities, bead ratio and carryover remain open.
[WO2018222548 A1, Fig. 3 and Example III](https://patentimages.storage.googleapis.com/8e/60/7c/0f29187c52aa56/WO2018222548A1.pdf) · [Nextera DNA v01, Clean Up Libraries](https://assets.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_nextera/nexteradna/nextera-dna-library-prep-reference-guide-15027987-01.pdf)

Table 1 prints RT3 and example identifier families but provides no
complete custom Read 2 index primer order. Example IV uses HiSeq 4000,
while deposited U2OS 210_1 used HiSeq 2500. The figure and prior archive
observations support the layout comparison. The exact U2OS Ix-Tru2
order, the junction into the P7 cap, Read 2 contact, and acquisition
cycles remain open. No native index member, cycle count, repair
temperature, or size selection is transferred from the patent example.
[WO2018222548 A1, PDF pp. 25 and 53, and Examples II–IV](https://patentimages.storage.googleapis.com/8e/60/7c/0f29187c52aa56/WO2018222548A1.pdf)
[U2OS 210_1](https://www.ebi.ac.uk/ena/browser/view/SRR19197940) ·
[U2OS 210_6](https://www.ebi.ac.uk/ena/browser/view/SRR19197952)

## Library termini (ends gate)

- 🟡 Original plate: the 3′ end is drawn as the standard P7 cap (`ATCTCGTATGCCGTCTTCTGCTTG`).
  The cap is inferred from the complete P7 found in Q20 Read 1 records of both archive runs
  (above). The 5′ end is the Nextera P5 arm of the S5XX family. The productive junction between the
  Ix-Tru2 index region and the cap is still open.
- 🟡 Automated plate: the Vazyme TruePrep DNA Library Prep Kit V2 manual (TD501, Library Structure;
  stored beside the other sources as `vazyme_TD501_TruePrep_DNA_Library_Prep_Kit_V2.pdf`, with
  the TD202 index kit sheet) prints the library as P5, i5 index, `TCGTCGGCAGCGTC`, ME, insert, ME', i7 index,
  P7 cap. The drawing therefore carries the P5 arm, the S5 and ME arm and the P7 cap, inferred. The
  Tru2-side orientation relative to these caps is assumed from the original plate. The index words and the
  automated primer orders remain unassigned (the cited automated procedure, reference 33 in the PNAS
  article, is not a MALBAC-DT method).

## Carried reaction components relabelled, 2026-12-20

The two rows flagged in the 2026-12-20 unresolved-primer queue are carried
reaction mixtures, not primers or adapters that a sequence could fill. Their
labels now name the contents: RNA templates and Exonuclease I hydrolysis products of
unextended RT primers after the Exo I step, and carried excess primers, hydrolysis
products and non-target copies in the later states. Nothing separates them
before PCR, and the source does not report their amounts. No bases were added.
