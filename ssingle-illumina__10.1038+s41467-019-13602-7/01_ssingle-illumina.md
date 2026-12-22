# SSiNGLe (Illumina)

Defining DOI: https://doi.org/10.1038/s41467-019-13602-7

Cao et al. (2019), Novel approach reveals genomic landscapes of single-strand DNA breaks with nucleotide resolution in human cells.

## Sources inspected

🟢 Published PMC6925131 main, principle77, Illumina rationale93, common preparation203–215, ILM linear amplification/polyC/library preparation219–223, Illumina read interpretation229. Supplementary Information MOESM1, Note1 beginning (AsiSI validation context, not a new genomic recipe). Other supplementary datasets/figures remain uninspected. Whole-bundle primer hits were checked against main Methods; validation oligos are not substituted for library primers.

## Selected cell-line Illumina route

1. 🟢 Crosslink source K562 cells1%formaldehyde10min; the source prints1.375Mglycine5min for quench (not silently normalized to another concentration), collect/wash/lyse nuclei. Cell-line ILM samples use0.3%SDS37°C1h then1.8%Triton5min and wash; PBMC samples omit that step and remain a separate input branch. Optional Nt.BbvCI/SAP/AsiSI validation treatments are not imposed on native-break samples.
2. 🟢 MNase/RNAIf digestion on ice30min produces a150–500bp preparation. Crucially, MNase fragment ends are3′-phosphate and cannot seed the intended TdT labeling. Accessible native3′OH ends are the eligible class; DSB/repair intermediates are not magically excluded by an SSB label.
3. 🟢 EDTA/SDS stop, ProteinaseK55°C45min then65°C45min, KCl/isopropanol precipitation, ethanol wash and VAHTS cleanup. Reaction products remain until physical workup.
4. 🟢 Denature95°C5min, ice, TdT/dATP37°C30min, then ddNTP37°C30min and70°C10min. PolyA lengths are unassigned. Blocking caps existing accessible3′ ends after tailing; the model does not assume quantitative labeling/blocking. MNase3′P ends remain chemically distinct.
5. 🟢 Clean up; linearly amplify ten cycles with Taq and a chimeric dT50-rT3 primer. The final three residues are ribothymidines, retained as source RNA chemistry, not silently replaced by DNA thymidine or RNA uridine. Free primer's3′rT end is source-described as preventing TdT tailing; an extended product has a newly synthesized DNA3′OH and can receive the next tail.
6. 🟢 Clean up, denature, TdT/dCTP37°C30min, then ddCTP37°C30min and70°C10min. Original ddN-blocked genomic strands and residual free RNA-ended primers remain distinct physical species, not all converted into polyC products.
7. 🟢 PCR with source P5G10/P7T12, the published initial two-cycle annealing program and30further cycles, followed by VAHTS cleanup; paired-end150bp Illumina. Exact complete product/run-primer topology remains unassembled.

Source P5G10: AATGATACGGCGACCACCGAGAtctACACTCTTTCCCTACACGACGCTCTTCCGATCTGGGGGGGGGGHN. Source P7T12: CAAGCAGAAGACGGCATACGAGATcgtgatGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTTTTTTTTTTTTTVN. Source case is retained in this note. HN/VN are degenerate primer-anchor positions; no UMI function is assigned. Index meaning/boundaries are not inferred from lowercase typography alone.

## Readout and boundaries

🟢 The ILM filter expects Read1 startingG10 and Read2 startingT12; the SSB call is the first base after Read2'sT12. Internal-priming, mapping and untailed-control filtering occur after sequencing. The Helicos-specific fill-and-lock one-base correction belongs to SMS, not this Illumina branch. Free3′OH capture is not an exclusive biochemical classifier of all SSB origins.

🟡 Private partial states preserve MNase3′P ends, native3′OH/polyA/ddN history, chimeric linear products and polyC history. Exact primer/template assemblies, RNA/DNA copying details, tail-length distributions and run/index geometry remain deferred; source-positive whole primer sequences are not proof of every molecular transition. Source-associated Helicos preparation/readout is not imported. No finished marker or completed missing-information review is claimed.

## Bounded material corrections; mixed-sugar assembly hold retained

The closed-source implementation adds the actual fragmented-DNA analytical
allocation, 100 ng tailing input and untransferred stock. Source 16.2 µl and
15.2 µl eluates are retained as entire downstream transfers, and the final
20 µl library eluate has distinct Qubit analytical, loading and stock fates.
Fresh dATP/dCTP/ddNTP additions and linear/PCR nucleotide/buffer components
remain physical inputs. The A-tail TdT is carried into the following ddNTP
cap, and the C-tail TdT into the ddCTP cap; neither cap adds an invented fresh
enzyme dose.

The free primer now explicitly preserves 53 thymine nucleotides with separate
sugar tracts: fifty 2′-deoxyriboses followed by three riboses. The terminal
residues are ribothymidines, not RNA U or ordinary DNA T. Its RNA-ended 3′OH
is not chemically erased merely because the source describes free-primer
resistance to TdT. A narrow quantified-source-format exception covers the
prose `oligo-d(T)50-r(T)3`; local checks verify the physical backbone and sugar
tracts rather than flattening the primer to DNA to satisfy the source matcher.

Ten focused checks, private build, source guard and pairing pass. The original
`remaining_source_and_assembly` item remains unchanged and unmet. In particular,
the actual million-nucleus aliquot array and parallel no-MNase HMW preparation,
remaining SI scope and full mixed-sugar copying/tail/anchored-primer/read
assembly are not completed by these contained corrections. Unknown genomic
sequence alone is not the blocker. An opaque final product cannot cover that
actual molecular/source obligation; no completion marker or promotion is added.
No new originals or accepted absence claim follow from this bounded attempt.

## Bounded preparation and endpoint review — 2026-12-03

Published common Methods 205–211 and Figure 2a distinguish the preparation of
million-nucleus aliquots before SDS treatment and MNase digestion from the
parallel no-MNase isolation used to check high-molecular-weight DNA. The graph
now shows one representative aliquot before each treatment, preserves
unmodeled siblings and gives the parallel DNA prep its own QC terminal. The
paper does not specify the aliquot count or pooling policy for the selected
library, so the model leaves those open. The figure's no-MNase comparison
supports the QC assignment. [Published original](https://www.nature.com/articles/s41467-019-13602-7)

Published Methods 223 support a paired-end 150 bp sequencing terminal. This
labels the actual handoff while leaving run-primer and index geometry
unresolved. Supplementary Note 1 and Supplementary Figure 1 describe
nuclease validation of mapping specificity. Their assay oligos are outside
this native-break route. The remaining SI scope plus the mixed-sugar
copying, anchored PCR and complete run geometry still block publication.
No public reads were sampled.

## Local anchored PCR contact — 2026-12-04

Published Figure 1 places the G tract of P5G10 against the copied strand's
polyC tail after TdT extension. The Library construction Methods give the
full P5G10 order, including its 3′ HN anchor. The private page now computes
the local G:C duplex using the published primer tract. The illustration
does not assign a total tail length, the HN or ddC position relative to the
annealed interval, or the exact library product. The PCR graph retains the
capped, single-stranded input and its unresolved geometry. The separately
delegated Helicos procedure belongs to the SMS branch.
[Published Figure 1 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6925131/)

## Conditional second PCR contact

The published Illumina workflow places the chimeric primer at the 5′ end
of the polyC-tailed strand. If a P5G10-initiated PCR copy spans the
deoxythymidine block, that copy contains a polyA interval complementary
to the fixed P7T12 tract. The private page now checks this local match.
This geometry requires copying across the prior strand. The contact view
leaves the mixed-sugar transition, VN anchor register and native
full-length PCR assembly open. No reads were sampled.

## Local chimeric primer contact before linear extension

The published principle and Illumina library preparation Methods describe
linear copying from the polyA-tailed genomic substrate using the
d(T)50-r(T)3 primer. The private page now computes a local pairing view
for the three terminal ribothymidines against a DNA polyA window, with
the primer 3′ hydroxyl identified. This view leaves the full primer
register, total tail length and terminal cap position open.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC6925131/)

### Illumina readout of the retained library

🟢 The published Illumina Methods describe paired-end 150-base sequencing of the cleaned, Qubit-assessed library. The analysis retains raw pairs whose Read 1 starts with ten G bases and whose Read 2 starts with twelve T bases, subject to quality and alignment filters. The first base after the twelve T bases in retained Read 2 defines the single-strand break coordinate.

🟡 The stock and loading allocations retain the source-limited library view. These read-relative filters establish landmarks in selected reads. Exact physical priming sites, index acquisition and full native PCR product assembly remain open.

### Library assay and deposit evidence

The published Library construction Methods put the Qubit 3.0 dsDNA
HS assay after final bead recovery. The graph now shows the dye
assay on its analytical fraction and retains the rest of the library
for loading. The official GEO record GSM4126144 identifies one
K562 SSiNGLe-ILM sample as HiSeq X Ten and links it to SRA experiment
SRX7011527. Its computational handling confirms the G10 and T12
retention filters. The sample is an example of the selected library
method. Its SRA run SRR10298718 records paired reads with an average
of 278 bases per spot. The Methods report 150 bases per acquired mate.
The metadata does not resolve the difference or identify the loaded
primer contacts. No reads were sampled.
[Defining article, SSiNGLe-ILM library construction](https://pmc.ncbi.nlm.nih.gov/articles/PMC6925131/) ·
[Official GEO sample GSM4126144](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4126144)

[NCBI run metadata](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX7011527)

### DNA pellet recovery before tailing

The published MNase fragmentation and DNA purification Methods specify
KCl/isopropanol precipitation, pellet recovery and cold ethanol wash,
vacuum drying, dissolution in water, and VAHTS DNA Clean Bead cleanup.
The fragmented-DNA and parallel no-MNase QC paths now retain their own
pellet and dissolved DNA through those operations. The two-volume bead
proportion is explicit here and at each subsequent Illumina library
cleanup. The study-specific PCR assembly and acquisition remain open.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6925131/)

🟢 Published Methods report sequencing outsourced to Novogene after VAHTS cleanup and Qubit concentration measurement. The schematic follows the retained library into that provider handoff. The source does not establish a separate loading aliquot, loading volume or retained remainder.

The final Illumina library Methods (PMC6925131, “Library construction”) specify Qubit 3.0 with dsDNA HS before transfer to Novogene. The graph distinguishes the Qubit tube’s assayed DNA and dye from the recorded concentration, with both separate from the retained sequencing stock.

The model depicts the known terminal base of each representative TdT-generated tract next to its eventual cap. The rest of each tail stays symbolic. The actual length, retained subpopulations and full primer landing remain open.

### Checkpoint 4000 source follow-up

The published library Methods distinguish the initial denaturation, two initiation cycles with different annealing temperatures, and the following 30 bulk cycles. The graph supplies their program separately from the Tiangen Taq enzyme and keeps one PCR with both anchored primers. Exact first-cycle template ends and native primer occupancy remain open. [Published Methods, Library construction](https://pmc.ncbi.nlm.nih.gov/articles/PMC6925131/)

The regional bulk-PCR output retains the reported P5G10 and P7T12 primer ends from the two modeled initiation states as separate views, with the remaining retained populations shown independently. The native paired product geometry and applied run primer and trimming details remain open. See defining Methods, “Preparation of SSiNGLe-Illumina libraries,” PMC6925131, and Figure 1.

The full canonical TruSeq Read 1 and Read 2 primers match complementary regional copies of the reported primer-derived ends and place G10 and T12 immediately downstream. The computation checks compatibility against the submitted graph’s regional material. The actual Novogene primers, native duplex and deposited-file processing remain open. [Illumina sequencing primer table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsMultiplexOligo.htm).

The linear reaction has an initial 94 °C denaturation before the ten extension cycles. The same primer and enzyme remain in the tube. Capped molecules now show a separate terminal ddN after the poly(A) tract and a terminal ddC after the poly(C) tract. The selected ddN identity and native anchor occupancy remain open. See published Methods, tagging with TdT, linear amplification and poly(C) tailing, PMC6925131 lines 213, 219 and 221.

The open route follows one selected K562 end into the recovered library. The
tailed states show local poly(A) and poly(C) windows that support the contacts
sketched in Figure 1. Both total tail lengths remain open. The recovered duplex
reference pairs the fixed P5G10 end with the modeled second copy. The HN and VN
registers and full native duplex remain unresolved. The readout shows the
published 150-base plan alongside the two fixed deposited lengths, 140 and 138
bases, recorded for the HiSeq X Ten run from the K562 imatinib replicate. The
earlier bounded sample independently found those lengths. [Published Figure 1 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6925131/) · [Selected archive](https://www.ncbi.nlm.nih.gov/sra/SRR10298718)

## Anchor-compatible boundaries and read clipping

The P5G10 primer carries HN at its 3′ end. In the illustrated junction
class, that anchor pairs to a complementary ND interval immediately
before the C tract. The later P7T12 primer carries VN, which pairs to
NB immediately before the copied dA tract in the same kind of
boundary view. These IUPAC letters describe allowed bases. The
selected template sequences, occupied registers and complete
duplex remain open.
[Published article, Fig. 1 and Library construction Methods](https://doi.org/10.1038/s41467-019-13602-7)

The authors' released paired filter takes both flags as arguments.
For the published 10-G and 12-T flags, the filter also requires a
non-G and non-T base respectively immediately afterward. It removes
the flags from retained reads before alignment. Clipping those lengths
from 150-base input mates would yield 140 and 138 bases. The example
wrapper omits the flag arguments, and the archive's submitted-file
processing remains open. Previously observed prefix counts refer to
individual sampled mates.
[Paired-read filter](https://github.com/huifencao/DB-Nature_Communications-2019/blob/master/1_filter_paired.flags.pl)
[Example wrapper](https://github.com/huifencao/DB-Nature_Communications-2019/blob/master/Filtering_extract_SSB.sh)

## Source review and publication readiness (2026-12-20)

🟢 The remaining Supplementary Information was checked for library chemistry.
MOESM1 contains Supplementary Note 1 (AsiSI validation), overlap analyses,
Supplementary Figures 1–4 and Supplementary Tables 1–5; MOESM2–MOESM20 are
Supplementary Data 1–19 (read and break summaries, overlaps, GO enrichment);
MOESM21 is the reporting summary. None adds a library reagent, oligo or run
setting. The SSiNGLe-ILM Methods (linear amplification, polyC tailing,
library construction) cite no further procedural source.

🟡 Native copying geometry: the published P5G10 and P7T12 orders and the
d(T)50-r(T)3 primer are modelled. The terminal rT contact, the G10:polyC
contact and the conditional T12:polyA contact on a P5G10-initiated copy are
labelled local inferences. Tail lengths, cap positions, the HN/VN register
and the full reciprocal product stay open on the page.

🟡 Run configuration: the model follows the published paired-end 150-base
run. The SRA XML for SRR10298718 stores fixed 140- and 138-base mates, and
the author pipeline starts from provider `clean.fq` files, so the deposited
files were processed before submission. That leaves the processing stage
open but does not change the Read 1 G10 or Read 2 T12 assignments. It is a
limitation of the deposit rather than a published discrepancy.

Both source items are covered and the graph is publishable. No reads were
sampled in this pass.
