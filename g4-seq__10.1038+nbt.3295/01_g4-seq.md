# G4-seq

Defining DOI: https://doi.org/10.1038/nbt.3295.

## Actually inspected originals

🟢 Published publisher title/abstract; published SI MOESM27Fig1–7/captions,MOESM28Tables1–3 and experimental-result scope. Whole-bundle mandatory primer scraper run and relevant source contexts checked; automatically fetched preprints are superseded and not used. Source investigation capped; an inaccessible original remains unresolved, not confirmed absent.

## Molecular scope

Selected original2015 DNA-sequencing interference assay; not RNA reverse transcription or2019G4-seq2. The Cambridge author manuscript provides the original Online Methods, including the genomic TruSeq kit and the reset to the original template before HP10 reprimes for the second read. Kit revision, exact native adapter/PCR geometry, and HP10 coordinates remain unassigned. Conditions change DNA conformation and sequencing observations, not the original DNA base identity.

## Readout

Source controls compare first-readNa+ with second-readNa++PDS orK+-stabilized conditions; exact full physical acquired read geometry remains unassembled.

No finished-publication marker: exact source geometry/linked-original boundaries remain uncovered.

## Source-known operation scope

🟢 Published SI MOESM27Fig1–5 describes250sequenced bases in cation comparisons, independent sequencing clusters for four controls, first-readNa+ followed by second-readNa++PDS, and mismatch/quality changes associated with suspected polymerase stalling. The first read traverses the control template; scrambled calls appear beyond its end. Under stabilizing conditions the change begins near a G4 region. This is an observed sequencing/polymerase phenomenon, not conversion of original genomicDNA into mismatched sequence. It does not establish that every G-rich strand folds or that either condition universally stalls/reads through.

The graph carries the source-known original-library/flowcell handoffs, first-condition sequencing, condition change and second-condition sequencing. Full library end preparation/adapters/PCR and exact script-controlled template/primer reset/strand geometry remain explicit opaque boundaries. It makes no conventional paired-end orientation assignment from the labelsRead1/Read2. K+ andNa++PDS are separate source condition branches, not an implicit pool.

🟢 MOESM28Tables1–3 report sequencing coverage and observed/predicted G4 result categories; they are not an inspected adapter-ordering table. Whole-bundle scraper95hits/5files include genomic G-run sequences, control-analysis strings and automatically fetched code. Those hits do not supply a source-qualified final genomic library or justify importing a canonicalIllumina adapter by resemblance. No exact oligo is used in this partial model.

## Deferred originals

Full mainMethods: https://doi.org/10.1038/nbt.3295 ; standard retrieval reports no openfulltext, publisher title/abstract only inspected. Source sequencingXMLs MOESM31/32/33 were fetched but not read within the three-original cap. They are condition/instrument-specific originals, not interchangeable script revisions. The short text conversions omit program detail, so future review must inspect their originalXML. Other result workbooks/code were fetched automatically and remain outside substantive chemistry review. No missing-information claim.

## Bounded public-page review, 2026-10-30

Rechecked the published SI MOESM27 Fig. 1 caption (text lines 1–9) and Fig. 3 caption (30–38), one existing original. Independent cation experiments and the sequential Na+/Na++PDS comparison support the model's distinction between physical DNA and observed read calls. They do not supply the full main-Methods library producer or the script-controlled template/reset/strand geometry. No model or publication-status change is justified by this pass.

The exact MOESM31/32/33 XML originals are cached but remain unread; their short text conversions are not substitutes for inspecting the program bodies. The earlier deferred main-Methods retrieval record is historical, not a fresh access test. Both original required source items remain open. No missing-information claim is accepted.

## Online Methods audit

The [Cambridge author manuscript](https://www.repository.cam.ac.uk/items/80a82db3-4923-4450-ac4a-1560854210a9)
describes genomic library preparation separately from synthetic control
preparation (pp. 12–13). It names TruSeq DNA Sample Prep for the genomic
library. The period [Illumina TruSeq DNA Sample Preparation Guide Rev C](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqdna/TruSeq_DNA_SamplePrep_Guide_15026486_C.pdf)
supports the kit-family order of shear, repair, and 3′ adenylation. The study
explicitly denatures the completed genomic library before instrument loading.
The exact kit revision, preparation variant and occupied primer sites remain open. The separate control oligos do not establish native
genomic adapter structure.

The G4-Seq Protocol (pp. 13–14) describes sequential reads of the same
immobilized template. Read 1 extends under sodium conditions. Denaturation
removes that extension strand before HP10 anneals to the original
template. Changing the conditions precedes the second extension. This
supports typed extension, strand separation and hybridization steps
without assigning a nucleotide-resolved primer landing or using a
standard paired-end template switch.

## Acquisition schedule follow-up

The defining Online Methods’ “G4-seq protocol” gives 250 bases per read
on MiSeq or 150 on HiSeq 2500 Rapid Run. Both observations are on the
original immobilized template. The renderer now reports both instrument
settings alongside the Na⁺ first read, removal of its extension strand,
and second read under the selected stabilizing condition.

The original MOESM33 XML names first-read and second-read preparation
separately, followed by the corresponding read blocks. The latter use
NumCycles for their configured imaging length. MOESM31 has separate
first-base and complete-cycle imaging entries and uses HP10 in its
turnaround block. Script labels and repeat attributes alone do not assign
a different acquisition length or show a physical primer sequence. The
protocol follows Online Methods for read lengths. No reads were sampled.
[Defining article](https://doi.org/10.1038/nbt.3295)

The original MOESM32 XML was checked directly. Its
`ClusterGeneration` / `Denaturation-Hybridization` step delivers HP10
before Read 1. Its `PETurnaround` step supplies formamide (`FDR`) and
then HP10 before Read 2. MOESM33 gives the same order in the named
first- and second-read preparation blocks and identifies `LDR` as
formamide. MOESM31 uses `HP10` in `ClusterGeneration` and places
the `HP102` channel in `PETurnaround`. The latter channel is described
as “Index Primer”, while both read definitions have `IsIndex="false"`.
The Online Methods name HP10 after the reset. These recipe fields establish the
priming handoff and inter-read denaturant. They leave the HP102 mixture
assignment, historical kit geometry, physical primer contacts and
study-specific index acquisition open.
[Published MOESM32 XML](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnbt.3295/MediaObjects/41587_2015_BFnbt3295_MOESM32_ESM.xml)

Both stabilizing-condition graphs now declare the two acquisitions as
reads of the same original template. The graph records the reviewed
priming and turnaround operations. Read lengths remain instrument
specific, and the original scripts do not resolve the exact occupied
primer sites.

## The shared MYL9 interval and deposited observations

Supplementary Table 5 includes overlapping MYL9 loci under potassium
and PDS. The common excerpt now stays on the representative human DNA
through preparation, the initial sodium read, removal of its copied
strand, and re-priming for the second observation. The sequence is
shown in the table’s orientation. The actual primer position, genomic
fragment boundaries and fold occupancy remain open. The measured
mismatches and quality differences are properties of the reported
calls. [Published Supplementary Table 5](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnbt.3295/MediaObjects/41587_2015_BFnbt3295_MOESM29_ESM.xlsx)

GSE63874 describes the HiSeq study as two sequential single-end
observations of the same original template. For Na/K sample GSM1558754,
SRR1693707 and SRR1693708 each contain two deposited 151-base reads per
spot with zero standard deviation. The same applies to the Na/PDS sample
GSM1558755, runs SRR1693709 and SRR1693710. The associated Methods give
150 cycles on HiSeq 2500 Rapid Run and 250 on MiSeq. The archive and
the Methods give these distinct lengths without explaining their
difference. No reads were sampled.
[GEO GSE63874](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63874)
[Original Na/K SRA XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX796469&rettype=full&retmode=xml)
[Original Na/PDS SRA XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX796470&rettype=full&retmode=xml)
