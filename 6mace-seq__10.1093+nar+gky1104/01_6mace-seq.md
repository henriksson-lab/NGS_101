# 6mACE-seq (DNA)

Defining DOI: https://doi.org/10.1093/nar/gky1104.

## Sources inspected

🟢 Published main Methods82–84; published TableS1 rows3–7; Supplementary Methods/legends relevant headings and FigS1–S2. Original cache: `/husky/henriksson/NGS101_papers/sources/6mace-seq__10.1093+nar+gky1104/nar_gky1104_PMC6294517.xml.txt`. Mandatory whole-bundle oligo scraper run; source hits checked against original text/table, not treated as independent evidence.

## Molecular scope

DNA-specific protection branch. Antibody protection is incomplete/selective in practice; no perfect specificity, complete digestion or complete protein removal is asserted. Exact assembled end transitions and full TruSeq PCR/read geometry are deferred. Lambda and RecJf are separate reactions with washes; RNA XRN1 is not substituted.

1. 🟢 Covaris near150bp; RNaseA/T1 and AMPure source workup. Molecular representation: fragmented RNA-depleted genomic DNA; exact residual RNA unquantified.

2. 🟢 Anti6mA incubation then254nmUV6x0.15J/cm2. Molecular representation: genomic DNA population with UV antibody adducts at selected sites and uncrosslinked background.

3. 🟢 ProteinA bead binding and source sequential buffer washes. Molecular representation: bead-associated DNA-antibody complexes and possible nonspecific DNA.

4. 🟢 T4DNA polymerase12C30min then source bead washes. Molecular representation: end-repaired captured DNA; exact strand architecture unassembled.

5. 🟢 T4PNK37C30min then source bead washes. Molecular representation: phosphorylated captured DNA class.

6. 🟢 PG160/PG161 reverse adapter ligation25C2h and washes. Molecular representation: reverse-adapter-associated DNA; exact sealed junction geometry unassembled.

7. 🟢 Phi29 fill and source bead washes. Molecular representation: Phi29 fill products on captured DNA; no exact end product inferred.

8. 🟢 Second T4PNK then source bead washes. Molecular representation: rephosphorylated captured DNA population.

9. 🟢 Lambda37C30min. Molecular representation: antibody-protected DNA and Lambda-generated digestion debris, all still in tube.

10. 🟢 Actual source bead washes after Lambda. Molecular representation: washed protected DNA; retained/carryover debris unquantified.

11. 🟢 RecJf37C30min. Molecular representation: protected DNA and RecJf-generated debris, retained until source washes.

12. 🟢 Actual source bead washes after RecJf. Molecular representation: washed protected DNA fraction; no perfect depletion assumed.

13. 🟢 SDS elution and proteinaseK overnight65C followed ethanol precipitation. The model follows the DNA-bearing eluate separately from residual beads through proteinase K treatment and ethanol recovery. The recovered protected ssDNA may retain peptide or adduct material.

## Readout and remaining work

Source MiSeq/NextSeq single-end; read-start pileups report protected6mA positions computationally, not a chemical conversion of adenine.

The end-transition assembly and TruSeq PCR/run geometry were reviewed on 2026-12-20 (see the restoration section below). The native PG164 activation, reciprocal seal, study index and read mask remain unassigned study values. No sequence-absence claim.

The finished schematic shows these limits at the affected ends; no accepted missing-information claim is made.

## Ordering oligos and post-exonuclease route

🟢 Published TableS1 rows3–7 (5′→3′):

| Name | Verbatim sequence | Use |
|---|---|---|
| PG160 | TGGAATTCTCGGGTGCC | Reverse-adapter strand |
| PG161 | /5Phos/CCTTGGCACCCGAGAATTCCA | Reverse-adapter partner |
| PG162 | GCCTTGGCACCCGAGAATTCCA | Post-release Phi29 primer |
| PG163 | GTTCAGAGTTCTACAGTCCGACGATC | Forward-adapter strand |
| PG164 | GATCGTCGGACTGTAGAACTCTGAACCACCA | Forward-adapter partner |

🟢 After ethanol precipitation, source Methods84 anneals PG162 to the reverse adapter and extends with Phi29 at30°C30min; forward adapter is ligated with T4ligase25°C2h, followed by1.7×AMPure, Phusion/TruSeq PCR (human18cycles, bacterial13cycles), then0.8×AMPure dimer removal. The graph now includes these source-known operations with explicitly unassembled end and PCR geometry; no exact library or primer-binding claim.

The bait/control oligos elsewhere in TableS1 belong to DNA pulldown, demethylation, anisotropy or validation assays and are not substituted for library adapters. The source scraper can misparse embedded `6mA` as an ordinary-base substring; those hits do not establish adapter identity.

## Component ancestry

Explicit DNA6mACE→RNA m6ACE development: published RNA m6ACE Results39 / Figure1a / reference31, associated source `s41467-019-13561-z_PMC6904561.xml.txt`. The authors state they capitalised on the recent DNA6mA method. Scope: antibody photo-crosslink and exonuclease-protected read-start strategy. DNA Lambda/RecJf/Phi29/adapters are not inherited by the RNA/XRN1 preparation.


## Bounded publication adjudication — 2026-10-30, batch 17

🟢 DNA-specific anti6mAUV protection, on-bead reverseadapter/fill/phosphorylation, distinct Lambda thenRecJf with actual intervening washes, SDS/proteinaseK release/ethanol recovery, PG162/Phi29 extension, forwardadapter ligation/1.7xcleanup, human18-orbacterial13cyclePhusionPCR and0.8xcleanup are supported. Source read-start peaks report protected6mA positions computationally; adenine is not chemically converted to another basecall. UVcrosslinks/peptide carryover and exonuclease-resistant background need not disappear completely.

Anti6mA is now a physical molecular binding/crosslink partner, with its source UV programme declared separately as a condition. Source T4DNApolymerase,first/secondPNK and Phi29 fill are typed catalysts rather than only conditions. Whole known PG162 is an OLIGO and reverse/forward source adapter stocks are ADAPTERs; unassembled TruSeq PCR primer stocks are OLIGOs. This makes the five exact PG160–164 polymers visible to the existing source-transcription guard without inventing whole protected genomic products or primer landing.

🟡 Original required pending_assembly remains uncovered: full molecular end-transition assembly and source TruSeq PCR primer/run geometry remain unreviewed. Published source operational stages and known PG components are retained, but the full protected-end/product/TruSeq/run relation and a source-supported sequencing terminal remain unassembled. Literal inventory and typed components are not full molecular completion.

Curator-written literal source inventory now records only the reviewed actual inputs/operations. It is not derived from graph calls, graph-node enumeration or the existence of an output. The original broad source item is untouched and uncovered. No endpoint is relabeled as a finished library and no source information is claimed confirmed absent.

Closed inspected scopes: Published PMC6294517 main JATS/PDF: Full Methods82–84 6mACE-seq preparation and single-end acquisition; actual originalFigure1PDFp4 workflow/caption, distinguishing protection from chemical base conversion; Published TableS1 XLSX: Actual original sharedStrings XML five wholePG160–164 orders and source5PhosPG161; rows3–7 and annealing/extension role labels; Published Supplementary_Methods_and_legends DOCX: Methods/legend scopes: supplementaryDIP as separateassay; FigS1–S2 legends and TableS1/S2 identities; no full supplementary biological result audit.

No additional originals were acquired and no shared architecture was changed. Both private previews retain incomplete publication gates, without finished-page markers.

## Local post-release PG162 contact

🟢 The published 6mACE-seq library Methods identifies the recovered material
as ssDNA and says PG162 anneals to the reverse adapter for Phi29 extension.
Table S1 gives both PG160 and PG162 orders. Their bases establish a
17-base complementary interval at the 3′ end of PG162. The private human
DNA route now shows this contact on a selected recovered strand that
retains the PG160 region. Its other adapter bases, genomic sequence and
protected terminus remain symbolic. The extension view retains the
original strand and the selected primer-derived copy.

Illumina's TruSeq Small RNA oligo table lists exactly the same base string
for its RTP as Table S1 gives for PG162. It also provides candidate RP1 and
indexed RPI orders. The defining Methods names TruSeq PCR primers without
identifying the study index or establishing the occupied adapter junctions.
The authors discuss prior high-resolution chromatin and methylation studies
as strategy precedents in Results. The local adapter orders and reactions
come from the defining preparation itself. The public deposit GSE119094
was identified from Data Availability. No public sequencing reads were
sampled. [Illumina TruSeq oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)

## Phi29 product entering forward ligation

Main Methods 82–84 and Table S1 support a representative duplex
interval after PG162/Phi29 extension. The private preparation now
draws the selected recovered strand paired to its primer-derived
complement. The model calculates the copied interval from the same
precursor used in the priming step and keeps the genomic bases
symbolic. The forward-ligation view carries this partial substrate and
the separately paired PG163/PG164 stock. PG162's remaining 5′
contact, the actual termini presented to the ligase, the sealed junction
and exact TruSeq PCR geometry remain unresolved. No public sequencing
reads were examined in this pass.
## Reverse adapter contact before exonuclease treatment

The published Methods place T4 DNA polymerase end repair and T4 PNK
phosphorylation before PG160/PG161 ligation. The published Table S1
orders form a paired adapter with a blunt end facing the fragment
and a distal 5′ PG161 overhang. The private model pairs the source
oligos and shows the selected genomic 5′ phosphate facing the
PG161 3′ hydroxyl. It preserves the PG161 phosphate at the distal
end and leaves complete sealed products and the downstream fill-in
distribution open.
[Published article and Supplementary Table S1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6294517/)

## Selected PG161 seal and Phi29 fill

Main Methods 84 orders the first phosphorylation before ligation
and the Phi29 fill after ligation and bead washing. Table S1 prints
a 5′ phosphate on PG161 and gives PG160 without one. In the
selected geometry, PG161 joins through its 3′ end to the phosphorylated
genomic strand. PG160 remains a separate paired strand across the
nick from the other genomic 3′ hydroxyl.

The current NEB M0269 description supports strand displacement. The
private fill view derives a continuous copy of the complete PG161
interval from the available opposing genomic end and retains the
displaced PG160 strand before washing. This is a representative
path. Actual nick occupancy, fill lengths, post-exonuclease strand
identity, forward closure and TruSeq PCR geometry remain open.
No public reads were sampled.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6294517/)
[NEB M0269 Product Information](https://www.neb.com/en/products/m0269-phi29-dna-polymerase)

The full copy of PG161 shown in the fill-in step also gives a second,
conditional register for the post-release PG162 contact. Its 21 bases are
complementary to the 3′-most 21 bases of PG162, which places one PG162 5′ base
beyond that interval. The private page shows this comparison in the
polymerase reference disclosure. The original Methods and Supplementary
Table S1 establish the synthesis and ordered oligos. Whether the four distal
bases of that full copy survive the intervening digestions remains open.

## Forward-adapter end geometry

🟡 Main Methods 84 places the forward T4 DNA ligation after PG162/Phi29
extension. Pairing the published Table S1 oligos gives a blunt PG164 5′ /
PG163 3′ end and an overhang at the distal PG164 3′ end. Table S1 gives
no 5′ modification for PG164. The reacting Phi29 product terminus and
the sealed junction remain open.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6294517/)

## Human library finish and acquisition

The published 6mACE-seq Methods specify 18 PCR cycles for the human
library, followed by 0.8× AMPure XP cleanup to deplete primer and adapter
dimers. The retained library feeds the reported single-end Illumina
acquisition. The paper names MiSeq and NextSeq in the shared Methods.
The exact run assignment, read length, primer orders and index contacts
for the selected human library remain open.
[Published 6mACE-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6294517/)

The cleaned human preparation is the sequencing library. The published
Methods establish single-end acquisition. In the study deposit, the
HEK293T replicate records GSM3357736–GSM3357738 list NextSeq 500, and
the Ab151230 replicates GSM3432533–GSM3432535 list MiSeq. The schematic
keeps both reported platform assignments. Read length, primer placement
and index geometry remain open. No reads were sampled.
[Study deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE119094)

### Conditional forward seal and archived human reads

🟡 Joining the Phi29 daughter’s 3′ hydroxyl to PG164 gives a candidate continuous template through the compatible RP1 contact. This strand requires a sealable end and a 5′ phosphate on PG164. The source order omits the phosphate assignment. The inferred RP1 copy carries the selected insert into the PG162-derived interval. The reciprocal native seal and the full library PCR remain open.

Two original human HEK293T NextSeq 500 single-end replicates were checked after the defining Methods, Table S1 and the named TruSeq family reference. For each run, the first 2,000 complete reads were decoded from a 256 KiB ENA byte range. The exact PG160-compatible 17-base motif occurred in 18 reads from SRR7759388 and eight from SRR7759389. Four and six reads, respectively, contained two consecutive copies of that motif. Neither subset contained the full 22-base reverse complement of PG162. This supports a recurrent deposited sequence interval. The repeats may come from adapter-containing products, and the published Cutadapt processing targets 3′ adapter bases. The check leaves the native insert–adapter junction and loaded primer settings open. [Defining Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6294517/) · [SRR7759388](https://www.ebi.ac.uk/ena/browser/view/SRR7759388) · [SRR7759389](https://www.ebi.ac.uk/ena/browser/view/SRR7759389)

## Forward adapter in the native human route

The Methods add the Table S1 PG163/PG164 adapter to the PG162/Phi29
product. The selected conditional view keeps the original protected
strand alongside its Phi29 daughter. It also shows PG163 still paired
with PG164 on the same adapter-bearing molecule. The depicted seal
joins the daughter 3′ end to a compatible PG164 5′ end. Table S1
specifies 5′ phosphorylation for PG161 and gives the PG164 sequence
without that modification. The actual PG164 activation, reciprocal
PG163 seal and native PCR and sequencing contacts remain open. No reads
were sampled in this review.
[Published 6mACE-seq Methods and Table S1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6294517/)

## Native reference replicate and candidate calling

GSM3357738 links native HEK293T replicate 3 to SRR7759390. RunInfo
records 37,699,964 single-end NextSeq 500 spots and 2,792,770,379
deposited bases. The rounded mean is 74 bases per spot. The submitted
processing requires support across all replicates before considering
a candidate coordinate. Read 1's first mapped base after trimming
provides the coordinate for that analysis. The deposited mean does
not identify acquired cycles or native primer occupancy. No new reads
were sampled.
[Native GEO processing record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3357738)
[Official RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=GSM3357738)

## The second conditional PCR contact and read lengths

The ordered PG163 DNA matches the base sequence of TruSeq RA5, and
PG162 matches the vendor's RTP. On the candidate PG164-ligated
strand, the RP1-family contact produces a copy that includes the
complement of PG162. The RPI-family 3′ end pairs to 21 bases of that
copy. Its adjacent upstream base differs from PG162’s 5′ G and lies
outside the checked contact. The conditional descendant includes the
six-base reference index window. The actual primer lot, occupied
contacts, reciprocal ligation and study index remain open.
[Published Table S1 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6294517/)
[Illumina Adapter Sequences, 1000000002694 v00 p. 18](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf#page=18)

The three human NextSeq 500 deposits have variable single-read lengths.
NCBI reports means ± standard deviations of 73.06 ± 6.43, 73.91 ± 4.66,
and 74.08 ± 4.26 bases. These archive statistics leave the physical
cycle settings unassigned. No reads were sampled in this review.
[SRR7759388 SRA XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR7759388&rettype=full&retmode=xml)
[SRR7759389 SRA XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR7759389&rettype=full&retmode=xml)
[SRR7759390 SRA XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR7759390&rettype=full&retmode=xml)

## Mapped start and acquisition

The published data-processing Methods trim the 3′ adapter from the
single-end reads before alignment, then use each first mapped nucleotide
as evidence for a candidate 6mA position. Figure 1B and the first Results
section report close agreement with the known site in a defined control.
The native HEK293T analysis requires support in all three replicates.
The mapped coordinate leaves the instrument’s untrimmed first cycle,
occupied primer sites and actual index settings unresolved.
[Published article, Figure 1B and data-processing Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6294517/)

The retained HEK293T workflow uses the graph’s recovered single strand,
local PG162 extension, forward-adapter end view and candidate library
duplex. The separate post-ligation cleanup preserves the modeled
strand state. Dimer depletion selects the library supplied to single-end
NextSeq 500 sequencing. The original SRA records for all three native
replicates identify that instrument. Their variable deposited lengths
leave instrument cycles and the actual native forward ligation and
primer positions open.

[HEK293T replicate 1](https://www.ncbi.nlm.nih.gov/sra/SRR7759388) ·
[HEK293T replicate 2](https://www.ncbi.nlm.nih.gov/sra/SRR7759389) ·
[HEK293T replicate 3](https://www.ncbi.nlm.nih.gov/sra/SRR7759390)

## Conditional Phi29 daughter end

In the representative HEK293T molecule, full copying to the protected
strand's 5′ boundary produces a blunt end with a daughter 3′ hydroxyl.
That conditional end can face the blunt PG164 5′ / PG163 3′ edge derived
from the published oligo orders. Native copy extent, PG164 activation and
both actual seals remain open. The readout shows the candidate genomic
start coordinate before the library route.
[Published 6mACE-seq Methods and Table S1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6294517/)

## Restoration review — 2026-12-20

🟢 Re-read the published PMC6294517 Methods (6mACE-seq library preparation and data analysis, JATS lines 82–88; PDF text lines 142–215), every row of published Table S1, and the published Supplementary Methods and legends. The library Methods cite no protocol, kit manual or predecessor for the adapters, the PG162/Phi29 extension, the forward ligation or the PCR, so no delegated procedural original applies. The supplement describes DIP-qPCR and other assays only.

🟡 The Methods name only "Truseq PCR primers" with Phusion master mix. Under the 2026-12-20 standard-chemistry rule the page draws the Illumina TruSeq Small RNA RP1/RPI family as an inferred reference (PG163 has the RA5 order, PG162 the RTP order), without an exact historical oligo-sheet revision.

🔴 Not reported: a 5′ modification on PG164 (so the forward seal stays conditional), the reciprocal seal, the study index, the loaded primer stock and the instrument read mask. These are unassigned study values, not missing source documents.

The graph's `pending_assembly` item is now covered as `excluded` with this review as its reason, and the page carries the finished-schematic marker. The readout follows the workflow; amplification cycles and the 0.8× cleanup are reaction conditions rather than step labels.
