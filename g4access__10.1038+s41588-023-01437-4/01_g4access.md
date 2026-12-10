# G4access — selected end-prep precursor

[G4access identifies G-quadruplexes and their associations with open chromatin and imprinting control regions](https://doi.org/10.1038/s41588-023-01437-4), Esnault et al., Nature Genetics 55, 1359–1369 (published 3 July 2023).

The initial bounded pass inspected the defining published article's subscription preview/abstract and figure headings, and the original Reporting Summary `41588_2023_1437_MOESM1_ESM.pdf`, actual page 1. Its author update is 23 January 2023. The full article Methods were unavailable in that pass. The declared official main PDF URL returned HTML rather than a PDF through standard retrieval. Registration and downloaded supplements do not establish a curated preparation.

🟢 The published abstract describes antibody-independent, crosslinking-independent nuclease digestion to enrich G4-associated open-chromatin DNA for sequencing. This differs physically from sequencing polymerase stalls on extracted genomic DNA. Nuclease protection is not exclusive proof of folded G4 occupancy, and enrichment is not a quantitative conversion or structural identity claim.


## Bounded follow-up

🟢 A [readable copy of the published article](https://studylib.net/doc/27792891/2023-esnault-et-al-nature-genetics)
has the matching title, DOI and Nature Genetics article text. “G4access library
preparation” specifies 50 ng of the recovered 0–100 bp DNA fraction and the
NEBNext Ultra II DNA Library Prep Kit E7645S. The Methods distinguish this
MNase-derived fraction from the independently sonicated reference DNA. They
describe end repair, A-tailing, ligation of Illumina-compatible adapters,
2:1 CleanNGS cleanup, eight PCR cycles and 0.8:1 final cleanup. For the Raji
branch they report NextSeq 500 paired 75-base sequencing.

🟢 The [historical NEB manual v6.1_5/20](https://www.neb.com/-/media/nebus/files/manuals/manuale7645.pdf?rev=8b4c7f67ccca4b4a805ceed982ef49b6)
identifies E7645S and shows 5′ phosphorylation and one 3′ dA overhang at each
end of the repaired fragmented-DNA duplex (Fig. 1 and “NEBNext End Prep”).
The local model follows the source aliquot through that native end-prep
reaction. Fragment length, insert bases and original MNase end states vary.
The manual lists optional oligo kits separately, and the G4access paper does
not identify an exact adapter or index primer for this library. The first partial view isolated the end-prep reaction.

The whole-bundle oligo scraper was rerun. Hits in the synthesis workbook
remain leads and have not been treated as library oligos. The official main
PDF URL still lacks a local PDF copy. Upstream stock allocations, exact
adapter and index choices, and complete reaction and read geometry remain
open. No raw reads were sampled.

## Adapter ligation and pre-PCR cleanup

The published “G4access library preparation” Methods describe ligating
Illumina-compatible adapters after dA-tailing, then recovering the
adapter-ligated DNA with CleanNGS at the reported 2:1 bead:DNA ratio.
The model now follows the Raji aliquot through those two operations,
with the separated cleanup fraction distinct from the DNA entering
PCR. The source's selected input is MNase-derived DNA. The independently
sonicated reference preparation remains outside the illustrated branch.
[Published article copy](https://studylib.net/doc/27792891/2023-esnault-et-al-nature-genetics)

The named E7645S manual, Version 6.1_5/20, Fig. 1 and §§1–3, shows its
optional 3′ dT donor pairing to the repaired duplex. The diagram uses
that compatible local end as an inference for the study. The adapters
are separate supplies in the manual, and its USER steps apply only to
the listed NEBNext adapter route. The source does not assign that adapter
or an opening treatment to the Raji preparation. Complete adapter arms,
index selections, PCR contacts and loaded sequencing primers remain
open. The eight PCR cycles, 0.8:1 final cleanup and NextSeq 500 paired
75-base readout are now represented downstream of this precursor.
No study reads were sampled.
[NEBNext manual v6.1_5/20](https://www.neb.com/-/media/nebus/files/manuals/manuale7645.pdf?rev=8b4c7f67ccca4b4a805ceed982ef49b6)

## Raji amplification and acquisition

The published “G4access library preparation” Methods follow the recovered
ligation with eight PCR cycles and 0.8:1 bead cleanup. The Raji libraries
then enter NextSeq 500 paired 75-base acquisition. The graph records the
two physical bead recoveries separately. Section 4.1 of the E7645S guide
identifies the Ultra II Q5 mix and two PCR primer roles. Its oligo packs
and primer identities remain options. The study's selected primer
sequences, contacts, indexing scheme and complete library ends remain
unresolved.

## Short-fragment input to library preparation

The published G4access Methods place gel selection after phenol–chloroform
purification of the MNase digest. The selected gel material is eluted,
separated by spin filtration, and recovered by precipitation. The graph
now connects that recovered stock to the 50 ng library allocation and
preserves the unallocated remainder. Native MNase-fragment end chemistry,
adapter identities and PCR primer contacts remain open.
[Published article copy](https://studylib.net/doc/27792891/2023-esnault-et-al-nature-genetics)

### Checkpoint 3920 source follow-up

Raji G4access DMSO replicates GSM5665731 and GSM5665732 match SRR16700957 and SRR16700958, respectively. Both NextSeq 500 deposits are paired and average 151 deposited bases per spot. The nominal paired 75-base layout follows the published Methods. The metadata leave index acquisition and exact primer contacts open. [Official NCBI RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=GSE187007)

### Checkpoint 3960 source follow-up

The defining size-selection Methods verify the recovered short fragments with Bioanalyzer before library preparation. A separate analytical portion now leaves the recovered material before the 50 ng library allocation. The exact assay amount and native library oligos remain open. [Published Methods copy](https://studylib.net/doc/27792891/2023-esnault-et-al-nature-genetics)

The human-cell Methods describe two distinct size checks. The first uses
a 125 µL portion of the MNase digest after RNase and proteinase K treatment,
with QIAquick purification before gel and Bioanalyzer analysis. The
retained digest proceeds through phenol–chloroform purification and gel
size selection. A separate Bioanalyzer check verifies the recovered
short-fragment DNA before library allocation.
[Published Methods copy](https://studylib.net/doc/27792891/2023-esnault-et-al-nature-genetics)


## Raji fragment readout

Supplementary Table 1 distinguishes Raji DMSO G4access from other profiles in GSE187007. The selected DMSO replicates GSM5665731 and GSM5665732 match paired NextSeq 500 runs SRR16700957 and SRR16700958, both averaging 151 deposited bases per spot. The published reported 75-base mates and the archive spot averages describe different quantities. The supported end geometry remains local. The exact study ligating adapter arms, index cycles and occupied contacts remain unresolved. [Study archive](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE187007)


## Retained Raji digest before the DNA workup

The human-cell Methods start the Raji titration with detergent permeabilization, then apply MNase in calcium-containing digestion buffer. Add EDTA on ice before introducing SDS. The model now connects those operations to the pre-existing digest purification and gel recovery. The selected enzyme dose and original fragment bases remain open. The E7645S guide separates the library preparation kit from oligo stocks, and the Methods refer to Illumina-compatible adapters without identifying a specific stock. The native adapter arms and index primers therefore remain unresolved in the model. The isolated dA/dT contact is visible, but it does not supply a qualifying stretch of known sequence. No reads were sampled.

[Published article copy, Methods](https://studylib.net/doc/27792891/2023-esnault-et-al-nature-genetics)

## Both ligation boundaries in the sequenced fragment

The institutional HAL deposit identifies itself as `hal-04793061v1` and
matches the defining DOI. Its “G4access library preparation” confirms the
published route from short MNase-derived DNA to paired reads. The
GSM5665731 extraction record additionally refers to the kit's standard
protocol. The kit manual illustrates a compatible dT donor and lists the
oligos separately from E7645S.

The selected ligation view illustrates sealing at both 3′ dA ends. Both
junction intervals are present before PCR and carried through into its
conditional copied duplex. The adapter bodies are symbolic and their
drawn widths do not assign length. The analogical match to the kit manual
leaves the selected oligo set, native contacts, and index schedule open.
No raw reads were sampled.

[HAL deposit](https://hal.science/hal-04793061v1) ·
[GEO Raji DMSO Rep1](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5665731)


## Read-through evidence for the Raji library ends

The defining library procedure names NEB E7645S and reports Illumina-compatible adapters. The selected GSM5665731 Raji DMSO library matches paired NextSeq 500 run SRR16700957. After checking the defining procedures, the author extraction and processing record and the applicable NEB guide, we used `fastq-dump -N 1 -X 4096 --split-files` for a bounded adapter read-through check. The ENA download host refused the first mate request, so the subset came from NCBI SRA.

Exact 16-base starts of the expected R1 and R2 adapter motifs appeared in 470 and 417 respective reads. The complete 33-base interval appeared in 95 R1 and 82 R2 reads, with no hits on opposite mates. Both intervals began at the same offset in 406 pairs. The pre-adapter portions were reverse complements in 359 of those pairs. The observed sequence starts with `A`; the depicted origin of that base in the dA-tailed duplex is inferred from the library preparation. The read-through does not assign distal oligo sequences, index reads, native primer contacts or exact fragment identity.

[Defining article](https://doi.org/10.1038/s41588-023-01437-4) · [Study sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5665731) · [Matched NCBI run](https://www.ncbi.nlm.nih.gov/sra/SRR16700957)

## Deposited mate statistics and conditional read contacts

The Methods describe paired 75-base sequencing. NCBI `Statistics/Read`
for the paired Raji NextSeq 500 deposits gives 75.59 ± 0.75 bases and
75.63 ± 1.15 for the two mates of SRR16700957, and 75.57 ± 0.78 and
75.61 ± 1.18 for SRR16700958. These means and standard deviations
describe variable deposited lengths. Exact acquired cycles and index
acquisition remain open. No reads were sampled in this follow-up.
[Original SRR16700957 XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR16700957&rettype=full&retmode=xml)
[Original SRR16700958 XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR16700958&rettype=full&retmode=xml)

The prior 33-base adapter read-through interval from each mate supplies
a candidate contact for the other mate. The standard Read 1 primer
pairs across all 33 bases on the inferred amplified duplex. The 33-base
3′ suffix of the standard Read 2 primer matches the other interval.
Its remaining 5′ base lies outside the read-through evidence. These
are checked local reference contacts. The actual loaded primer stocks,
their occupancy and the study index remain open.
[Illumina Adapter Sequences, 1000000002694 v00, PE sequencing primers](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf#page=30)

## Paired directions on the retained reference

The default readout shows the directions of both genomic mates on the
inferred library made from the selected 0–100 bp Raji fraction. We
rechecked the same saved SRR16700957 subset after the existing
defining-study, GEO sample and period NEB guide review. Among exact
33-base Read 1 motif hits, all 66 reads with at least one further base
continue with C. All 22 with at least eight further bases continue with
`CATCACGA`. This extends the paired SBS12 interval by one base and
supports `ATCACG` at a candidate six-base i7 position followed by the
first base expected on the P7 side. All 12 reads with at least 12
bases after the exact Read 2 motif begin that extension with
`AGATCTCGGTGG`, consistent with the complementary P5-side region.
The model places those observed extensions on the amplified state.
The study's separate adapter stock, possible opening reaction,
native occupancy and index acquisition remain open.
[Matched archive](https://www.ncbi.nlm.nih.gov/sra/SRR16700957)

## Candidate NEBNext PCR primer contacts

The reverse complements of the Universal PCR Primer and Index 1 Primer in
NEB manual E7335 revision 8.0_6/24 begin with the complete observed R2 and
R1 read-through intervals, respectively. Both primer 3′ ends pair to the
conditional recovered adapter-bearing fragment. The guide specifies a
phosphorothioate bond at each primer’s 3′ end. It postdates the study and
provides a compatible candidate. The original ordered oligos, the adapter
opening step and the actual index cycle assignment remain open.
[NEBNext Multiplex Oligos guide, pp. 5–6](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335.pdf)
