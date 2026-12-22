# HiDEF-seq: bounded source-qualified chemistry

[Defining DOI](https://doi.org/10.1038/s41586-024-07532-8).

## Blunt kidney library readout

Published Supplementary Table 1 lists library 3 as a blunt
kidney preparation with Klenow and ddBTP, without dATP, on
PacBio Sequel II. The default preview uses that run configuration.
It shows the printed bcAd1001 hairpin as an inferred representative.
The sequencing plan derives each polymerase circuit from that same
closed molecule. It traverses both insert strands and both hairpins,
so repeated observations can support separate strand consensuses.
The library's actual barcode member and the v4 sequencing-primer
order and occupied site remain open.
[Published Supplementary Table 1](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41586-024-07532-8/MediaObjects/41586_2024_7532_MOESM3_ESM.xlsx)

The paper places PacBio subread files in controlled-access dbGaP
and EGA deposits. No reads were sampled.
[dbGaP study phs003604](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs003604.v1.p1)

## Earlier source audits

Liu, Costa et al. (2024), **DNA mismatch and damage patterns revealed by single-molecule sequencing**, Nature630,752–761. Version-qualified author manuscript PMC11216816 (actual archive object revision319) Methods316–350/402–406 supplies the inspected operational outline and literal custom adapters. Actual published supplementary Note1 controls the inspected evolution from no-nick-ligation to nick ligation and the separate non-A-tailed mode. Final main comparison is ordinary unread work; no preprint or modern PacBio kit recipe is substituted.

Positive chemistry beyond a PacBio platform switch: native DNA nick sealing before damage-aware Klenow/ddBTP handling, source-specific A-tailed versus blunt-adapter routes, repeated diluted-bead size selections and PCR-free hairpin acquisition, allowing strand mismatches/damage to remain distinguishable. This is one protocol with evidence-qualified branches, not four new entries for its trial conditions.

Bounded originals: associated main library Methods316–350/402–406 plus within-main reference8 identity; published SI Note1text41–83. Two originals. Other glycosylase/random-fragmentation/large-fragment trials, full data tables and historical vendor manuals remain unreviewed; fetched table3 is not automatically a chemistry read. Mandatory scraper final21candidates/2files; all four long phosphorylated adapter strings verified in the main source. No absent-sequence claim follows from any limited extraction.

🟢 Standard input is500–3000ng native extractedDNA; sourceNanoDrop/Qubit checks are separate aliquots. Hpy166II0.14U/ul in70ulCutSmart,37°C20min fragments theDNA. The graph does not invent a reference genome or exact cut positions. Source AMPurePB beads are first diluted to75percent stock volume, and **all ratios below refer to that diluted stock**, not ordinary undiluted beads. The first concentration adjustment is conditional on priorQubit and capsDNAat10ng/ul;0.8xbeads/two80percentethanolwashes/22ulTris precede another Qubit assay.

🟢 Nick ligation uses15UEcoliDNAligase,NAD+,30ulrCutSmart,16°C30min,lidoff; exact nick sites or sealing completeness are not predicted. Conditional dilution based on previousQubit→0.75xdilutedbeads→22ulTris→Qubit.21ul enters the30ulKlenowreaction; remaining eluate after analytical sampling is a distinct unresolved physical remainder.

🟢 Klenow3′→5′exo-minus7.5U/NEBuffer4,37°C30min uses dATP+ddCTP/ddGTP/ddTTP for the A-tailed route. The non-A-tailed route **omits dATP while retaining Klenow and non-A ddNTPs**. It is not the separate no-Klenow trial, and it does not assume canonical bases are repaired or pre-existingU damage becomes literalT. Another conditional10ng/ul adjustment→0.75xdilutedbead selection→22ulTris adjusted to30ulNEBuffer4/NFW precedes adapter ligation.

🟢 A-tailed libraries use historical PacBio BarcodedOverhangAdapters. Non-A-tailed libraries use custom5′phosphorylated blunt hairpins,2.5ul17uMstock. Exact source bcAd1001: `/5’Phos/ACGCACTCTGATATGTGATCTCTCTCTTTTCCTCCTCCTCCGTTGTTGTTGTTGAGAGAGATCACATATCAGAGTGCGT`, sample barcode `CACATATCAGAGTGCG`. Source bcAd1002/1003/1008 are retained independently in the module, each with its complete sequence and source barcode. Barcode features mark both complementary appearances within each physical oligo. The helper derives a maximal exact terminal self-pair and checks sequence conservation with Hairpin; its protocol-local SelectedHairpin constructor marks this fold candidate inferred by default while the known linear source oligo bases stay established; this is a sequence-pairing relation, not a thermodynamic folding or quantitative ligation prediction. All stems/loops remain derived from the actual oligo rather than a modern default hairpin.

Hairpin stock annealing95°C3min/roomtemperature30min occurs separately **before contact with native sample DNA**. It does not contradict the main source's≤37°C libraryDNAprocessing scope. SourceSMRTbellExpressTemplatePrep2.0ligation uses30ulDNA+2.5uladapter+15ulLigationMix+0.5ulAdditive+0.5ulEnhancer,20°C60min,lidoff. These literal volumes are not normalized to an assumed50ul reaction. Immediately add4ul SMRTbellEnzymeCleanUp1.0mix (A2ul/B0.5ul/C0.5ul/D1ul),37°C60min. Enzyme identities and all off-product ends remain unassembled; noncircular/nicked DNA is not assumed completely removed.1.2xdilutedbeads/24ulTris follows.

🟢 Blunt libraries receive another1.1xdilutedbead cleanup for dimers. Qubit andD5000ScreenTape are analytical branches; source<5percentmass below1kb/above4kb is a QC criterion, not a perfect physical cutoff. Libraries are stored−20°C before later run multiplexing; Qubit-normalized runpool≥50ngin≤15ul has conditional concentration by source roomtemperaturevacuum orbeads. Some blunt pools get a further1.3xdilutedbead cleanup for residualdimers; whether needed/performed is left unassigned rather than applied universally.

SequelII/IIe8MSMRTCells useBindingKit2.0/SequencingKit2.0/primerv4,1hbinding/diffusionloading125–160pM,2hpreextension,30hmovies. High-quality strand consensus and ssDNA C>T calls are computational readouts. Native cytosine deamination producesU chemically; no U→T transformation is invented. USER/glycosylase treatment is a separate experimental variant, not an operation silently added here.

Published Note1 distinguishes the historical initial no-nick-ligation recipe from the later nick-sealed recipe and then non-A-tailed variants for postmortem/artifact-prone samples. These are version/trial distinctions, not a publication discrepancy. Local graph exposes A-tailed and blunt modes; default blunt reference case uses bcAd1001 without assigning it to a profiled specimen. Methods explicitly adapts the Klenow/ddBTP component from NanoSeq, Abascal2021 DOI10.1038/s41586-021-03477-4 (reference8), but not the full NanoSeq library. The exact historical SMRTbell manuals remain unread. Complete hairpin-to-nativeDNA junction/read geometry and native lesion inventory remain open, not confirmed absent.

## Blunt-fragment topology and delegated nucleotide handling

The bounded recheck covered the associated Methods' restriction-enzyme selection and standard nuclear library preparation (lines 312–350), sequencing and data availability, published Supplementary Note 1, and the original NanoSeq paper's library preparation Methods. The mandatory scraper was rerun on the cached originals. The source's Hpy166II site defines a representative blunt fragment with `NAC` at its left end and `GTN` at its right end. The inner genomic sequence and the actual cut positions remain unassigned. The model preserves those ends through bead recovery, assay allocation and the selected blunt or A-tailed path. The inferred closed bcAd1001 example retains the half-sites and remains a representative species after nuclease treatment. [HiDEF-seq associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC11216816/)

Abascal et al.'s NanoSeq Methods confirm Klenow exo-minus with dATP and the non-A dideoxynucleotides as the cited component. Their restriction enzyme, adapter ligation and PCR differ from HiDEF-seq. The HiDEF-seq model uses its own stated reagent mix for each path, with the nucleotide supply separate from the Klenow catalyst. The inferred single-base dA overhangs represent a selected ligatable class where dATP is supplied. [Original NanoSeq Methods](https://public.websites.umich.edu/~zhanglab/clubPaper/05_27_2021.pdf#page=8)

The defining publication names dbGaP and EGA deposits. The dbGaP metadata identifies the PacBio subread BAMs and directs investigators to Authorized Access. The EGA study directs users to the access process for its dataset. No reads were sampled. The manuscript's exact version-of-record method comparison and the applicable historical PacBio adapter, cleanup and sequencing primer documents remain open. [dbGaP study](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs003604.v1.p1), [EGA study](https://www.ega-archive.org/studies/EGAS50000000318)

## Barcoded overhang-adapter contact, 2026-12-04

The associated Methods line 334 assigns the A-tailed route to PacBio Barcoded Overhang Adapter, with a different custom blunt adapter in the non-A-tailed route. PacBio 101-791-700 v07 (November 2021), “End-Repair/A-tailing” and “Adapter Ligation,” confirms the A-tailed substrate for the named family. The period training document p. 32 lists matching terminal T entries for the 8A/8B Barcoded Overhang members. This supports a qualified one-base 3′ dT–dA contact in the private A-tailed view. The whole adapter, actual barcode member, sealed junction and subsequent acquisition geometry remain open. The study's distinct Klenow and nuclease reactions control local operation order. No reads were sampled. [Associated Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11216816/) · [PacBio procedure 101-791-700 v07](https://www.pacb.com/wp-content/uploads/Procedure-Checklist-Preparing-SMRTbell-Libraries-using-PacBio-Barcoded-Overhang-Adapters-for-Multiplexing-Amplicons.pdf) · [PacBio overhang adapter guide, p. 32](https://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Multiplexed-Microbial-Library-Prep-Customer-Training.pdf#page=32)

### Sequencing primer and polymerase handoff

The associated Sequencing Methods specify primer v4 and Sequel II Binding
Kit 2.0. The kit insert identifies its binding partner as Sequel II DNA
polymerase 2.0, part 101-803-900. The graph now separates primer annealing
from polymerase binding before diffusion loading.
[Associated Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11216816/)
[PacBio Sequel II Binding Kit 2.0 insert](https://www.pacb.com/wp-content/uploads/Insert-Sequel-II-Binding-Kit-2.0.pdf)

An older PacBio guide prints a primer that pairs with a 14-base interval
in the custom bcAd1001 loop through its 3′ end. The private page shows
this contact as a legacy comparator. The earlier order does not identify
the study's loaded primer v4 or occupied contact.
[PacBio Template Preparation and Sequencing guide, p. 31](https://www.pacb.com/wp-content/uploads/2015/09/Guide-Pacific-Biosciences-Template-Preparation-and-Sequencing.pdf#page=33)

## Selected blunt-library acquisition

Published Supplementary Table 1 assigns kidney library 3 to the
PacBio Sequel II somatic pool SRR28702456. Several libraries share
that accession. It supports the pool assignment and leaves this
library's particular hairpin barcode unresolved. The private view
depicts repeated forward and reverse insert passes within one
polymerase read and the separate strand consensus interpretation.
The occupied v4 primer contact still requires source evidence.
[Published article and Supplementary Table 1](https://doi.org/10.1038/s41586-024-07532-8)
[Controlled study metadata](https://www.ega-archive.org/studies/phs003604)

## Pooled kidney instrument and barcode provenance

Supplementary Table 1 lists libraries 3, 8, 12 and 16 as Sequel II
and links all four to the somatic pool SRR28702456. The original SRA
experiment platform calls the shared kidney run Sequel IIe. The preview
shows both fields and uses the Sequel II series scope. The deposited
record leaves each library’s subreads and its particular barcode
unassigned. The regional circuit uses the published representative
bcAd1001 order and carries its sample identifier on both hairpins.
The depicted traversal has an arbitrary start until the native v4
primer contact can be assigned. No reads were sampled.
[Published Supplementary Table 1](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41586-024-07532-8/MediaObjects/41586_2024_7532_MOESM3_ESM.xlsx) ·
[Original SRA run record](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR28702456&rettype=full&retmode=xml)


## Sequencing primer identity

PacBio's September 2018 Sequencing Primer v4 product record lists
part 101-359-000. The associated HiDEF-seq Methods name the same v4
primer and a 30-hour movie. The movie duration applies to acquisition.
The primer bases, occupied landing site and particular library
barcode within the four-library kidney run remain open.
[PacBio product record](https://www.pacb.com/wp-content/uploads/SDS-Sequencing-Primer-v4.pdf)

## Wave-3 publication check (2026-12-21)

🔴 Blocker: the version of record (Nature, [doi:10.1038/s41586-024-07532-8](https://www.nature.com/articles/s41586-024-07532-8)) was fetched, but nature.com served only the paywalled view; PMC11216816 is an author manuscript and its Supplementary Notes docx is behind the PMC download gate. The `pending` hold stays until the published Methods and Supplementary Notes are downloaded.
