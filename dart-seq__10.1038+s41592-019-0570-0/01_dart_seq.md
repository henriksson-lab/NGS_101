# DART-seq — research notes

Defining source: Meyer KD, "DART-seq: an antibody-free method for global m6A detection",
Nat. Methods 16, 1275–1280 (2019), [10.1038/s41592-019-0570-0](https://doi.org/10.1038/s41592-019-0570-0)
([PMC6884681](https://pmc.ncbi.nlm.nih.gov/articles/PMC6884681/), author manuscript).

## Sources read (bounded pass 2026-10-17)

- PMC6884681 JATS text: Results (DART-Seq concept, low input, long-read), Methods "Plasmids",
  "In vitro deamination assays", "cDNA synthesis and Sanger sequencing", "Next-generation
  sequencing", "Data analysis", Data availability (GEO GSE125780).
- Supplementary Protocol "Transcriptome-wide m6A detection with DART-Seq" (Springer MOESM10;
  identical file as PMC NIHMS1537259-supplement-2), sections General notes, A–D.
- Reporting summary (MOESM2) for platform naming only.
- Oligo scraper over the whole bundle: hits are cloning primers (YTH Fwd/YTH-HA Rev,
  YTHmut Fwd), the METTL3 sgRNA, the biotin-RNA pulldown bait and Sanger RT/PCR validation
  primers. No sequencing-library oligo is printed.

## Evidence used

- 🟢 DART-seq means deamination adjacent to RNA modification targets.
- 🟢 Rat APOBEC1 (pCMV-APOBEC1, Addgene #73019) is fused through a 15-amino-acid linker to
  YTHDF2 amino acids 385–579 with a C-terminal HA tag; YTHmut lacks aa 385–409 (Methods, Plasmids).
- 🟢 HEK293T cells are transfected with APOBEC1-YTH, APOBEC1-YTHmut or APOBEC1 alone using
  FuGENE HD and grown 24 h (Methods NGS; Supplementary Protocol A).
- 🟢 Total RNA: TRIzol then RNase-free DNase I, 20 min at 37 °C (Methods); the Supplementary
  Protocol B alternatively uses RNeasy Plus Mini with on-column or post-purification DNase.
- 🟢 1 µg total RNA into the NEBNext Ultra II Directional RNA Library Prep Kit for Illumina;
  low input (10 or 100 ng) uses the NEBNext Single Cell/Low Input RNA Library Prep Kit; rRNA
  removal "not necessary"; samples barcoded with NEBNext Multiplex Oligos for Illumina;
  sequenced on HiSeq 4000 (Methods NGS).
- 🟢 Supplementary Protocol C: paired-end or single-read possible; authors "typically use SR
  50bp sequencing on an Illumina HiSeq4000", 30–50 M reads per sample.
- 🟢 Strand-specific reads are reverse-complemented before alignment; C-to-U sites are called
  with CTK/CIMS and filtered against dbSNP, untransfected-cell editing and APOBEC1-alone sites
  (Methods, Data analysis; Supplementary Protocol D).
- 🟡 With a dUTP-type directional kit, single Read 1 is antisense to the RNA, so a C-to-U mark
  appears as G-to-A in the raw read; this is why the reads are reverse-complemented. The kit
  chemistry itself was not read in this pass.
- 🔴 (not printed in the inspected sources) adapter, index-primer and universal-primer
  sequences, which NEBNext Multiplex Oligos index set was used, index-read cycles.

## Model and page

The informative chemistry happens in living cells before library construction. Editing is
not a selection step: RNA without YTH-bound m6A remains in the total RNA and is sequenced;
background is removed computationally using the APOBEC1-alone and YTHmut controls. The page
models transfection, in-cell deamination, extraction and DNase digestion, followed by the vendor's cDNA preparation, hairpin ligation, USER treatment and
indexing PCR for the 1 µg RNA branch. Its illustrated adaptor regions are inferred
from the named family. The actual primer stocks and sample indexes remain open.
The selected typical SR50 run specifies Read 1.

Not drawn: the low-input kit branch, PacBio Iso-Seq long-read DART-seq (1 µg RNA, Sequel),
the in vitro deamination assay (TNT-expressed fusion, 4–6 h at 37 °C, then Ultra II
Directional library) and the RT-PCR/Sanger validation.

## Open questions (deferred, not confirmed absent)

- NEBNext Ultra II Directional (E7760) and Single Cell/Low Input (E6420) manuals, revision
  current in 2019: fragmentation, adaptor (U-loop/USER) geometry and PCR primers.
- NEBNext Multiplex Oligos set used and index-read lengths (possibly in GEO GSE125780 run
  metadata, not inspected).
- Iso-Seq library chemistry for the long-read branch.

## Protocol boundary

This is Meyer's m6A-editing DART-seq, distinct from the unrelated droplet-assisted
RNA-targeting method also called DART-seq.

## Native ownership migration, 2026-10-18

Sources read: Published PMC6884681 JATS Methods Next-generation sequencing and C-to-U analysis195–205; published SupplementaryProtocol NIHMS1537259-supplement-2.pdf sectionsA–D (transfection,totalRNA,NEBNext variants,SR50,processing).

Removed protocol_specs.get/Definition and batch_ngs.truseq_library. Local source-selected1µg NEBNext directional route now has an explicit multi-operation manufacturer boundary including barcoding, rather than generic dual-index8nt shells or unsupported terminalPCR. SR50 is selected from paired/single source alternatives; low-input10/100ng and PacBio remain separate scopes. RNAC→U, strand-dependent cDNA A/T and reference-oriented C→T processing are distinguished. Extracted RNA/genomicDNA are separate populations; DNase hydrolysis products unresolved rather than physicaldiscard.

Model boundaries: Native kit/versioned molecular intermediates, physical adapters/primers/indexset; low-input and long-read routes; source-linked vendor manuals not pursued. Mandatory bundle oligo scraper was run and relevant original passages checked. This capped pass accepts no publication-absence claim.

## Independent review corrections, 2026-10-18

Independent reader inspected Published PMC6884681 Methods195–205. Native kit boundary/version scope and RNA C→U versus reported C→T are sound; stale Model/page prose still described removed indexPCR/generic dual-index shell.

Updated Model/page paragraph to describe one explicit NEBNext library/barcoding boundary without terminalPCR or generic arms/index windows. No molecular code changed. This correction used that bounded review and the existing source scope; no additional original was read by the implementation reviewer. No publication-absence claim is accepted.

## Library vendor review

The E7760/E7765 manual, revision 7.0 (April 2025), was checked for the
first- and second-strand workflow, end preparation, adaptor ligation, USER
digestion and indexing PCR. The NEBNext Multiplex Oligos Index Primer
Sets 1–4 manual, p. 5, prints the dU hairpin, including a 5′ phosphate
and a phosphorothioate bond preceding terminal 3′ dT. The model uses the
standard hairpin's inferred terminal stem and dT to show a compatible
local ligation junction, then tracks the retained stem through loop
opening and amplification. These vendor revisions support the family
assignment. The exact 2019 oligo panel, read mask, sample indexes and
first-copy primer landings remain open. No public sequencing reads were
inspected in this pass.
[NEB Ultra II Directional RNA manual](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7760_e7765.pdf)
[NEBNext Multiplex Oligos manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335.pdf)

## Directional cDNA synthesis and end preparation

The associated manuscript and Supplementary Protocol C identify the
NEBNext Ultra II Directional kit for the 1 µg total RNA route. The
available manufacturer guide v7.0 describes random priming, first-strand
synthesis, a dUTP-marked second strand, bead recovery of paired cDNA
and end preparation. The graph shows these as inferred kit-reference
stages. The study's exact RNA input processing and kit revision remain
open. The paired insert bases and occupied primer sites are unassigned.
[NEBNext Ultra II Directional guide, §§ 1A.1, 1A.3–1A.6](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7760_e7765.pdf)

### USER-opened cDNA recovery before indexing

The later NEB E7760/E7765 guide v7.0_4/25, §1A.8, separates bead
capture of adapter-ligated DNA, ethanol washes and transfer of the
DNA-containing eluate to the indexing PCR. The reference route now
shows these physical fractions and follows the USER-opened cDNA
into PCR from the eluate. The study names the kit. Its historical bead
stock, cleanup settings and exact primer contacts remain unresolved.
[NEBNext Ultra II Directional RNA guide, §1A.8](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7760_e7765.pdf#page=10)

## Library for GEO GSM4024125

The diagram follows the directional library from extracted endogenous human
RNA. The published Next-generation sequencing Methods confirm 1 µg of total
RNA for the NEBNext Ultra II Directional RNA kit, separate NEBNext Multiplex
Oligos, and HiSeq 4000 sequencing. The authors did not require a separate
rRNA-depletion step. [Published Methods](https://link.springer.com/content/pdf/10.1038/s41592-019-0570-0.pdf)

The manufacturer’s period E7760/E7765 Version 1.0 guide (April 2017, archived
PDF modified October 2018), §§ 1.3–1.10, places hairpin ligation, USER opening
and cleanup before indexing PCR. Its multiplex table names the E7730 single
index set among the options for this kit.
[Period NEB E7760/E7765 guide](https://www.encodeproject.org/documents/01a7807d-0d18-4a4a-ac90-f4056a25a681/%40%40download/attachment/manualE7760_Directional_RNA_library_kit_October30_2018.pdf)

GEO GSM4024125 reports the six-base barcode `CGGAAT`. NEB’s Multiplex Oligos
v8.0 (June 2024), Set 4 table p. 8, gives `CGGAAT` as the expected read for Index
37 and prints its ordered word as `ATTCCG` in the reverse PCR primer. Five
other reported barcodes also match this set. This supports a Set 4-compatible
indexed product for the illustrated sample. The historical oligo lot and
revision remain unassigned.
[GEO GSM4024125](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4024125)
[NEBNext Multiplex Oligos manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335.pdf)

Inferred first-copy indexing extends the matching i7 primer across the
USER-opened insert, using the retained dA as part of the paired contact. The
reciprocal universal primer pairs with the copied Read 1 arm and supplies
the first 25 P5 bases. The terminal `ACAC` of the canonical P5 motif is
already part of the Read 1 arm. The product’s opposite end carries the
reverse complement of the printed P7 tail. Both boundaries are present
before and after post-PCR bead recovery. Primer contacts are modeled from
the compatible orders and the guide’s hairpin architecture.

Supplementary Protocol C gives a typical single 50-base HiSeq 4000 read.
The associated deposited SRR9940470 run is HiSeq 4000, SINGLE, with
2,420,308,428 bases over 47,457,028 reads (51 bases per submitted read).
GEO reports the i7 word. The total technical index cycle mask remains
unassigned. The published analysis demultiplexes and removes adapters,
then reverse-complements strand-specific reads for alignment. The article
leaves the exact stock revision, study primer orders and run-level cycle
settings open. No raw reads were sampled.
[ENA run SRR9940470](https://www.ebi.ac.uk/ena/browser/view/SRR9940470)

The low-input and Iso-Seq preparations are separate study variants.
