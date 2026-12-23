# MapR

Defining DOI: https://doi.org/10.1016/j.celrep.2019.09.052.

## Actually inspected sources

🟢 Associated author manuscript PMC6870988 main58, Methods160–244 and SI published FigureS1–S5 legends. Whole-bundle mandatory primer scraper run; hits are reading aids and not independent evidence. Superseded preprints, when automatically fetched, are not read or used.

## Scope and boundaries

Selected original2019 detailed MapR branch, not RHΔCUT&RUN control or later2020 revision. Short Methods162 specify5µgRNaseA and5µgProteinaseK, whereas Step-by-Step214/220 print ambiguous RNaseA token5 0µg and2.5µl20mg/mlProteinaseK(50µg); both values remain visible, detailed branch selected without claiming correction. Exact adapter/read geometry and linked CUT&RUN original remain unreviewed.

## Readout

Source NextSeq500; exact read role/cycle/index geometry unassembled. RNaseA handles RNA before dsDNA library preparation; no perfect strand reannealing or R-loop purity asserted.

The private graph records source-known operations, while unresolved exact molecular geometry is an explicit model boundary. This capped pass is not a complete source review or a missing-information audit.

## Operation sequence and physical products

🟢 Associated main Step-by-Step170–244: source cells are washed/centrifuged, immobilized on prepared ConA beads, transferred magnetically and digitonin-permeabilized. RHΔ-MNase binds overnight4°C and excess protein is washed away. Source calcium activates the already introduced MNase at0°C30min. STOP/RNaseA handling plus37°C10min release is followed by centrifugation/magnetic separation and transfer of supernatant. Both DNA fragments and RNA-derived digestion products remain physical molecules until actual separation. SDS/ProteinaseK70°C10min does not itself dispose of peptides. Phenol/chloroform/isoamyl extraction and ammoniumacetate/ethanol recovery with75%ethanol wash precede library construction.

🟢 Main168 establishes End-It repair→Klenowexo-minus A-tail→custom adapter/T4DNAligase→SPRI greater150bp→Q5LM-PCR→NextSeq500. Exact custom barcode/primer sequences, run orientation and cycles remain unassembled; EMSA substrates and fusion-expression cloning primers are distinct reagent sets, not NGS adapter disclosures.

## Internal source values and selected branch

🟢 Short mainMethods162 prints5µgRNaseA inSTOP and5µgProteinaseK. Detailed Step-by-Step214/printedPDFp14Step22 prints `5 0μg RNaseA` (rendered original also inspected; numerical typography ambiguous, not silently normalized to50µg), and220 specifies2.5µlProteinaseK20mg/ml, corresponding to50µg. These are two locations within the associated manuscript; VOR comparison is deferred, so this is not asserted as a confirmed publication error. The graph selects the detailed branch and visibly records both quantities; no correction is invented. MainSI scope read does not resolve this difference.

## Scoped ancestry

Explicit CUT&RUN→MapR strategy: main58 cites Skene/Henikoff2017 andSkene2018; Methods162 says buffer volumes/incubation times follow standardCUT&RUN unless specified. Existing parent `cut-run__10.7554+eLife.21856`; precise Methods162 cited protocol version is10.1038/nprot.2018.015, ref469–473. Scope is immobilization/permeabilization/targetedMNase release framework and stated buffer/time reuse; antibody/pA-MNase is replaced byRHΔ-MNase. The 2018 original was subsequently checked for the binding, release and DNA extraction scope described below.

## Bounded public-page review, 2026-10-30

Rechecked one existing associated-manuscript original: Methods150–168 and detailed steps208–244. The mandatory bundle scraper completed (15 hits across three representations); the RNA/AF488-DNA oligos in Methods150–158 are EMSA controls, not library adapters. No final-publication equivalence or new retrieval success is asserted.

The model now records the actual CaCl2 addition as a molecular contribution. The one source-named 2X STOP stock has copresent buffer/carrier, RNase A and yeast-DNA components; these views do not prescribe extra stock additions or an extra RNase dose. The 37°C release interval is a separate condition. RNA digestion products remain in the physical preparation until an actual separation. The printed `5 0μg` ambiguity and short-versus-detailed values remain visible.

The `pending_originals` requirement remains open for the historical custom-adapter and run construction. The original CUT&RUN method supplies the scoped release and extraction context described below.

## Sequencing-library end preparation

The associated manuscript (PMC6870988, Methods text line 168) identifies
End-It repair and subsequent addition of A with Klenow exo-minus. The
model now distinguishes the two operations and displays a representative
3′ dA tail before custom adapter ligation. The native adapter geometry
and exact junctions remain unassigned.

The cited 2018 CUT&RUN original was checked for the binding, release and DNA
extraction workflow described in steps 1–35. Its antibody-tethered pA-MNase
and standard library branch have a different scope from the MapR fusion
route. The MapR Methods specify custom adapters and barcode primers for
that route. The selected PCR input now shows the recovered adapter-bearing
genomic duplex class. Its adapter strands, occupied contacts and sequencing
layout remained open at this stage. The later archive check is documented below.
[Skene et al., 2018](https://doi.org/10.1038/nprot.2018.015).

## STOP mixture and chromatin release

The associated manuscript's detailed MapR steps place the single STOP
addition before the 37 °C chromatin-release interval and subsequent
centrifugation. The graph now tracks the quenched chromatin and copresent
STOP components into that interval. Both reactions reference the same
RNase A stock component. The warm release carries RNA digestion products
and possible residual hybrid RNA into the physical separation. The printed
RNase A ambiguity, exact reannealing, and composition of the recovered
fraction remain unresolved.

The associated manuscript’s Library Preparation and Sequencing section
(line 168) places End-It repair before Klenow exo-minus A-tailing.
The private schematic now depicts a representative blunt DNA duplex
at that handoff and carries the same unknown paired insert into the
dA-tailed state. Blunt geometry is inferred from this end-preparation
sequence. Native fragment ends, precise repair chemistry and recovery
remain open.

## dA material contribution before adapter ligation

The MapR library Methods name Enzymatics Klenow exo-minus for
dA tailing. Its [P7010 specification and usage instructions](https://www.qiagen.com/en-us/resources/download/protocols/klenow-fragment-3-5-exo-high-concentration)
identify dATP as the nucleotide donor in the matching product-family
example. The private model separates that molecular contribution
from the enzyme and carries the conditional opposite dA ends to
ligation. Exact study lot, adapter order and primer geometry remain
unresolved.

The printed MapR Library Preparation and Sequencing method supports retaining the larger-than-150-bp SPRI fraction as the input to Q5 ligation-mediated PCR. The paired regional insert view continues through the PCR and NextSeq handoff. The exact custom adapters, index primers and resulting junctions remain open. [Yan et al. 2019, Library Preparation and Sequencing](https://doi.org/10.1016/j.celrep.2019.09.052).

## Archive check for the HEK293 MapR library

After checking the cited 2018 CUT&RUN release and extraction scope, the
MapR-specific Library Preparation and Sequencing section supplied the
route to match in the archive. GEO assigns GSM3406753 to untreated
HEK293 MapR replicate 3. ENA links its experiment SRX4776621 to the
paired NextSeq 500 run SRR7942338. The archive reports 1,301,920,812
bases across 17,130,537 deposited spots, consistent with two 38-base
reads per spot. The alignment methods and archive metadata leave the
original run cycles, index acquisitions and any pre-deposit trimming
unassigned.
[GEO sample GSM3406753](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3406753) · [ENA run SRR7942338](https://www.ebi.ac.uk/ena/browser/view/SRR7942338)

A bounded SRA extraction of spots 1–10,000 yielded two 38-base mates
per spot. Neither mate contained either tested read-through motif,
`AGATCGGAAGAGC` or `CTGTCTCTTATA`. Counting the first and last
12 bases separately for each mate found no dominant terminal motif.
This sample leaves the custom adapter, index and occupied primer sites
unassigned. The visible dA tail remains a single established base per
strand and the private page still fails the sequence requirement.

## Detailed protocol library allocation

The associated manuscript’s detailed protocol ends the DNA recovery
with a 20 µL resuspension, then assigns 7 µL to the library. The graph
keeps the unallocated DNA as a separate outcome with unknown downstream
use. The captured-fragment mates support regional genomic enrichment.
Their archive length does not establish programmed cycles or the exact
custom adapter. No new read sampling was performed.
[Original MapR article](https://pmc.ncbi.nlm.nih.gov/articles/PMC6870988/)

## Observed human read windows in the retained fragment

Figure 2E reports MapR enrichment at XIST. The exact matched GSM3406753
sample is HEK293 MapR replicate 3 and the single paired run is SRR7942338.
After the already documented review of the MapR and cited CUT&RUN methods,
we reused the saved first 10,000 spots. We matched both full 38-base mates
and their reverse complements to the UCSC hg19 XIST reference window.
Seven spots had at least one exact locally unique hit. Only spot 8219 had
two locally unique inward-facing hits on opposite strands within 1 kb.
Both mates have minimum Phred quality 30. The positive-strand Read 2
begins at 73,067,972 and the reverse-strand Read 1 covers
73,068,115–73,068,153, with coordinates zero-based and end-exclusive.
The mapped span is 181 bases. The check establishes local uniqueness
within this window. Genome-wide uniqueness remains open.

The diagram marks the inferred precursor windows supported by these
two observed reads. It uses the 105-base reference gap as the width
between the windows and schematic widths for the flanks. The sample’s
interior bases and length, physical termini, custom adapters and
pre-deposit trimming remain open. The comparison reused saved reads.
[MapR Figure 2E](https://pmc.ncbi.nlm.nih.gov/articles/PMC6870988/)
[Official run SRR7942338](https://www.ncbi.nlm.nih.gov/sra/SRR7942338)
[UCSC hg19 XIST reference window](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chrX;start=73035000;end=73085000)

## Publication review (2026-12-20)

The article, its supplement and the bioRxiv preprint describe the library only as
"custom adapters" and LM-PCR "with custom barcoded adapters for Illumina sequencing".
These are study-specific oligos, so the 2026-12-20 rule for standard vendor chemistry
does not supply them. The schematic stays unpublished until the custom adapter and
barcoded primer sequences are found (author-supplied list, or archive reads with
short inserts showing the adapter read-through).

## Drawing-round triage (2026-12-22)

The graph hold `pending_originals` stays open, and so does the private preview. The three
originals on disk name only "custom adapters" and "custom barcoded adapters for Illumina
sequencing": the PMC6870988 accepted manuscript (Library Preparation and Sequencing, line 168;
Key Resources oligonucleotides, lines 700–714), bioRxiv 457226v1 (lines 450–455) and NIHMS
supplement 1. The Key Resources list holds only EMSA and cloning oligos. No library kit or
earlier method is cited for the adapters or LM-PCR primers. These sequences are therefore an
unassigned study-specific value, not a standard vendor component, and the final library cannot
be given known P5/P7 ends.

A bounded read-through search could recover the inner adapter bases. It would look in
short-insert mates of SRR7942338 (2 × 38). This round did not download reads. The published Cell
Reports version of record (https://doi.org/10.1016/j.celrep.2019.09.052) is open access but
was not retrievable by automated access on 2026-12-22 (HTTP 403 browser challenge). It is on
the download list.

## Read check of the custom adapter (2026-12-23)

Bounded sample: the first 20,000 spots of SRR7942338 (GSM3406753, HEK293 MapR replicate 3), both 38-base mates. All 37 runs of PRJNA493813 are 2 × 38, so no run offers longer reads. The download script, reads and manifest are in `/husky/temp/mapr_reads/`, outside the repository. The cited library methods had already been reviewed (see above). The MapR Methods name no kit or earlier method for the adapters.

- 🟢 (read observation) 49 spots have mates that overlap completely, which means the insert is 20–37 nt. In 45 of them both mates continue past the insert with the same prefix of `A` + `GATCGGAAGAG`, up to 12 bases. The other 4 are palindromic false overlaps. No insert is short enough to show a 13th base. The earlier 10,000-spot test for `AGATCGGAAGAGC` failed only because that 13th base is out of reach.
- 🟢 (read observation) First base of each mate: mate 1 A 67.9 %, T 30.0 %; mate 2 A 67.7 %, T 30.1 %.
- 🟡 Consequence: the `A` is the insert's 3′ dA. `GATCGGAAGAG` is the 5′ end of the adapter strand ligated to it, and it is the same at both fragment ends. The model now draws a cohesive 3′ dT adapter end with this 11-bp stem (inferred). The 11 bases match the Illumina-compatible TruSeq-style stem, but 12 bases cannot tell which adapter family was used. They also do not reach the barcode, the PCR-primer arms or P5/P7, so those stay placeholders. The LM-PCR step has a `PCR_PRIMER_EXCEPTIONS` entry. The A/T bias at the first base fits MNase cleavage preference, but this is not assigned.
- 🔴 Still open: the custom adapter beyond the stem and the barcoded LM-PCR primers. The Cell Reports version of record is also unread. The protocol stays held.
