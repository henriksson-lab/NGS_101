# scCAT-seq — source intake

Defining paper: Liu et al., *Nature Communications* (2019), DOI
[10.1038/s41467-018-08205-7](https://doi.org/10.1038/s41467-018-08205-7).

🟢 The protocol begins by physically separating cytoplasmic RNA and the intact nucleus
from one cell, followed by Smart-seq2 and scATAC-seq library preparation.

🟢 The defining paper's Methods give the RNA-branch oligos verbatim: modified
oligo-dT `AAGCAGTGGTATCAACGCAGAGTACT30VN`, template-switching oligo
`AAGCAGTGGTATCAACGCAGAGTACATrGrG+G`, and PCR primer
`AAGCAGTGGTATCAACGCAGAGT`. These are the canonical SMART-seq2 handle system.

🟢 **The TSO linker is `ACAT` on this paper's own authority.** Liu et al. 2019 Methods
(Nature Communications, PMC6349937; the same sentence is in the bioRxiv preprint 316208)
print `5′-AAGCAGTGGTATCAACGCAGAGTACATrGrG+G-3′` — 23-nt SMART handle, `ACAT`, `rGrG+G`.
That distinction matters because SMART-seq2 published two linkers: Picelli et al. 2013
Supplementary Table 2 gives the chosen `rGrG+G` oligo as handle + `AC` + `rGrG+G`, while
the *Nature Protocols* form carries `ACAT`. scCAT-seq states which one it used, so
`smart-seq2__10.1038+nmeth.2639/tools/smartseq2.TSO_LINKER` is reproducing a published base here, not an assumption;
`tools/selftest.py` pins the shared constant to the sentence above.

🟢 The same Methods give both ATAC preamplification primers:
`TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG` and
`GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG`.

🟢 The final chromatin PCR instead names only a “universal primer” and a
“barcode primer” without their bases. The RNA branch refers onward to SMART-seq2 for
library preparation, and both products undergo a further BGISEQ-500 ssDNA-circle/DNB
conversion whose oligos are likewise not listed. Those endpoint sequences are a real
remaining source gap; they should not obscure the exact upstream oligos above.

## Bounded pass 2026-10-17 (round breadth-first-16)

Sources read: published PMC6349937 JATS `.xml.txt` Methods lines 201 (bulk ATAC), 219–229
(scCAT-seq separation, RT/TSO/ISPCR, nucleus tagmentation, carrier, ATAC preamp and final
PCR, RNA tagmentation, BGISEQ-500 conversion and sequencing) and reference list (ref 7
Picelli 2013 Smart-seq2; ref 18 ATAC predecessor; ref 36 BGISEQ-500 reference dataset);
Supplementary Information (MOESM1) Supplementary Figure 1 legend lines 290–293; MOESM3
supplementary-data descriptions (count matrices and statistics, not chemistry). Scraper:
21 hits in 3 files, all the Methods oligos above plus the two qPCR accessible-region primers.

🟢 Steps now modelled from Methods line 225–227: nucleus tagmentation 15 min at 37 °C;
EDTA stop at 50 °C for 15 min; 30 ng carrier plasmid DNA with RLT Plus, 15 min at 37 °C;
1:1.8 XP purification; NEBNext HF 2x mix with 20 µM adapter 1/2 primers, 72 °C 5 min
then 8 cycles; 1x XP; another 10–16 cycles (15 for one cell) with a “universal primer”
and a “barcode primer”; XP size selection for 150–700 bp; RNA tagmentation of 2 ng cDNA
at 55 °C for 10 min with 0.1% SDS release, then PCR and library preparation “according to
the Smart-seq2 method”.

🟢 Line 229: all libraries were converted to BGISEQ-500 ssDNA circles (2 pmol pool),
rolled into DNBs and sequenced paired-end 50 bp. 🟡 The previous model drew both
endpoints as Illumina P5/i5/S5–ME…ME–S7/i7/P7 libraries read by Nextera primers; that
was a model error, not a source claim. The page now shows only the Tn5-adapter-flanked
core (RNA branch adapters inferred, since Methods does not name the RNA-branch Tn5
adapters), a warned BGISEQ circle/DNB boundary, and a PE50 read table without primer
landing.

🔴/open: universal and barcode primer bases and any platform tails; RNA-branch PCR primers
(Smart-seq2 Nat Methods 2013 and its protocol not read in this pass); BGISEQ-500
circle/DNB oligos and sequencing-primer entry (ref 36 not read). These remain named
deferrals, not confirmed absences.

## ATAC preamplification handoff

The defining Methods (PMC6349937, JATS paragraph 225) specify the
72 °C hold, eight PCR cycles and subsequent KingFisher XP recovery.
The model shows the inferred fill during the initial hold and both
published primer footprints on one representative filled target.
Cycling uses the same primer and polymerase inputs. The recovered
preamplification products enter the final universal/barcode PCR.
The exact near-end geometry in the native carrier-containing mixture
and the final PCR primer landings remain unassigned.

## Primer stock and cited RNA library PCR

The study's cDNA preamplification uses one ISPCR oligo. The PCR graph
lists that stock once and starts from representative switched first-strand
cDNA. Opposing sites on a later duplex are shown in a separate reference.

The cited [Picelli et al. 2013 Smart-seq2 article](https://doi.org/10.1038/nmeth.2639)
names N5xx and N7xx for PCR of Nextera-tagmented cDNA in Online Methods,
“Tagmentation reaction and final PCR amplification.” The reference shows
the associated contacts on a representative unlike-ended cDNA. The
study's in-house Tn5 loading stock, selected primers, occupied sites and
BGISEQ conversion remain unresolved.

The cited [Buenrostro et al. 2013 ATAC-seq article](https://doi.org/10.1038/nmeth.2688)
describes qPCR-based cycle selection and its own custom Nextera primers.
For the single-cell final chromatin PCR, Liu et al. cite it for cycle
selection and separately name universal and barcode reagents. Their
experimental sequences remain unresolved.

### First ISPCR copy and cDNA recovery

The published RNA-branch Methods give one ISPCR species and an 18-cycle program. The first-copy panel checks the complete ISPCR contact on a representative switched strand using the scCAT-seq paper’s own oligo sequences, including its `ACAT` TSO linker. Copying produces the complementary strand, and the derived founding duplex has both inward-facing sites for the same ISPCR oligo. This transition occurs within the stated preamplification. The RNA insert and anchoring register vary. [Liu et al., scCAT-seq Methods](https://doi.org/10.1038/s41467-018-08205-7)

The amplified cDNA is recovered with 1× XP beads before an aliquot enters RNA-branch tagmentation. The final RNA PCR still depends on the in-house Tn5 adapter stock and the choice of primers, which remain unresolved. The separate chromatin branch keeps its own PCR and cleanup.

## BGISEQ-500 circularization and nanoball formation

The published “Library preparation and sequencing” Methods describe
using 2 pmol of pooled samples to form ssDNA circles, then copying
the circles to generate DNA nanoballs for paired 50-base reads.
Reference 36, Huang et al., Fig. 1 and the library preparation
sections, describes splint-assisted single-strand closure and the
separate DNB polymerase reaction. The graph now follows each
selected library through the reported pool, closed-circle
intermediate and DNB formation. Actual pool membership, platform
adapter tails and splint contacts remain open.
[Published scCAT-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6349937/)
[Cited BGISEQ-500 reference](https://pmc.ncbi.nlm.nih.gov/articles/PMC5467036/)

### Preserve the separate tagmentation mixtures

The [defining Methods, scCAT-seq library preparation and sequencing](https://pmc.ncbi.nlm.nih.gov/articles/PMC6349937/) stop the accessibility branch with EDTA before carrier addition and bead cleanup. The RNA branch uses SDS to release Tn5 before library PCR. Each stopped reaction carries its DNA products together. The schematic does not assign physical removal to a fragment solely from its adapter configuration.

The original chromatin-library Methods add carrier DNA and RLT Plus
after stopping tagmentation. The graph now follows the nuclear lysate
into the subsequent XP bead cleanup. Recovery of individual DNA classes
remains unassigned. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6349937/)

### The published mates come from a repeated single-strand template

The published preparations reserve the cytoplasmic fraction for the RNA
library and the retained nucleus for the accessibility library. The open
workflow now shows the two tagged DNA classes before gap fill alongside the
subsequent amplification and BGISEQ conversion. The ATAC tagmentation class
uses arms implied by the printed preamplification primer orders. The RNA
arm assignment is a compatible model for the cited Smart-seq2 amplification.
The RNA-branch Tn5 order and the actual final PCR primers remain unassigned.

Both linear libraries feed the pooled circularization on the route shown.
The readout shows one conditional internal repeat from each loaded DNA
nanoball. The 2018 correction to Huang et al. explicitly specifies
rolling-circle amplification of the ssDNA library. The correction links
detailed library construction and sequencing protocols for the benchmark.
The native scCAT primer sites, closure sequence, polymerase entry, index
acquisition and relationship between a repeat position and the 50-base
reads remain open.
[Published scCAT-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6349937/)
[BGISEQ-500 benchmark correction](https://doi.org/10.1093/gigascience/giy144)

The benchmark's detailed library protocol separates the linear strands
before splint-assisted closure. The scCAT workflow shows this compatible
transition and preserves the second linear strand with uncertain fate.
Digestion and cleanup after closure are specified in the benchmark. Their
implementation in the selected scCAT libraries remains unassigned.
The benchmark library-construction protocol digests the ligation mixture
and bead-purifies it before DNB preparation (steps 10–11). The open routes
carry the circles unchanged through this inferred recovery for both
HCT116 aliquots. Liu et al. report the pooled input and DNB output.
[Benchmark library construction](https://doi.org/10.17504/protocols.io.ps5dng6)
[Benchmark sequencing](https://doi.org/10.17504/protocols.io.pq7dmzn)

### Paired read-through from one matched human cell

The official CNGB CNP0000213 sample and experiment tables identify the
HCT116 batch 2 cell 24 ATAC aliquot as CNS0018941 / CNX0022468 / CNR0027082
and the RNA aliquot as CNS0019496 / CNX0023185 / CNR0027800. Both libraries
have a BGISEQ-500 paired layout. The file-name inventory lists distinct
`_1` and `_2` mates for each run. It lists no separate index file for these
runs. Instrument index acquisition, the reagent kit and flow-cell lot
remain unassigned. [Official sample table](https://ftp.cngb.org/pub/CNSA/data7/public_info/CNP0000213/metadata_CNP0000213_sample_Human_sample.tsv) ·
[Official file-name inventory](https://ftp.cngb.org/pub/CNSA/data7/public_info/CNP0000213/data_download_links_CNP0000213_ftp.txt)

In 40,024 ATAC pairs and 37,629 RNA pairs from previously examined bounded
FASTQ prefixes, short exact insert overlaps supported a distal mosaic-end
reverse complement in both reads. In each library, the two Read 1
observations that could reach all of the subsequent s7-complement interval
did so, as did all three eligible Read 2 observations for the s5
complement. The terminal few observed bases leave both BGISEQ adapter
orders and the sequencing-primer footprints open.
[CNGB source project](https://db.cngb.org/data_resources/project/CNP0000213)

### Shared BGISEQ-500 comparator ends and short native windows

The published MGI application by members of the scCAT-seq team prints
the same two ATAC preamplification orders as the study. Its H9 worked
example names the later phosphorylated primer
`5′-P-GAACGACATGGCTACGATCCGACTTTCGTCGGCAGCGTC-3′` and the barcode-primer
family `5′-TGTGAGCCAAGGAGTTGTTGTCTTC-[barcode]-GTCTCGTGGGCTCGG-3′`.
The example barcode is `ATTTATGACA`. The schematic shows a variable
window and leaves the HCT116 barcode and complete primer orders open.
The H9 example has different handling, tagmentation and cDNA PCR
conditions. [MGI published application US20190338279A1, §3.6 and sequence listing](https://patents.google.com/patent/US20190338279A1/en)

A second published BGI application, for a separate platelet RNA library,
prints the same outer arms and the splint
`5′-GCCATGTCGTTCTGTGAGCCAAGG-3′`. Its two 12-base halves pair with the
5′-phosphorylated and 3′-hydroxyl ends of the modeled H9 primer
product, respectively. This provides a concrete reference seam. Native
HCT116 circle strand choice, splint, complete repeat and PE50 primer
registers remain open.
[BGI published application CN109930206A, §§0127–0149 and SEQ ID NO. 9](https://patents.google.com/patent/CN109930206A/zh)

Page 5 of MGI’s January 2021 Ad153 sheet also prints the 24-base splint.
Its Read 1 primer `GCTCACAGAACGACATGGCTACGATCCGACTT` matches the H9
reference across the seam, from the last seven bases through the
phosphorylated forward tail in library-strand orientation. The printed
Read 2 primer `TTGTCTTCCTAAGACCGCTTGGCCTCCGACTT` has no full match in either
orientation of that reference repeat. The sheet documents a different,
later adapter design. No source assigns those primers or the H9
seam to the HCT116 preparations.
[MGI Ad153 original, archived copy](https://web.archive.org/web/20251111140944id_/https://en.mgi-tech.com/Uploads/Temp/file/20210122/600a95a858ddd.pdf)

Rechecking the same previously reviewed FASTQ prefixes from HCT116
cell 24 gave two ATAC Read 2 technical windows with `AAG` after the
complete distal ME-RC/s5-RC. This agrees with the first three bases
predicted from the reverse complement of the H9 forward tail. The
two ATAC Read 1 windows that extended beyond the full distal s7
arm gave `GTC`. RNA Read 2 gave one `A` and one `AA` continuation.
One RNA Read 1 window gave `G`. The native diagram carries the ATAC
three-base windows and the first RNA Read 2 base through PCR and
into its modeled repeat. The loaded repeats mark the observed regions
in the orientation of the modeled template. The lone RNA Read 1
continuation is reported separately. These are short local observations. They
leave the complete outer sequences and their physical origin unresolved.
The recheck reused the distinct insert-prefix overlap criteria, Q20
minimum and previously captured mate prefixes. No additional reads
were fetched. [CNGB CNP0000213](https://db.cngb.org/data_resources/project/CNP0000213)

The SRA accession printed in the article, SRP167062, resolves to the
separate 66-library mouse ATAC atlas. The matched samples above come from
the CNGB project also printed in the article.
[Mouse ATAC-seq atlas](https://doi.org/10.1038/s41597-019-0071-0)

## Stopping nanoball amplification and processing the reads

The corrected BGISEQ-500 sequencing benchmark draws a primer on the
circle before rolling-circle amplification. Its diagram leaves the primer
order and base-level contact open. This primer starts nanoball synthesis.
The occupied Read 1 and Read 2 sites remain unassigned. The benchmark
stops amplification, checks nanoball concentration with a Qubit ssDNA
assay, and transfers the retained nanoballs with loading buffer to the
patterned array. This concentration check follows amplification. The
scCAT-seq Methods report a Qubit check on the earlier linear library and
describe amplification and array loading. The RCA primer input, second
concentration check and loading buffer in both workflows are conditional
on the benchmark.
[Corrected benchmark sequencing protocol, steps 2–6](https://doi.org/10.17504/protocols.io.pq7dmzn)

The CNGB experiment table pairs BGISEQ-500 files for the HCT116 ATAC
`Library_00303` and RNA `Library_00690` samples and supplies the
checksums for both mates. The paper’s ATAC analysis trims reads by a
custom script before genome alignment. Its RNA analysis filters reads
mapping to ribosomal RNA before genome alignment. These are described
analysis steps. The experiment table leaves the submitted FASTQ trim
history, native circle seams and occupied sequencing sites open.
[CNGB original experiment table](https://ftp.cngb.org/pub/CNSA/data7/public_info/CNP0000213/metadata_CNP0000213_experiment.tsv)
· [Published data processing Methods](https://doi.org/10.1038/s41467-018-08205-7)

The paired HCT116 cell 24 experiments identify `Library_00303` as
Tn5-treated genomic DNA and `Library_00690` as Tn5-treated cDNA from
poly(A) RNA. Both original archive records give paired BGISEQ-500 and
leave the kit, circularization oligo, primer contacts and pre-deposit
trimming open. [ATAC experiment CNX0022468](https://db.genomics.cn/cnsa/ajax/experiment/public_view/?q=CNX0022468) · [RNA experiment CNX0023185](https://db.genomics.cn/cnsa/ajax/experiment/public_view/?q=CNX0023185)

The source transfers the RNA-containing supernatant and supplies ERCC
alongside the anchored oligo(dT). The endogenous transcript diagram follows
poly(A) RNA through priming. After cDNA amplification and bead cleanup,
the RNA branch carries a 2-ng aliquot into Tn5 tagmentation. The article
leaves the fate of any remaining cDNA open.
[Published Single-cell CAT-seq and library preparation Methods](https://doi.org/10.1038/s41467-018-08205-7)

### Circle recovery and array loading

The cited BGISEQ-500 benchmark stops its post-ligation digest before
AMPure cleanup and transfers the cleared TE eluate for DNB synthesis.
Both scCAT routes show the same retained circle across the digest, stop
and recovery. The sequencing benchmark checks purified circles by
Qubit ssDNA and takes 6 ng into rolling-circle amplification. It separately
checks the stopped nanoballs and uses a concentration above 10 ng/µL as
its loading criterion. The selected scCAT runs leave their actual
measurements, native circularization joins and occupied primer sites open.
[BGISEQ-500 library construction, steps 10–11](https://doi.org/10.17504/protocols.io.ps5dng6) ·
[BGISEQ-500 sequencing, steps 1–6](https://doi.org/10.17504/protocols.io.pq7dmzn)

The Huang sequencing benchmark reports sequence-control software
1.1.0.10003, the 1.0.06 sequence process, Zebracall process 0.5.0.13875
and conversion of the binary base and quality calls to Phred+33 FASTQ.
The scCAT HCT116 deposit does not specify those process versions or the
trimming that preceded submission. The later MGI reagent catalogue §2.1.5
lists a BGISEQ-500RS PE50 V3.0 set (1000005475) and a sequencing-reagent
component (1000005482) rated for 110 cycles. This is reagent capacity.
The exact reagent set and index cycles for the selected scCAT runs remain
unassigned. [BGISEQ-500 sequencing, steps 7–9](https://doi.org/10.17504/protocols.io.pq7dmzn) ·
[MGI Reagent Products Catalog, §2.1.5](https://en.mgi-tech.com/Uploads/Temp/file/20220704/62c2a075c8091.pdf#page=9)
