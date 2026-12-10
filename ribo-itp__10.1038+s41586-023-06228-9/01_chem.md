# Ribo-ITP

Ozadam et al.2023, DOI https://doi.org/10.1038/s41586-023-06228-9 . Private capped source-qualified review, no finished publication status or accepted absence claim.

🟢 Published PMC10307641 main overview70–90, Methods188–248, processing256; original oligo workbook MOESM9 read. The reporting-summary PDF MOESM2 selected identity/data-collection section was also read; it is not a detailed chemistry supplement. Those are three originals; other named supplements and the authors' online protocol are deferred at the cap. Mandatory scraper ran over the fetched bundle, skipping its large data workbook; actual adopted bases/modifications were verified separately in the oligo original.

🟢 Microfluidic isotachophoresis extracts and size-selects ribosome-protected RNA from nuclease-digested lysate; it does not create RNA sequence by itself. Fluorescent marker DNA has actual terminal ddC nucleotide plus a3′ extension block, not a removable text annotation. Source D-Plex small-RNA library preparation is modified with PNK and diluted TSO; half the cDNA is amplified, leaving an independent remainder. RNA-seq comparator and conventional monosome-isolation preparations remain separate.

## Physical preparation and library

🟢 The published main supplies the actual preparation despite deferred detailed online protocol/buffer supplements. Individual K562 cells are sorted using singlet/DAPI-negative gates into cold cycloheximide lysis buffer and flash frozen. The single-cell MNase branch digests37°C30min and quenches with EGTA; the RNaseI branch digests37°C15min and quenches with SDS. The source100-cell and mouse-oocyte/embryo preparations have their own printed collection/dilution details, retained as modes rather than extra methods. Conventional bulk sucrose-gradient monosome isolation and comparator Smart-seq3/SMARTer recipes are not inherited.

🟢 Fluorescent markers are added to digested lysate before electrophoretic extraction. Nucleic acids travel through5% and10% polyacrylamide stages; the elution reservoir is washed and exchanged to dephosphorylation buffer. The between-marker10µl fraction is collected. Other channel/reservoir/wash material remains a physical companion; no perfect marker removal, purity or size cutoff is predicted. The separate demonstration that collected earlier/later fractions is not conflated with the default retained fraction.

🟢 D-Plex small-RNA kitC05030001 is modified with0.5µl T4PNK and25min dephosphorylation. Fig2c explicitly describes poly(A) tailing and template-switching RT; Methods dilute TSO1:2. Kit-internal RT/primer/polymer geometry stays unreviewed. Half of cDNA is amplified17cycles, leaving a separate mixture remainder with unresolved later fate; no storage instruction is inferred. A1:4 library dilution is analytically assessed with BioAnalyzer; assayed material does not feed the production pool. Source approximate equimolar pooling explicitly includes other molecular library inputs (membership/sequences unassigned),1.8xAMPure and source size-selection branches follow before NovaSeq6000 sequencing. Run cycles, complete end/primer geometry and exact index members remain unassigned.

🟢 All100-cell human samples and three MII oocytes use the single-index module; other mouse samples use unique dual indexes. Source BluePippin windows differ accordingly. The human single-cell index-module assignment is not filled in by analogy. RNaseI single-cell libraries use PAGE purification of200bp products. Source UMI extraction reads12nt at the5′ read end and discards four following RT-derived nucleotides computationally. This is not a physical deletion from the library; the UMI region has structured identity metadata, with full source oligo placement unassembled.

## Modified oligo source

Published oligo workbook MOESM9 is named TableS7 by the main article; its own header says Supplementary Table5. Source identity is anchored by the exact manifest URL and oligo rows, not a guessed table number. Original XLSX shared-string values were inspected independently of extraction. Active DNA marker strings as written:

```
/5ATTO488N/CTGCTGGAGTTCGTGACC/3ddC/
/5ATTO488N/CCTCCTTGTATAAATCCTGGTTGCTGTCTCTTTAT/3ddC/
```

The terminal `/3ddC/` contributes a cytidine nucleotide with dideoxy sugar; it is retained in the actual marker sequence and as an extension block. The source's functional statement is that markers do not amplify in downstream library preparation. The local constructor checks only the narrower selected reaction requiring3′OH; it does not claim every conceivable polymerase or reaction cannot ever process the molecule. Dephosphorylating sampleRNA does not silently turn a DNA ddC into a normalOH terminus.

Other workbook RNA controls (17nt ddC-ended,26nt and34nt3′phosphorylated) were inventoried as original-written modified RNA; they are not active DNA marker substitutions or universal RPF sequences. The source guard matches the represented active DNA marker polymers and whole modified transcription is tested locally. Synthetic `SelectedRPF` expectations establish only sequence retention/dephosphorylation/tailing relations, not a full kit recipe.

## Limits

Read originals: published main, selected reporting-summary identity/data-collection section and oligo workbook. The reporting summary is not a chemistry supplement. Detailed buffer Table6/MOESM8, other figure/analysis supplements, the authors' online Ribo-ITP protocol and historical D-Plex module guides remain deferred at the three-original cap. Large MOESM7 data workbook was not scanned by the mandatory scraper; this is recorded, not treated as absent sequence evidence. Full template/end/index/read geometry, actual carryover and exact downstream fates remain unresolved. No private schematic, public promotion or accepted absence claim.

Independent selected-source implementation review corrected two provenance assumptions: other DNA libraries are explicit molecular inputs to pooling, and the unused cDNA half has UNRESOLVED disposition rather than unsupported storage. Focused checks cover both.

## Bounded unlinked-page adjudication (2026-10-30, batch24)

EGTA and SDS are now physical molecular inputs with separate quench conditions. The source RT supplies yield functional catalyst, nucleotide, primer/TSO and buffer inventories; PCR supplies similarly yield actual functional components. Packaging, number of source stocks, doses and whole historical kit oligos remain unassembled. These are provenance decompositions, not a premix factory or modern D-Plex recipe. The existing half-cDNA remainder and analytical Bioanalyzer aliquot stay separate from production. Actual retained library/pool/cleanup products now retain library typing; this does not prove whole sequence assembly or perfect purity. The source 10 µl selected eluate is collected from dephosphorylation buffer, without an invented extra 3 µl addition.

The original `pending` item remains required and uncovered: online protocol, buffer Table6, relevant SI, historical D-Plex inventory/assembly and read geometry are still unreviewed. Published main and original MOESM9 scope stay separate from historical Reporting Summary identity-only scope. No public promotion or missing-information claim.

## D-Plex precursor through PCR allocation

Figure 2c and the named kit support polyadenylation followed by reverse
transcription with template switching. The regional diagram follows the
tailed RNA and converted cDNA while retaining the marker and other material
in the reaction. Both half-allocations retain that precursor representation.
The later kit guide supports the operation order. The exact study revision,
RT primer and TSO sequences, physical UMI placement and PCR footprints remain
open. [D-Plex guide v2](https://www.diagenode.com/files/products/kits/MA-D-Plex.pdf)

The selected amplified footprint class is represented as a paired insert
with unresolved D-Plex ends. The production library retains that class
through Bioanalyzer allocation, pooling and the branch-specific size
selection. The schematic leaves the physical UMI and index boundaries
open.

The PCR geometry uses the actual half-allocated cDNA preparation in
every branch. The later C05030001 v2 guide specifies a forward primer
and indexed reverse primer for single indexing, and a paired index
primer preparation for unique dual indexing. The study does not assign
the module for single-cell human samples. The guide supports the
module-level distinction. Exact study stock revisions, index members,
and primer contacts remain open. [D-Plex guide v2, Step 4](https://www.diagenode.com/files/products/kits/MA-D-Plex.pdf#page=22)

## Analytical dilution before library pooling

The published ribosome-footprint library Methods describes a 1:4
library dilution for Bioanalyzer assessment after PCR. Concentrations
of the target peaks guide pooling. The private graph follows a
separate analytical sample into dilution and assessment while the
retained library supplies the pool. Actual dilution volumes, pool
member assignments and molecular recovery remain open.

The published ribosome-footprint library Methods dilute the D-Plex
template-switching oligo 1:2 in nuclease-free water before reverse
transcription. The model now follows that dilution as its own step
and traces the diluted oligo separately from the other RT supplies.
The exact ordered sequence and UMI placement remain open.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10307641/)

## Production collection and low-input library allocation

The production workflow pauses when the shorter marker reaches the
elution boundary. The original well liquid is discarded and the well
washed before the current resumes with diluted D-Plex
Dephosphorylation Buffer. Collection stops as the longer marker begins
to enter. The buffer workbook is cited as Supplementary Table 6 in the
article, and its own header reads Supplementary Table 4. The
Dephosphorylation Buffer row gives the 8:2 water-to-kit-buffer mixture.
The separate three-fraction demonstration does not define the
production sample collection.
[Published Methods and buffer workbook](https://doi.org/10.1038/s41586-023-06228-9)

The authors' online protocol, version 1, distinguishes the kit
Dephosphorylation Reagent from both the collection buffer and
supplemental T4 PNK. It names RTPM for low-input reverse transcription
and specifies freezing half the cDNA reaction as a backup. Water
replaces that volume in the portion that goes to PCR. The exact kit
revision and physical oligo and sequencing geometry remain open.
[Online Ribo-ITP protocol](https://ceniklab.github.io/ribo_itp/)

The selected 100-cell MNase Read 1 supplies extracted UMI bases followed by sequence used for analysis, after the reported removal of four RT-derived positions. Supplementary Gel Source Data describes assay controls and marker comparisons. Those controls are separate from the sequenced production branch, and the deposited mean spot length does not resolve instrument cycles.

The 2021 D-Plex safety document lists RT primer M and the template-switching oligo separately from reverse-transcription reagent and buffer. The schematic assigns physically separate stocks for the two oligo roles. The SDS listings are UDI-labelled; the study’s actual selected module and native oligo orders remain open. [Diagenode D-Plex SDS](https://www.diagenode.com/files/SDS/D-Plex/SDS-C05030001-D-Plex_Small_RNA-seq_Kit_for_Illumina-GB-en-1_1.pdf)

## Source follow-up

The published ribosome-footprint library Methods specify BDQ3010 for BluePippin library size selection. Sage Science Operations Manual Rev H, §25.1, identifies Q3 as the named cassette’s internal standard. The graph follows physical size selection into its recovered production fraction and preserves the independently reported PAGE route. Historical D-Plex oligo geometry and actual read mask remain open. [Sage Science Operations Manual](https://sagescience.com/wp-content/uploads/2021/06/BluePippin-Operations-Manual-460013-Rev-H.pdf#page=79).

## Archive-matched single-cell human MNase library

The displayed route follows the native K562 single-cell replicate 5.
The authors' GEO submission GSM7182544 identifies this sample as MNase
digested and gives the D-Plex unique dual-index module and the 183–217 bp
BluePippin selection window. The same record identifies Illumina HiSeq 2500
and links SRX20001809. The article's Methods name NovaSeq 6000 at study
scope. The graph uses the sample-specific platform for this replicate.
The sample's acquired index roles, exact cycles and index members remain
open.

The author protocol prints v1, January 20, 2022. Section 4.10 gives
RTPM, diluted template-switching oligo and the cDNA-aliquot backup for
low-input preparations. The March 2024 D-Plex guide remains a later
comparison for stock roles. The graph retains the paired footprint and
poly(A)-derived interval through PCR and library recovery. These intervals
use schematic widths. Historical primer orders, full template-switching
and UMI boundaries, and occupied amplification and sequencing primer sites
remain open. No reads were sampled.
[Author's GEO sample GSM7182544](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7182544) ·
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10307641/) ·
[Cenik lab Ribo-ITP v1 §4.10](https://ceniklab.github.io/ribo_itp/)

## Exact single-cell archive readout

NCBI RunInfo matches SRX20001809, GSM7182544 and SAMN34234173 to
SRR24205228. It lists a single-end HiSeq 2500 run with no mated spots and
a mean of 101 deposited bases per spot. The plan declares the one
application read. Instrument cycles and any index reads remain open.
The study trims Read 1 using the reported 3′ motif
`AAAAAAAAAACAAAAAAAAAA`. The March 2024 D-Plex UDI schematic shows Read 1
starting before the UMI and proceeding across the template-switch motif,
insert and poly(A) tail. This is a comparator for the compatible
read direction. The exact study-era oligo sequences and physical
adapter boundary remain open. No reads were sampled.
[NCBI RunInfo for SRX20001809](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX20001809) ·
[Diagenode D-Plex v2, Figure 3](https://www.diagenode.com/files/products/kits/MA-D-Plex.pdf#page=30)

## Selected library at the readout

The default view shows the retained K562 library interval before pooling
with independent libraries. Its 12-base UMI, the four positions removed
after the UMI, and the footprint follow the study’s computational
processing. The later D-Plex guide supports the inferred arrangement of
the upstream read intervals. GSM7182544 assigns the dual-index module and
183–217 bp collection interval to the selected replicate. Its fixed
101- and 60-base stored runs leave physical index acquisition and
run-cycle settings open. [Selected GEO library](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7182544)
