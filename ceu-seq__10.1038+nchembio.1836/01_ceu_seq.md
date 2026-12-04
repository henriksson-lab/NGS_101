# CeU-seq

Defining original: https://doi.org/10.1038/nchembio.1836

Li et al. (2015), *Chemical pulldown reveals dynamic pseudouridylation of the mammalian transcriptome*.

🟢 Publisher SI original `nchembio.1836_41589_2015_BFnchembio1836_MOESM157_ESM.pdf`: title/DOI; FigS2(b) original rendered pageS10 and caption916–922; FigS3 caption928–935; Supplementary NoteS21–S22 (N3-CMC synthesis). Full-bundle scraper run. Its modified oligo hits are SCARLET/validation reagents in Tables1–4; no library adapters were inferred from them. Other tables/figures and result workbook not fully inspected.

The defining full article was not obtained by standard routes; manifest records no open full text. A publisher webpage request also failed at institutional authorization. The accessible SI remains an original source but does not by itself establish the complete preparative recipe. No challenge bypass attempted.

## Source-supported selected event

🟢 Original FigS2(b) labels N3-CMC and DBCO–biotin. The selected Ψ-containing model probe gains an N3-CMC adduct and then a biotin–CMC adduct after click conjugation; the U/I probes are controls. Both reacted and unreacted RNA bands are visible. The module therefore preserves native residue identity/backbone and leaves reaction fractions unassigned. It does not interpret the diagram as stoichiometric conversion or generic absence of cross-reactivity under other conditions.

The DBCO reagent supports the pictured azide-click handle; no copper catalyst is invented. N3-CMC chemical synthesis was read in NoteS21–S22, but no synthetic route to the sequencing adapters is asserted. The local graph covers two selected probe-reaction events only; free reagent/unreacted fractions are not designated physical waste without an inspected separation.

🟢 FigS3 caption reports chemical pulldown enrichment and elevated read endings before U bases. A caption is insufficient to reconstruct all capture/wash/elution, library adaptation and RT-termination geometry. The graph therefore stops after click labeling with an unresolved downstream boundary. Exact buffers/conditions, order within actual preparative workflow, read layout, identifiers and PCR remain unreviewed rather than absent.

## Open work and ancestry

Obtain/read the defining article Methods and inspect its direct chemistry-relevant linked material, then reconcile the full SI including image-based details. Notes status; no finished schematic and no accepted missing-information claim. CMC-stop methods are a conceptual neighbour, but this capped SI pass establishes no explicit parent library recipe. Shared Ψ targets or SCARLET validation probes are not ancestry evidence.

## Bounded unlinked-page adjudication: source hold

The 30 October 2026 read-only pass revisited only the same published SI
Fig. S2–S3 captions (text 916–935), alongside existing source-review and external
manifest bookkeeping. No main request, authorization retry, workbook source
reading or new reference/vendor original was performed. The existing manifest
records `(manual) nchembio.1836 full text` at the defining DOI; the source
review records the actual earlier publisher authorization failure. Those are
concrete availability records, not claims that the publication lacks a recipe.

The current two-event graph still has no sequencing terminal and retains an
uncovered `unreviewed_conditions` input. Selected probe labeling/click chemistry,
chemical pulldown and read-ending signals do not establish the complete
preparative capture/workup, RT, DNA adaptation, PCR or read arrangement in
this scoped pass. Sequencing the clicked RNA or inventing kit finishing would
misrepresent that boundary. The model remains unchanged and private.

Further work requires source-supported actual library preparation, without
inferring it from SCARLET/validation oligos or declaring unreviewed information
absent. The clicked Ψ-containing RNA retains its residue and backbone; neither
biotin attachment nor a downstream reported RT event physically deletes it.

## Production-library evidence from the deposited wild-type sample

🟢 The authors' GSE63655 record for WT_Pulldown_Rep1 (GSM1554813, SRX768620) describes two poly(A) selections and rRNA depletion, followed by N₃-CMC labeling, carbonate treatment, DBCO–PEG4–biotin conjugation and streptavidin capture. Its library description names 3′ dephosphorylation, T4 RNA ligase 1 linker attachment, reverse transcription, denaturing PAGE, CircLigase II circularization, cut-oligo annealing, BamHI linearization, PCR and final gel purification. The deposited run description gives 50-base single-end sequencing. [Deposited sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1554813)

🟡 The private diagram starts at the deposited circular cDNA intermediate. The local six-base duplex and resulting cDNA termini follow from the reported cut-oligo/BamHI operation and the enzyme recognition and cleavage site. The duplex view shows only the local binding window. [BamHI recognition and cut site](https://www.neb.com/en-au/products/r0136-bamhi)

The deposited sample delegates library construction to a modified iCLIP method without identifying a revision or listing the oligos. The contemporary König et al. detailed iCLIP protocol is a follow-up candidate. The defining CeU-seq Methods are still needed to establish the exact delegate, local changes, linker and primer ends, identifier structure and read geometry before treating the route as a complete schematic. [Candidate iCLIP original](https://doi.org/10.3791/2638)

The private workflow now carries the BamHI-opened cDNA into PCR and records the
subsequent gel purification as a physical selection. The representative
cleavage window is the available PCR-input view. Original primer orders,
occupied sites, and the complete library remain open.

## Deposited library endpoint — 2026-12-04

The gel-purified PCR product now carries the reported 50-base single-end read
for the selected WT pulldown sample. Its primer site and index acquisition remain
unassigned. The probe illustration and the selected circular-cDNA preparation
still show separate source-supported intervals while the defining Methods and
the modified iCLIP procedure remain open.
[Wild-type pulldown deposition](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1554813)

## Published site-call workbook review

The Springer MOESM158 workbook contains six visible sheets. The table
records their scope from the original workbook and the extracted columns.

| Worksheet | Contents |
| --- | --- |
| new ψ sites in rRNA | Transcript accessions, positions and replicate RT-stop-rate differences |
| ψ sites in human | Human transcript positions, stop-rate differences, regions and genes |
| PUS1 dependent ψ sites in human | Human positions and stop-rate comparisons between controls and the PUS1 knockout |
| Stress inducible ψ sites | Positions, stop-rate comparisons for control, hydrogen peroxide and heat shock, and response labels |
| ψ Sites in Mouse Brain | Mouse brain transcript positions, stop-rate differences, regions and genes |
| ψ Sites in Mouse Liver | Mouse liver transcript positions, stop-rate differences, regions and genes |

These sheets report site calls and analysis fields. They provide no ordered
library oligos or preparation steps. The other published supplement's
SCARLET and validation primers apply to separate assays. The defining full
Methods and the exact modified iCLIP procedural source remain required to
connect the upstream preparation to the production library. The König
protocol remains a candidate for the latter. No public sequencing reads
were sampled.
[Published MOESM158 workbook](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnchembio.1836/MediaObjects/41589_2015_BFnchembio1836_MOESM158_ESM.xlsx)
