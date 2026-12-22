# TOP-seq

Defining DOI: https://doi.org/10.1016/j.molcel.2016.12.012

## Sources read and scope

🟢 `j.molcel.2016.12.012_PMC5291818.xml.txt`: Associated accepted manuscript NIHMS838518; mainDesign64, Methods153–177 and KeyResources333–361. Defining original inspected before linked references. Genomic labeling/adapter/click/Pfu/TOP/PCR and IonProton source order; A1/A2 exact sequences; TO leading-T discrepancy and unreviewed LNA/PS placement.

🟢 `1-s2.0-S1097276516308504-mmc5.pdf.txt` (published version of record, Molecular Cell 65:554–564.e1–e6, Cell Press “Article plus Supplemental Information”, read 2026-12-20): STAR Methods Key Resources, Steps 1–5 and read processing. Every oligo body matches the accepted manuscript. The published supplemental tables mmc2–mmc4 (Tables S2, S3, S5) are validation and analysis tables without library chemistry. The PMC NIHMS supplement aliases are superseded by these published files.

Capped pass: at most10minutes/3originals, published supplements preferred over associated-manuscript aliases where available. No linked-reference recursion, two-reader absence audit or finished-protocol promotion.

## Source chemistry and model

🟢 Source genomic DNA is sonicated to a 150–200 bp peak. eM.SssI/Ado-6-azide tagging (0.5–1µM enzyme, 200µM cofactor, 30°C1h) targets selected unmodified CpG cytosines. Proteinase K 0.2mg/ml55°C30min precedes GeneJet cleanup. Protein digestion is not physical removal.

🟢 End filling uses the named historical DNA End Repair Kit followed by GeneJet cleanup. Klenow exo−/0.5mM dATP37°C45min and75°C15min inactivation precede another cleanup. The partially complementary A1/A2 adapters are annealed and ligated with T4 DNA ligase22°Covernight;65°C10min and Zymo cleanup follow. A1 is `5′-P-GATTGGAAGAGTGGTTCAGCAGGAATGCTGAG-3′`; A2 is `5′-ACACTCTTTCCCTACATGACACTCTTCCAATCT-3′`. Their source bodies and A1 phosphate are modeled independently; complete fork/cohesive-end/junction assembly is unreviewed.

🟢 CuBr:TBTA/60–65%DMSO clicks an alkyne-U-bearing tethered oligo onto azide-tagged genomic DNA at45°C2.5or6h. DMSO dilution to<1% precedes Zymo cleanup. Source-known EP binding/Pfu proximity-driven synthesis uses95°C1min/65°C1min/72°C1min. Physical genomic DNA is not replaced by the new copy. The source says the detailed nonhomologous priming mechanism is not investigated; the model's explicit-coordinate complementary-region relation does not predict its register, template switching or complete first strand.

🟢 EP body is `TGTTACATCTGGTAGTCAGTCTCCAATAAATATAT` with custom LNA modifications; exact positions are unreviewed. Source allocates5µl of50µlTOPreaction to15cycle Maxima Hot Start PCR with63nt barcode fusion and45nt trP1-A2 primers, both described as phosphorothioated. The independent remainder is retained, with no assigned later fate. Zymo cleanup and MagJet~250bp selection precede actual single-end IonProtonPI sequencing. Sample-index bodies occur in KeyResources but the exact modified primer/backbone/run geometry is unassembled. No unannotated barcode is drawn as an established final polymer.

### Source TO discrepancy

🟢 Within the same associated original, Methods165 prints `5′-T(alkyneU)TTATATATTTATTGGAGACTGACTACCAGATGTAACA-3′`; KeyResources333–336 prints `5′-(alkyneU)TTATATATTTATTGGAGACTGACTACCAGATGTAACA-3′`. The former has an extra leading T. Both alternatives are preserved; neither is silently repaired or selected. Alkyne-U remains a modified nucleotide, not a nucleotide-free spacer. Published Figure S1 supports the model-copy interpretation. The disagreement and exact study modification positions remain unresolved. Any future affected schematic must show both source values and its choice/remaining uncertainty.

### Readout and linked sources

Computational trimming to70nt bacterial/165nt human reads and the ±3nt CpG call window are separate from physical sequencing cycles and exact priming geometry. Methylation estimates are fitted computational quantities, not chemical conversion yields. The associated TOP-seq design and Step 1 cite the earlier mTAG labeling component. The published Kriukienė et al. Results and Methods identify eM.SssI as Q142A/N370A and describe transfer of the azide-bearing side chain to DNA cytosine. The graph uses that catalyst identity with the TOP-seq conditions. The predecessor proceeds to DBCO–biotin conjugation and affinity capture. TOP-seq follows its own oligo tethering route. [Published mTAG original](https://www.nature.com/articles/ncomms3190) Ado-6-azide synthesis Masevicius2016 and historical kit/vendor originals remain direct pending targets. No recipe is inherited from RRBS, NOMe or matching endpoints.

## Supplement scopes and actual access barriers

The defining JATS numbers the PDF attachment1 and three XLSX attachments2/3/4, without captions mapping workbooks to supplemental tables. Main77/79 uses TableS1 for library characteristics; Methods195 identifies TableS2 as validation pyrosequencing oligos; Results/Fig5caption634 identifies DMR/gene/validation-result tablesS3–S6. Thus PDF/FigS1 is a relevant chemistry/priming target and TableS2 is relevant to validation oligos, but no unsupported claim is made that every workbook is an original chemistry table or that a numbered XLSX is TableS2. The other result-table contents remain uninspected.

## Actual access barriers and deferred originals

- https://pmc.ncbi.nlm.nih.gov/articles/instance/5291818/bin/NIHMS838518-supplement-1.pdf — PMC supplementary file; PMC 'Preparing to download' gate
- https://pmc.ncbi.nlm.nih.gov/articles/instance/5291818/bin/NIHMS838518-supplement-2.xlsx — PMC supplementary file; PMC download gate (not in the PMC Cloud bucket: licence TDM)
- https://pmc.ncbi.nlm.nih.gov/articles/instance/5291818/bin/NIHMS838518-supplement-3.xlsx — PMC supplementary file; PMC download gate (not in the PMC Cloud bucket: licence TDM)
- https://pmc.ncbi.nlm.nih.gov/articles/instance/5291818/bin/NIHMS838518-supplement-4.xlsx — PMC supplementary file; PMC download gate (not in the PMC Cloud bucket: licence TDM)

Manifest wording such as “probably redundant” is a fetcher hint, not an identity/equivalence conclusion. Exact inspected scopes above determine authority; ordinary deferred historical geometry is not an access failure.

## Validation

Protocol-owned `tools/chem.py` has a zero-argument graph, focused state/fate checks and the page. Earlier capped passes kept it private; see the 2026-12-20 review below.


## Bounded publication review — 2026-10-30

Known source contributors are now explicit: eM.SssI catalyst, Ado6azide donor, and BSA/buffer components from one actual TNB buffer allocation. BSA is not an independently invented fresh dose. Proteinase K is an actual catalyst rather than a condition-only label. Klenow A-tailing receives separate actual dATP; TOP extension receives actual dNTP. The actual Maxima master-mix allocation exposes produced polymerase, nucleotide and buffer components consumed together by PCR, with no fresh duplicate component stocks or invented formulation. These functional decompositions are inventory interfaces, not physical separation reactions. Original `pending` remains unchanged and uncovered: actual SI/table scope, TO Methods extra-leading-T versus KeyResources alternative, LNA/PS positions and full library/read assembly remain unresolved. The actual 5µL TOP aliquot and remainder remain separate. No occupied whole library or acquired read geometry was invented.

No additional originals were read or acquired during implementation. This capped pass accepts no missing-information claim and does not publish the graph.

## Local PCR primer matches

The key resources table prints both fusion primers. The selected EP-side and trP1–A2 primers have terminal matches of 23 and 22 bases, respectively, to the inferred complementary intervals. The model shows each contact separately in the TOP aliquot. The full connected substrate, LNA and phosphorothioate positions, and TO alternative remain open.

## Prepared DNA ends through cleanup

Methods Step 2 supports a selected blunt end-repaired duplex followed
by one 3′ dA overhang at each end. Both states retain the paired unknown
genomic insert through their respective GeneJet recoveries. The schematic
leaves the insert sequence, phosphate annotations and exact sealed A1/A2
junction open. The scope of this pass is the human genomic DNA route.
The historical kit instructions and chemistry supplement remain open.
[Associated author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC5291818/)

## A1/A2 adapter annealing

Methods Step 2 describes pre-annealing the two printed adapter oligos
before ligation. Their sequences support an inferred 13-base stem
with the A1 5′ phosphate and an adjacent A2 3′ T. That terminal T is
compatible with the genomic 3′ dA tail. The graph now carries one
annealed stock into ligation and leaves the sealed junction open.
[Associated author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC5291818/)

The full printed EP base order pairs to the shared TO 3′ interval in both versions printed in the article. The private panel keeps the disputed TO 5′ end outside that contact and leaves the LNA assignments and genomic extension register open.

Methods Step 2 places thermal inactivation of ligase before column recovery, so those operations now have separate states. The named ClaSeek K1351 guide concerns the independently prepared Ion PGM genomic comparator in this study. It does not specify the selected Ion Proton TOP library geometry. [ClaSeek Ion Torrent kit guide](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0012949_ClaSeek_Library_Preparation_Ion_Torrent_Comp_K1351_UG.pdf)

The human IMR90-4 R3 sample reports Ion Proton and a 165-base maximum
for the processed reads. The linked experiment is SRX2404555. The
deposition does not assign physical cycles or primer occupancy.
[Author-deposited human sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2419868)

The full archive XML for SRR5087290 records one variable-length read.
The 165-base limit describes processing of human reads. Figure 1 places
sequencing at the A arm on the barcode fusion primer. The inferred
library follows one EP-primed copy reaching A2, a founding trP1–A2
extension and the subsequent EP-side contact. The two printed barcode
orders bound a seven-base variable interval. The study-selected barcode,
its precise boundaries and the native priming and modification positions
remain open. [Associated manuscript, Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5291818/) · [Matched archive run](https://www.ncbi.nlm.nih.gov/sra/SRR5087290)

## Published model-copy comparison

Published Figure S1 documents the covalent tether in the model DNA and shows
copy products originating on either strand. Figure S2A measures distance from
the mapped read start to the nearest CG in the Brain-1 R1 example. The human
analysis in the associated manuscript (line 209) retains starts within three
bases of a reference CG. The selected IMR90-4 R3 archive lists a single stored
Ion Proton read (153.46 bases mean, 58.50 SD). The copied interval in the
diagram has unknown length. The native TO order, modification positions,
priming register and index acquisition remain open.
[Published Supplementary Information](https://ars.els-cdn.com/content/image/1-s2.0-S1097276516308504-mmc1.pdf) · [SRR5087290](https://www.ncbi.nlm.nih.gov/sra/SRR5087290)

## Version-of-record review — 2026-12-20

The published article (Cell Press mmc5) was fetched and read. It prints the same
two TO orders as the accepted manuscript: Methods Step 3 has
`5′-T(alkyneU)TTATATATTTATTGGAGACTGACTACCAGATGTAACA` and the Key Resources table has
`5′-(alkyneU)TTATATATTTATTGGAGACTGACTACCAGATGTAACA-3′`. This is a published
discrepancy. The page shows both values and the graph declares it. The model uses
only the shared 3′ interval that carries the EP contact; the extra T lies upstream
and does not change the drawn copy or the read.

Neither the version of record nor its supplements print the EP LNA positions or the
fusion-primer phosphorothioate positions. The page draws the unmodified base orders
and states that these positions are not drawn. No absence claim is made: no two-reader
gate has been run. The selected sample barcode, native priming register and
instrument mask also remain open. The STAR Methods read processing discards reads
shorter than 80 nt, trims adapters from the 5′ end and 33 nt from the 3′ end, and
cuts human reads to at most 165 nt.

With the version of record and published supplements reviewed, the `pending`
source item is modelled at the Ion Proton library, and the page carries the
completion marker. Its readout now follows the workflow.
