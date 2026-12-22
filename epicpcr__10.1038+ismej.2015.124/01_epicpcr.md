# Massively parallel sequencing of single cells by epicPCR links functional genes with phylogenetic markers

Defining publication: https://doi.org/10.1038/ismej.2015.124.

## Molecular distinction and scope

🟢 epicPCR links an environmental cell's functional gene to its16S phylogenetic marker by compartmentalized overlap-extension PCR. This local model follows dsrB–16S, not the distinct synthetic barcode–16S control branch. Retention in polyacrylamide hydrogel is source-declared qualitative behavior; no diffusion, occupancy, specificity or recovery calculation is implied.

## Sources inspected

- Published article PMC4737934, Methods: bead formation/lysis, emulsion fusionPCR, nested blockingPCR and sequencing; Results/ Figure1 linkage overview.
- Published supplement `ismej2015124x1.pdf`: SupplementaryMethods, TablesS2/S4/S5. Rendered original printed page18 (PDFpage19) checked for primer colours and C3 modifications.
- Published `ismej2015124x2.pdf`: supplement index/README only. It identifies locations, not molecular evidence.

## Step-by-step and oligos

🟢 Model begins with source-prepared lysed cells in polyacrylamide beads. Emulsion fusionPCR contains F1 and R2 at1µM each and a limiting10nM R1–F2′ bridge. The functional product's added16S homology supports subsequent extension onto the16S template. Actual genomes/landing coordinates are unassigned; a source bridge sequence does not establish complete pairing against an unknown substrate.

🟢 TableS2 dsrB-F1: `GTGTAGCAGTTACCGCA`; dsrB-R1_519R: `GWATTACCGCGGCKGCTGTGCCTSAAYATGTGYGGYG`. Degenerate IUPAC segments are retained as source placeholders, not a selected concrete allele.

🟢 After fusion, emulsions are broken, aqueous material transferred and DNA purified with AMPure. NestedPCR uses forward/reverse0.3µM and3.2µM of each blocking primer. TableS4 oligos are:

- i_dsrB-F3: `ACACGACGCTCTTCCGATCTYRYRVAGVATSGCGATRTCGGA`
- U519R-block10: `TTTTTTTTTTGWATTACCGCGGCKGCTG/3SpC3/`
- U519F-block10: `TTTTTTTTTTCAGCMGCCGCGGTAATWC/3SpC3/`

🟢 Blockers carry3′ three-carbon spacers, not3′ phosphate or extension-capable DNA ends. Their suppression of unfused material is a source-declared design. The model neither computes polymerase competition nor removes DNA merely because it is blocked. Reaction products remain until physical purification. qPCR chooses nestedPCR cycle count; cleaned products then undergo TableS5 Illumina adapterPCR and purification.

🟢 YRYR is sequence-diversity sequence, not a UMI. TableS5 numbered reverse primers carry sample indices. The environmental branch has no modelled cell barcode: physical gene–16S fusion supplies the linkage. MiSeq2×250bp is source-declared.

## Deferrals and component ancestry

Full bead-formation/lysis route, all exact primer pools, qPCR aliquot details, selected sample index, complete fusion products and read-primer landing remain unassembled. No missing-information claim is accepted. Main Methods explicitly attributes the blocking design to Wetmur2005 and Turchaninova2013, with C3 modification and Cradic2004 rationale. This supports a component-level methodological ancestry candidate, not wholesale reagent/recipe inheritance. No import from SiC-seq's different agarose chemistry.

## Completion and verification

Private incomplete source-local graph. Required source inventory explicitly retains unassembled full-strand chemistry; a valid local reaction contract does not establish source-review completion. Mandatory primer scraper was run against fetched sources and relevant hits checked in originals. No two-reader missing-information pass has been completed.

## Model rebuild (2026-12-20)

The earlier hold asked for the actual reaction allocations. The model now
follows Supplementary Methods printed pp. 2–3: the bead emulsion is
aliquoted into PCR tubes, cycled and pooled; EDTA, ether/ethyl acetate
extraction and modified AMPure XP purification follow; a separate qPCR
aliquot with 0.5X SYBR Green I chooses the nested cycle number (analytical
branch); four 25 µL nested replicates with the C3-blocked 519 primers are
pooled and purified; four adapter-PCR replicates with PE-PCR-F and one
PE-PCR-XXX primer are pooled and purified; an E-Gel aliquot confirms size;
barcoded samples are pooled equimolarly with 20% PhiX for MiSeq 2 × 250
with an 8-base barcode read. Each replicate array is drawn as one
representative reaction plus the other replicates, allocated before
cycling and pooled after it.

🟢 Table S5 (rendered page 19 inspected): PE-PCR-F is `{{= chem.PE_PCR_F }}`,
the full Illumina PE PCR Primer 1.0. Each PE-PCR-XXX is P7, an underlined
9-base barcode and the 37-base PE Read 2 sequencing-primer site (PE PCR
Primer 2.0 layout). Its last 31 bases are the i_E786R tail; the last 20
bases of PE-PCR-F are the i_dsrB-F3 tail.

🟡 The fused strand is assembled from the primer sequences: dsrB-F1, the
dsrB interval with the i_dsrB-F3 site, the copied dsrB-R1 site, the copied
519R (519F) junction, the 16S interval with the E786R site, and the copied
1492R site. Interval lengths are arbitrary placeholders. The index-read
primer is not reported; it is inferred as the reverse complement of the PE
Read 2 site. The source reports an 8-base barcode read while the Table S5
barcodes are 9 bases; the page states both. Which barcode each sample used
is not reported.

The main article PMC4737934 is the published ISME J version (open access).

