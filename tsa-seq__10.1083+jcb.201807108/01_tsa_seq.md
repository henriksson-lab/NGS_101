# TSA-seq — research notes

Each input and pulldown prep carries its own six-base adapter barcode from the adapter stock through the ligated precursor and copied library. The schematic preserves the corresponding region on possible original molecules in the PCR mixture. Exact barcode positions, members and acquisition cycles remain open.

Chen et al., *Journal of Cell Biology* (2018),
[doi:10.1083/jcb.201807108](https://doi.org/10.1083/jcb.201807108).

## Source read

- 🟢 Defining article and Materials and methods (PMCID: PMC6219710; JATS text twin
  Results 86–102, Materials and methods 226–262: TSA cell labeling, DNA isolation,
  fragmentation, dot blot, affinity purification, library preparation and sequencing).
- 🟢 KAPA Hyper Prep Kit technical data sheet KR0961 v2.15 (ENCODE-hosted copy), product
  description lines 136–165 and Table 2 (ER & AT reaction). The paper does not cite a
  sheet revision, so this copy describes the kit, not the exact lot used.

## What the assay records

🟢 Antibody-localized horseradish peroxidase creates short-lived tyramide-biotin radicals.
Their steady-state concentration decays away from the labelled nuclear compartment, and
DNA reacts directly with those radicals. Consequently the probability that a genomic
fragment carries biotin is a population-level function of cytological distance. There is
no proximity-ligation junction, spatial barcode or per-molecule distance value.

## Construct-changing steps

1. 🟢 Formaldehyde-fix (10 ml 8% PFA added to 40 ml culture, 20 min RT, glycine quench) and permeabilize
   (0.5% Triton X-100) cells, quench endogenous peroxidases with 1.5% H2O2 for 1 h, block,
   stain the chosen compartment marker with primary antibody (20–24 h, 4 °C) and an
   HRP-conjugated secondary (20–24 h, 4 °C), then perform tyramide-biotin signal
   amplification for 10 min (buffer B contains 8 mM tyramide-biotin stock diluted 1:5,000 with 0.003% H2O2, then is mixed with an equal volume of buffer A;
   conditions 2 and 3 add 50% sucrose, and condition 3 also DTT). A no-primary control was
   processed in parallel; it is not drawn as a separate branch. The defining demonstrations targeted SON-marked speckles and
   nuclear lamins.
2. 🟢 Lyse with SDS/proteinase K at 55 °C, reverse crosslinks in 0.2 M NaCl at 65 °C for
   20–24 h, phenol–chloroform extract, RNase A treat and ethanol precipitate DNA. Sonicate to 200–800 bp, with most fragments
   around 500 bp, and reserve 10% as input.
3. 🟢 Bind biotinylated DNA to Dynabeads M-270 streptavidin, wash stringently (W&B, TSE
   500 and TE washes; a later protocol used 55 °C W&B/Triton washes), digest the beads
   overnight with proteinase K in the presence of free biotin, phenol–chloroform extract
   and precipitate with glycogen carrier. The paper estimates only ~0.002–0.15% of
   ~500-bp fragments carry biotin, so the unbound fraction is mostly unlabelled DNA.
4. 🟢 Prepare both pulldown and input libraries with the Kapa Hyper Prep kit: blunt
   end and 3′ dA tail, ligate indexed adaptors with 6-nt barcodes, and amplify 8–16 cycles
   with KAPA HiFi polymerase. The native graph distinguishes the source-named end-repair, dA-tailing, ligation and PCR transitions; it assigns no additional post-ligation cleanup. The historical kit-sheet reading is not a fresh review of the study lot.

## Library and run

🟢 The inspected Methods name KAPA HyperPrep and six-base indexed adaptors. Native adapter and amplification-primer identities remain unassigned in this bounded model. The contemporary
[KAPA HyperPrep technical sheet](https://www.encodeproject.org/documents/1bca5eae-b9ce-4df0-b401-612924dc53a4/@@download/attachment/03_KAPA_Hyper_Prep_Kit_KR0961-TDSv2.15_final_24%20rxn_Reddy_GGR.pdf)
explicitly states that adapters are not included in the kit. Therefore the paper's
KAPA kit name cannot establish the indexed adaptor identity. The previous compatible Illumina shell has been removed; a kit name does not establish that native sequence.

The study-linked GEO record [GSM2157131](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2157131) describes the SON condition 1 HiSeq 2000 library. It confirms the KAPA Hyper Prep and six-base indexed adapter description for that sample. The record gives neither the selected adapter nor the amplification-primer sequences. The kit sheet describes the ligation of a 3′ dTMP adapter overhang to 3′ dA-tailed DNA and names several compatible adapter families. Its supplied PCR mix is designed for P5/P7 libraries, and the sheet also permits user-supplied primers for incomplete or custom adapters. These details establish the kit’s intended end geometry and amplification options. The original paper and the checked sample record leave the actual primer mix and adapter choice open.

🟢 Libraries were pooled and run for 101 cycles on HiSeq 2000, 2500 or 4000 instruments,
yielding 27–81 million 100-nt reads per sample. Acquisition mode and index cycles remain unassigned: neither single-end acquisition nor a six-cycle index read follows from those values. The reported TSA-seq score is the normalized pulldown
read density relative to normalized input read density across genomic windows.

## Open questions

- Adaptor supplier and sequences, amplification primers and any post-ligation cleanup
  used by the UIUC sequencing core (not identified in the inspected sources).
- Actual read mode and index-read cycles.
- No-primary control branch and staining conditions 1–3 are not drawn separately.


## Bounded native migration (2026-10-18, batch07)

Inspected 1 originals: Published PMC6219710 Methods222–260: TSA labelling conditions, isolation, fragmentation, affinity-purification original/modified procedures, library preparation and sequencing. Mandatory bundle scraper reviewed; large source-data workbook skipped by scraper, not interpreted as absence.

Local graph replaces shared endprep/endpoint defaults. Source condition1 and later modified all-at-once capture are procedural references with actual sample pairing unassigned. DNA/protein/carrier populations are independent. Physical extraction/washes,10%input split, binding/release, ER/dA/ligation and actual adapted PCR inputs are explicit. DNA-biotin and original/carrier fates remain unresolved; unstained cells are not discarded. Six-base physical sample-index feature is separate from unassigned index acquisition;101cycles/100nt does not establish single-end mode. BufferB concentrations precede equal-volume A mixing.

Deferred: Native study-lot adapters, ligation geometry, amplification primers and exact acquisition mask; Sample-to-capture-variant mapping; no-primary and other staining conditions remain separate undeclared routes; Historical KAPA sheet was not freshly reread and does not establish the study adapter supplier. This capped pass does not establish complete review or source-wide absence.

## Independent implementation correction (2026-10-18)

Confirmed source biotin originals are not computational spatial barcodes, matched10percentinput and90percentpulldown remain distinct, actual native adapted substrates feedPCR, and physical6nt adapterbarcode is not asserted as6cycle acquisition. Source101cycles/100nt reads stay qualified without SE/PE overassignment. Corrected a definite carrier continuity gap: independent glycogen present before endprep now persists in the pulldown A-tailed Scene instead of disappearing and reappearing afterligation. Originalbiotin/carrier/offtarget fates stay unresolved.

## Library QC and adapter-evidence follow-up

The defining library preparation Methods reports a high-sensitivity Bioanalyzer size check and a CFX Connect qPCR concentration measurement before pooling. The graph allocates analytical material separately for both matched libraries and carries their retained stocks to the sequencing pools. The source leaves these libraries’ pool and lane assignments open. The article's qPCR assay does not define the preceding library amplification oligos.

The kit sheet KR0961 v2.15, “Adapter Design and Concentration” and “Library Amplification,” permits multiple adapter suppliers and user-supplied primer mixes. The checked originals still do not identify the study's adapter or ordered primer set. The matched SON condition 1 pulldown is GSM2157131, SRR3538917. The matching ENA run record identifies single-end HiSeq 2000 acquisition for this sample. Trimming and the matched input run remain unverified. No reads were sampled. The specific adapter and primer assignments therefore remain open.
The published Methods report 8–16 KAPA HiFi cycles. The SON condition 1
pulldown record reports 8–15 cycles. The workflow retains the Methods
range for the study and leaves the exact count for the deposited library
unassigned. [Study sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2157131)
[Study sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2157131) · [ENA run record](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRR3538917&result=read_run&fields=run_accession,experiment_title,library_layout,instrument_model)

Both library branches now show the kit guide's compatible 3′ dTMP adapter end next to the study's dA-tailed duplex and carry the recovered ligation preparation into PCR after the guide's physical cleanup. The actual adapter polymers, index placement and sealed junctions remain open. [KAPA Hyper Prep KR0961 v2.15 technical data sheet](https://www.encodeproject.org/documents/1bca5eae-b9ce-4df0-b401-612924dc53a4/@@download/attachment/03_KAPA_Hyper_Prep_Kit_KR0961-TDSv2.15_final_24%20rxn_Reddy_GGR.pdf)

## Recovery after library amplification

The defining library Methods place library sizing and concentration
measurement after amplification. The KAPA Hyper Prep KR0961 v2.15 guide,
section 5, specifies SPRI recovery followed by transfer of the clear
eluate for library QC. The inferred handoff now carries the input and
pulldown PCR products through separate post-amplification recoveries.
Each retained eluate supplies its own analytical aliquots and pool
contribution. The study does not identify a size-selection option or
the exact guide revision used by the sequencing core.

## Matched input provenance and publication gate

The original GEO series identifies GSM2157133 as the input for both
SON condition 1 pull-downs. The linked reanalysis record identifies
SRR3538919 as the input run for SRR3538917 and SRR3538918. The private
readout now records that link. The ENA and SRA input run pages did
not return a readable layout in this pass. The original paper and the
checked KAPA guide also leave the study's ordered primers and adapters
open. The graph's publication check succeeds for the represented
roles, while the finished-page check still fails for lack of visible,
source-supported reaction sequence. No reads were sampled.
[Original GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE66019) ·
[Run mapping](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248644)

NCBI RunInfo now confirms that both SON condition 1 pulldowns
(SRR3538917 and SRR3538918) and their shared input (SRR3538919)
are single-end HiSeq 2000 runs averaging 100 deposited bases per
spot. The physical index cycles, lane assignments and ordered
primers remain open. No reads were sampled.
[Matched run records](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRR3538917%2CSRR3538918%2CSRR3538919)

The published library Methods (PMC6219710 JATS line 260) identify
the Bioanalyzer size determination and CFX Connect qPCR concentration
measurement. The graph shows each measurement on its allocated aliquot,
with the remaining stock available for pooling. The exact assay inputs
stay open. The visible reaction sequence gate still fails: the KAPA
guide supplies compatible end geometry, and the published Methods give
the barcode width, without specifying the ordered study adapters.


### Checkpoint 4360

The original library Methods put separate size and concentration measurements before equimolar pooling and HiSeq submission. The model carries the same pool into that handoff. The source does not identify a study-specific ordered primer or adapter sequence in the inspected sections.

Both amplified library branches now carry a paired, symbolic genomic
interior through cleanup, QC and sequencing submission. The depicted
copy remains separate from original biotin-bearing DNA. The original
specifies a six-base adapter barcode and leaves its placement on the
library unresolved in this model.


### Read-through evidence in the SON condition 1 libraries

The first 10,000 spots from each pulldown and the matched input were exported with
`fastq-dump -X 10000 --stdout`. All exported reads were 100 bases. An
exact string search found `AGATCGGAAGAGC` in 14 reads of SRR3538917,
5 of SRR3538918, and 22 of the input SRR3538919. The longer interval
`AGATCGGAAGAGCACACGTCTGAACTCCAGTCA` appeared in three reads per run
at varying offsets. The complete oligo, selected index, strand placement
and covalent junction remain open.

The exact run XML for both pulldowns and their shared input reports one
fixed 100-base stored read per spot on HiSeq 2000. The shared 31-base
sequence matches Illumina’s Read 1 trimming motif. Its recurrence at
different offsets in all three libraries supports an inferred local
adapter-side interval in the copied DNA of a short-insert subpopulation.
The drawing follows the read orientation and leaves the insert-to-motif
span and full adapter arm open. The reported 101 cycles, exact native
primer sites and any index acquisition are separate.

[Selected pulldown](https://www.ncbi.nlm.nih.gov/sra/SRR3538917) · [Second pulldown](https://www.ncbi.nlm.nih.gov/sra/SRR3538918) · [Shared input](https://www.ncbi.nlm.nih.gov/sra/SRR3538919) · [Illumina Read 1 trimming reference](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/CDIndexes.htm)

[Pulldown and input run records](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRR3538917%2CSRR3538918%2CSRR3538919)

## Inferred TruSeq single-index library (2026-12-20)

🟡 Under the 2026-12-20 rule for standard vendor chemistry, the schematic now draws the
indexed adapters as the Illumina TruSeq single-index Y adapter (universal strand with the
P5/Read 1 arm and 3′ dT; indexed strand with the Read 2 arm, a six-base index and the P7
complement) and the KAPA Library Amplification Primer Mix as P5 and P7 outer primers.
Evidence: the published Methods name KAPA Hyper Prep and six-base indexed adaptors; the
KAPA KR0961 v2.15 sheet lists TruSeq single-index adapters as compatible and describes its
primer mix as amplifying libraries flanked by P5 and P7; the archived Read 1 read-through
`AGATCGGAAGAGCACACGTCTGAACTCCAGTCA` is exactly the insert 3′ dA followed by the TruSeq
indexed-adapter arm (checked by the self-test). The KAPA sheet does not print its primer
sequences, so the drawn primers are the standard P5/P7 outer ends. The index member for
each library, the index-read cycles and lane assignments remain unassigned. The open
route starts at the dA-tailed pulldown DNA because the earlier capture steps change no
drawn sequence; they stay in the full preparation.
