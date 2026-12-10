# scEdU-seq — selected single-pulse preparation

Defining paper: [Quantifying DNA replication speeds in single cells by scEdU-seq](https://doi.org/10.1038/s41592-024-02308-4), 2024.

This is a private, incomplete source-qualified model of the single-pulse RPE-1 route. It is not a complete reaction review, historical kit reconstruction or accepted missing-information audit.

The bounded source pass inspected published main54/150–188. The first supplementary PDF was a reporting summary, and a file-selection glob also opened the peer-review PDF header. These administrative documents consume two originals; the main consumes the third. The glob did not satisfy the intended before-open accounting for the peer-review header, but it was immediately recorded and no fourth original was opened. Published Table2/3 workbooks were deferred; their scraper pointers do not constitute reading or authorize adopting their sequences. No peer-review chemistry is used.

🟢 The selected cells receive10µM EdU15min, followed by trypsinization/PBS washing and75% ice-cold ethanol fixation. Short storage is−20°C up to24h; the longer storage-buffer branch is separate. Cells are BSA-blocked before in-situ50µl click reactions using the EdUClick647 kit, replacing azide647 with2mM azide–PEG3–biotin and adding6mM THPTA. Copper(I) is the catalyst, whereas azide–biotin becomes part of the labeled product. Exact historical kit copper formulation is unassembled.

🟢 PBS washing and DAPI/BSA suspension/20µm filtering precede index sorting into384wells with5µl mineral oil. The selected well is explicit; other cells/wells are not silently discarded. ProteinaseK lysis55°C2h/80°C20min precedes NlaIII37°C4h/65°C30min.

🟢 Main176 specifies Klenow-based end repair37°C30min/75°C20min, AmpliTaq360/dATP A-tailing72°C15min, then T7-adapter ligation4°C20min→16°C16h→65°C20min. The adapter amount is retained literally as50nl of5mM. The cell-barcode and UMI meanings are known, but exact adapter bases/windows are unassembled in this capped pass.

**Apparent source formulation conflict:** main54 names Klenow and polynucleotide kinase; main176 lists both1.6nl and23.3nl entries as PNK reaction buffer, then refers to inactivation of both enzymes. The graph records known Klenow and leaves the actual PNK addition/formulation unresolved. It does not silently replace a buffer entry with an enzyme.

🟢 Indexed wells are physically pooled, the aqueous phase separated from mineral oil, and EdU-biotin DNA captured on MyOne StreptavidinC1. Noncaptured material has an unresolved physical fate. Heat95°C retrieves the non-EdU complementary strand; bead-associated EdU strands remain a separate unresolved fraction. This is not idealized quantitative label/capture specificity.

🟢 The retrieved complementary DNA is primed while ramping0.1°C/s to20°C, using:

```
ATGCCGGTAATACGACTCAC
```

Klenow extension25°C45min/75°C20min and1:1 sample:AMPure cleanup/elution7µl precede MEGAscriptT7 IVT37°C12h. Main180's50mM dNTP value is retained literally. TurboDNase37°C15min precedes RNA fragmentation94°C2min, ice cooling/50mMEDTA and1:1RNAcleanXP cleanup/elution12µl. DNA digestion products are present until physical workup, rather than disappearing at the nuclease reaction.

🟢 Only5µl of the12µl RNA eluate enters RT; the remainder is explicit. The complete RT-primer pattern is:

```
GCCTTGGCACCCGAGAATTCCANNNNNN
```

The N6 portion is a random priming window, not an assigned UMI. Annealing65°C5min/ice precedes the single SuperscriptII addition and25°C10min→42°C60min→70°C20min. Both this external primer and the earlier Klenow primer are tracked as produced, co-retained same-tube components between annealing and extension, consumed as STRUCTURAL rather than re-added or assigned an intramolecular SELF_PRIMER role. RNaseA37°C30min precedes NEBNextUltraIIQ5 PCR with source RP1/RPIx, whose selected orderings are discussed below. The cycle program remains unassigned. Two separate0.8:1 sample:AMPure cleanups precede Qubit/Bioanalyzer QC.

🟢 Main188 literally specifies NextSeq500/NextSeq2000 with100cyclesR1(cell index/UMI) and100cyclesR2(sample index). This wording is retained as a limitation; no molecular read mask or index orientation is manufactured. The read spans/actual barcode widths need the directly linked published originals and full library assembly.

No method ancestry is asserted from matching T7/small-RNA handles. The cited adapter predecessor and kit originals are unreviewed. Source items remain open, not confirmed absent.

## Local adapter geometry

Published Methods (PMC11239516 lines 162 and 176) specify index sorting
and the joining of a T-overhang adapter to dA-tailed genomic fragments.
The graph separates sorted wells from material outside those wells and
checks a representative local T/A pair before the marked ligation bond.
Complete adapter bodies and the occupied reaction population remain open.

## Conditional PCR contacts in the RPE-1 library

Supplementary Table 3 prints RP1 and the RPI index-primer family.
The model uses RP1 and RPI1 as a paired reference, with RPI1's
six-base example sample index marked separately. The actual
sample-to-index assignment remains open.

The selected conditional strand contains a copy of the adapter
region transcribed from the Table 2 oligo. RP1's terminal 16 bases
pair to that copied region when reverse transcription reaches it.
The next view shows RPI1 pairing to the RT-primer arm after RP1
extension. The graph supplies the actual RNase-treated cDNA
preparation to PCR and keeps both contacts conditional on the
fragment and copying endpoints. This review leaves upstream adapter
assembly, exact preparation occupancy, sequencer acquisition and
the main Methods’ PNK formulation open.
[Published article and Supplementary Tables 2 and 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC11239516/#Sec25)

## Klenow reconstitution primer contact

The Methods specify annealing the reconstitution primer to a constant
adapter region on the released strand. The printed 20-base primer matches
the Table 2 A1 bottom-adapter strand over its terminal 18 bases. Its two
5′ bases are outside that exact match and are drawn unpaired in the
conditional view. The earlier view derived a perfect contact from the
opposite adapter order. The revised view uses the printed bottom order
and carries its locally extended duplex through bead recovery into IVT.
The full released strand, annealing occupancy and final copy endpoint
remain open. The Methods/Results PNK discrepancy still leaves the native
5′ phosphorylation state unassigned.
[Published article and Supplementary Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11239516/)


## Selected archive metadata

The RPE-1 FUCCI single-pulse replicate GSM6447783 matches paired NextSeq 500 run SRR21016688. Its RunInfo mean is 301 bases per spot. The Methods report 100 cycles per mate and label Read 2 with the sample index. Their analysis uses mapped read pairs while distinguishing sample and sequencing indexes. The sample-specific archive aggregate leaves the instrument recipe and exact index placement unresolved. [NCBI run](https://www.ncbi.nlm.nih.gov/sra/SRR21016688)


## The two processed reads in the genomic alignment

The authors’ pipeline at revision `a569f552` trims both demultiplexed mates with Cutadapt and supplies both trimmed files to BWA. The trimming patterns include small-RNA-library and index-adjacent motifs. These are computational recognition patterns. They do not assign the actual physical body of any selected oligo, the index read or the acquired cycles. The scEdU source reports a 100-plus-100-cycle layout, while the selected single-pulse deposit averages 301 stored bases per paired spot. The archive mean does not resolve that readout discrepancy.

[Published scEdU-seq](https://pmc.ncbi.nlm.nih.gov/articles/PMC11239516/) · [Author trimming script](https://raw.githubusercontent.com/vincentvbatenburg/scEdU-seq/a569f55260f8d71443b5439a0b946f9bc1d399ee/raw_data_processing/2_trim.sh) · [Author mapping script](https://raw.githubusercontent.com/vincentvbatenburg/scEdU-seq/a569f55260f8d71443b5439a0b946f9bc1d399ee/raw_data_processing/3_map.sh)

## RNA copies and retained parental DNA

The T7 step now shows new RNA as a separate output from the original
adapter-bearing duplex. The reported TURBO DNase treatment takes the
old DNA before fragmentation of the RNA. The selected RNA fragment and
its cDNA retain the three-base UMI and the nine-base cell index. A
separate sample index comes from the sequencing library primer class.
The printed PNK ambiguity and the difference between Methods cycles and
stored paired-read lengths remain unresolved.
