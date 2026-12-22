# scEdU-seq — selected single-pulse preparation

Defining paper: [Quantifying DNA replication speeds in single cells by scEdU-seq](https://doi.org/10.1038/s41592-024-02308-4), 2024.

This note covers the single-pulse RPE-1 route matched to run SRR21016688. The 2026-12-20 review read the published Methods and Supplementary Tables 2 and 3. It also read the three originals that the Methods delegate to: the cited sortChIC adapter paper (Zeller et al. 2023, ref. 15), the Click-iT EdU imaging kit manual and the MyOne Streptavidin C1 manual. A 10,000-pair sample of the matched reads was checked. No missing-information claim is made.

Sources read:

- Published article, PMC11239516: Results line 54, Methods lines 150–188 and 202 (🟢).
- Supplementary Table 2: all 384 top and bottom adapter orders. Supplementary Table 3: RP1 and the 48 RPI orders (🟢).
- [Zeller et al. 2023, sortChIC](https://doi.org/10.1038/s41588-022-01260-3), published version: Methods steps 15–42 and Supplementary Note, Adaptor design (🟢). The bioRxiv preprint was fetched but not used.
- Click-iT EdU Imaging Kits manual MP10338 (revised 29 July 2011) and Dynabeads MyOne Streptavidin C1 MAN0008450 Rev. B.0. The study does not name a revision; these are standard vendor procedures (🟡 for the study lot).
- Illumina Adapter Sequences #1000000002694 v22, TruSeq Small RNA and Small RNA v1.5 sections.
- SRA/GEO record for SRR21016688 (GSM6447783) and ENA FASTQ, first 10,000 pairs.

The earlier capped passes (administrative reporting-summary and peer-review headers) are kept in the source-review record. No peer-review chemistry is used.

🟢 The selected cells receive10µM EdU15min, followed by trypsinization/PBS washing and75% ice-cold ethanol fixation. Short storage is−20°C up to24h; the longer storage-buffer branch is separate. Cells are BSA-blocked before in-situ50µl click reactions using the EdUClick647 kit, replacing azide647 with2mM azide–PEG3–biotin and adding6mM THPTA. Copper(I) is the catalyst, whereas azide–biotin becomes part of the labeled product. The Click-iT kit (MP10338, Table 3) supplies the copper as CuSO4 with a reducing reaction buffer additive; 20 µl of 100 mM CuSO4 per 500 µl cocktail. The study scales the reaction to 50 µl and does not print its own copper amount.

🟢 PBS washing and DAPI/BSA suspension/20µm filtering precede index sorting into384wells with5µl mineral oil. The selected well is explicit; other cells/wells are not silently discarded. ProteinaseK lysis55°C2h/80°C20min precedes NlaIII37°C4h/65°C30min.

🟢 Main176 specifies Klenow-based end repair37°C30min/75°C20min, AmpliTaq360/dATP A-tailing72°C15min, then T7-adapter ligation4°C20min→16°C16h→65°C20min. The adapter amount is retained literally as50nl of5mM. The adapter structure is assembled below from Table 2 and the sortChIC Supplementary Note.

**Apparent source formulation conflict:** main54 names Klenow and polynucleotide kinase; main176 lists both1.6nl and23.3nl entries as PNK reaction buffer, then refers to inactivation of both enzymes. The GEO construction protocol for GSM6447783 also names Klenow and PNK. The model draws both enzymes and records the printed conflict as a published discrepancy. Which buffer entry stands for the kinase is not stated. The drawn bottom-oligo ligation does not depend on the fragment 5′ phosphate.

**Apparent conflict with the cited adapter original:** scEdU-seq Methods line 176 prints 50 nl of 5 mM adapter. sortChIC Methods step 17 prints 50 nl of 5 μM adapter. The model keeps the scEdU-seq value in the conditions; the drawn molecules do not depend on it.

🟢 Indexed wells are physically pooled, the aqueous phase separated from mineral oil, and EdU-biotin DNA captured on MyOne StreptavidinC1. The vendor protocol binds biotinylated nucleic acid in 1 M NaCl B&W buffer and washes it two or three times. Noncaptured material has an unresolved physical fate. Heat95°C retrieves the non-EdU complementary strand; bead-associated EdU strands remain a separate unresolved fraction. This is not idealized quantitative label/capture specificity.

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

🟢 Main188 specifies NextSeq500/NextSeq2000 with 100 cycles for Read 1 (cell index and UMI) and 100 cycles for Read 2 (sample index). The matched run differs; see below.

## Forked T7 adapter (Table 2, sortChIC Supplementary Note)

🟢 Every Table 2 top oligo is a 6-base fork arm, a stem containing the T7 promoter and the RP1 site, CGATC, a three-base UMI, an eight-base cell index and a 3′ T. Every bottom oligo is 5′-phosphorylated and pairs the index, UMI and stem, leaving a 6-base fork. Well A1 is the drawn example:

```
top     GGTGATGCCGGTAATACGACTCACTATAGGGAGTTCTACAGTCCGACGATCNNNACACACTAT
bottom  /5Phos/TAGTGTGTNNNGATCGTCGGACTGTAGAACTCCCTATAGTGAGTCGTATTACCGGCGAGCTT
```

The sortChIC Supplementary Note labels the same design: fork, T7 binding site, RA5 site, three-base UMI and eight-base cell barcode. The earlier model counted a nine-base cell index; the ninth base is the constant 3′ T that pairs with the fragment dA. 🟡 The 3′ T pairs with the substrate dA and the bottom oligo's 5′ phosphate joins the substrate 3′ end. That strand later carries the bottom-oligo sequence that the reconstitution primer binds. 🟡 T7 transcription starts at the GG after TATA, so each RNA begins GG, then the RP1 site, CGATC, UMI, cell index and the adapter T before genomic sequence.

## Matched-run read layout and sample index

🟡 In 10,000 ENA read pairs from SRR21016688 (up to 151 bases per mate), 96% of Read 1 carry a Table 2 cell index at cycles 4–11 and 92% have T at cycle 12. Read 2 read-through shows A, the reverse-complemented index, NNN and the adapter/RP1 complement (2,011 of 2,070 read-through reads). Read 1 read-through past the RT-primer arm shows GTGGCC, the reverse complement of the RPI20 index, in about 1,200 reads. The model therefore assigns RPI20 to this run. Read 2 has no fixed prefix, consistent with a primer ending at the RT-primer arm.

**Published layout versus matched run:** the Methods report 100 cycles per mate and place the sample index on Read 2. The matched run has 151-base mates, and the RPI20 index lies between the RPIx arm and P7, outside both reads except by read-through. The model draws the matched run. The sequencing primers and the index read are not reported. The page shows the Illumina Small RNA Sequencing Primer as a compatible Read 1 primer. It also shows candidate Read 2 and index primers derived from the RPIx arm.

No method ancestry is asserted beyond the cited sortChIC adapters.

## Local adapter geometry

Published Methods (PMC11239516 lines 162 and 176) specify index sorting
and the joining of a T-overhang adapter to dA-tailed genomic fragments.
The graph separates sorted wells from material outside those wells and
checks a representative local T/A pair before the marked ligation bond.
The adapter stock is drawn whole from Table 2 well A1, and the ligated
strand carries the full bottom-oligo sequence. The share of fragments
ligated at both ends remains open.

## Klenow reconstitution primer contact

The Methods specify annealing the reconstitution primer to a constant
adapter region on the released strand. The printed 20-base primer matches
the Table 2 A1 bottom-adapter strand over its terminal 18 bases. Its two
5′ bases are outside that exact match and are drawn unpaired in the
conditional view. The earlier view derived a perfect contact from the
opposite adapter order. The revised view uses the printed bottom order
and carries its locally extended duplex through bead recovery into IVT.
The full released strand, annealing occupancy and final copy endpoint
remain open.
[Published article and Supplementary Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11239516/)


## The two processed reads in the genomic alignment

The authors’ pipeline at revision `a569f552` trims both demultiplexed mates with Cutadapt and supplies both trimmed files to BWA. The trimming patterns include small-RNA-library and index-adjacent motifs. These are computational recognition patterns. They do not assign the actual physical body of any selected oligo, the index read or the acquired cycles. The scEdU Methods report a 100-plus-100-cycle layout; the matched deposit stores up to 151 bases per mate (see above).

[Published scEdU-seq](https://pmc.ncbi.nlm.nih.gov/articles/PMC11239516/) · [Author trimming script](https://raw.githubusercontent.com/vincentvbatenburg/scEdU-seq/a569f55260f8d71443b5439a0b946f9bc1d399ee/raw_data_processing/2_trim.sh) · [Author mapping script](https://raw.githubusercontent.com/vincentvbatenburg/scEdU-seq/a569f55260f8d71443b5439a0b946f9bc1d399ee/raw_data_processing/3_map.sh)

## RNA copies and retained parental DNA

The T7 step now shows new RNA as a separate output from the original
adapter-bearing duplex. The reported TURBO DNase treatment takes the
old DNA before fragmentation of the RNA. The selected RNA fragment and
its cDNA retain the three-base UMI and the eight-base cell index. The
RPI20 primer adds the sample index during PCR.
