
## Historical kit contact and PCR stocks, 2026-12-04

The defining HAC-seq Methods name the NEBNext Small RNA Library Prep Set and specify the study's 60 °C, one-hour RT on independently processed MCF7 RNA samples. The period NEB E7300 Set 1 instruction manual v5.0 (May 2018), printed pp. 5, 7–8 and 18, supplies a conditional kit reference. Its default 50 °C RT is distinct from the study setting. [Defining Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7969016/) · [Historical NEB manual](https://s3.amazonaws.com/pr-journal/77pfw26.pdf)

The inferred views pair the manual’s `AGACGTGTGCTCTTCCGATCT` SR RT primer with the `rApp-AGATCGGAAGAGCACACGTCT-NH2` adapter, both on a selected attached RNA and on an excess free adapter molecule. This preserves the manual’s distinction between priming library RNA and diverting free adapter away from the next single-strand ligation. The reference PCR stock view shows the SR primer and Index Primer 1 as a vendor example, both with the printed terminal phosphorothioate bond. The study's exact kit revision, primer member, occupied PCR contacts, selected post-PCR recovery, and acquired index geometry remain open. No reads were sampled.

## Conditional vendor amplicon and library recovery

The 2018 NEB E7300 v5.0 manual §§6A–6C separates Monarch cleanup,
Bioanalyzer sizing and selection by gel, Pippin Prep or beads. The
private HAC-seq graph now follows these common stages, with the
sizing aliquot separate from the retained DNA. The paired primer
reference gives a conditional indexed amplicon and retains the
vendor's example index. The study's exact kit revision, choice of
size selection, fragment interval and native primer contacts remain
open.
[NEB E7300 v5.0, pp. 10–16](https://s3.amazonaws.com/pr-journal/77pfw26.pdf#page=12)

## Retained primer at reverse transcription

The HAC Methods names the NEBNext Small RNA Library Prep Set and specifies
a local 60 °C reverse-transcription incubation. In the E7300 May 2018
reference, the externally supplied SR RT primer is annealed before 5′
ligation. The graph tracks that same primer as a co-present member of the
retained RNA complex during reverse transcription. This is a material-view
split within one preparation. The actual study kit SKU and revision, the
index primer, native occupied sites, and post-PCR selection remain open.
No reads were sampled.
[HAC Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7969016/)
[E7300 May 2018 guide](https://s3.amazonaws.com/pr-journal/77pfw26.pdf)

## What the sequenced fragment measures

The analysis counts starts at position i+1 relative to depth at
i+1 to assess cleavage at position i. The selected downstream RNA
fragment has a 5′ phosphate and 3′ hydroxyl after cleavage. That
fragment can accept the adapters needed for sequencing. The
companion 5′ fragment has a damaged 3′ end. Uncleaved RNA can also
enter the library. The displayed kit contacts and size-selected
duplex are conditional E7300 references.

GEO pairs the native MCF7 HAC samples GSM4773229 and GSM4773230
with SRR12611936 and SRR12611937. Their SRA run statistics show
one populated, variable-length read per spot. The mean lengths
are 29.21 and 30.33 bases with standard deviations of 10.33 and
10.89 bases. GEO lists adapter trimming and quality filtering before
mature tRNA mapping. The repository records do not specify which
trimming happened before deposition or the number of cycles run.

[Defining Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7969016/) ·
[Study GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157682) ·
[SRA HAC_1](https://www.ncbi.nlm.nih.gov/sra/SRR12611936) ·
[SRA HAC_2](https://www.ncbi.nlm.nih.gov/sra/SRR12611937)

## Representative tRNA and kit chemistry — 2026-12-21

Sources read: Methods lines 77 and 85, Supplementary Table S1 and the GtRNAdb hg19 tRNA
FASTA ([hg19-tRNAs.fa](http://gtrnadb.ucsc.edu/genomes/eukaryota/Hsapi19/hg19-tRNAs.fa)).

🟢 Table S1 lists site tRA-ArgCCT1:32 on gene chr7.tRNA5-ArgCCT. GtRNAdb hg19 identifies
tRNAscan-SE gene chr7.trna5 as tRNA-Arg-CCT-4-1, a 73-nt gene body:

```
GCCCCAGTGGCCTAATGGATAAGGCATTGGCCTCCTAAGCCAGGGATTGTGGGTTCGAGTCCCATCTGGGGTG
```

🟡 Position 32 is the C of the GGNCU motif (G29 G30 C31 C32 U33) that the paper reports for
m3C sites. The schematic uses this tRNA as the representative RNA: cleavage at m3C32 leaves
a 3′ fragment from position 33 with a 5′ phosphate and 3′ hydroxyl, and a 5′ fragment 1–31
with a damaged 3′ end. Reads from the 3′ fragment start at i+1 = 33, which is what the
cleavage-ratio analysis counts. The 3′ CCA and other tRNA modifications are not drawn.

🟡 The Methods use the NEBNext Small RNA Library Prep Set following the manufacturer's
protocol, changing only the RT incubation to 60 °C for 1 h. Under the standard vendor
chemistry rule (2026-12-20), the adapters, RT primer, SR and index PCR primers and the
cleanup and size-selection options are drawn from NEB E7300 v5.0 as inferred. The index
member and the study's size-selection choice remain open.
