# Excision-seq

Defining DOI: https://doi.org/10.1101/gr.174052.114

Bryan DS, Ransom M, Adane B, York K, Hesselberth JR (2014). High resolution mapping of
modified DNA nucleobases using excision repair enzymes. *Genome Research* 24:1534–1542.

## Sources read

- 🟢 Published article, publisher PDF (`user_excision_Genome_Res.-2014-Bryan-1534-42.pdf`,
  user download 2026-12-22) and the identical open-access PMC4158761 export (not an author
  manuscript): Results, Development of Excision-seq (Figure 1A–C), uracil applications,
  pyrimidine dimers (Figure 4A), Methods.
- 🟢 Published **Supplemental Methods** (`user_excision_Supplemental_Methods.pdf`, user
  download 2026-12-22, from the publisher supplement
  [gr.174052.114.DC1](https://genome.cshlp.org/content/suppl/2014/07/14/gr.174052.114.DC1)):
  Table 1 strains, Table 2 oligonucleotides, uracil pre-digestion and post-digestion library
  recipes, 5-fluorouracil libraries and pyrimidine-dimer libraries. All six pages read.
- 🟢 Bryan dissertation (CU Anschutz 2015), Chapter 2 and Table 2.2: the same recipes and
  oligos, used here only as a cross-check of the published Supplement.
- 🟢 SRA records SRR1015389 (GSM1243342, yeast predigestion) and SRR1015390 (GSM1243343,
  yeast post-digestion): single-end; instruments and read lengths below.

**Transcription hazard.** The `.txt` twin of the Supplemental Methods drops two bases from
JH1147 (`…CGGTCGATGTGACTGG…`). The rendered PDF page and `pdftotext -layout` both print
`…CGGTCGATGTGTGACTGG…`, as does dissertation Table 2.2. All fifteen Table 2 orders in the
module were checked against the layout extraction; the model uses the printed PDF.

## Oligonucleotides (Supplemental Table 2, verbatim; `*` = phosphorothioate)

PCR primers:

- JH0801 `CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT` — P7 arm + 13-nt 3′ end shared with Read 1
  (computed; identical to the Illumina single-read genomic PCR primer 2.1).
- JH1140 `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT` — P5 + full Read 1
  (computed: equals `illumina.TRUSEQ_P5_FULL`).
- JH1141 / JH1147 / JH1151 — P7 + `CGGT` + 6-nt window + index-read site. Computed windows
  {{= chem.index_window('JH1141') }}, {{= chem.index_window('JH1147') }} and
  {{= chem.index_window('JH1151') }}.

Adapters (preannealed pairs): JH0807/JH0808 (yeast predigestion), JH0813/JH0814
(E. coli sheared), JH0815/JH0816 (E. coli Excision-seq), JH0804/JH1139 (yeast
post-digestion, 5-FU and UV libraries). JH0805/JH0806 are listed but not assigned to any
library in the text; JH0805 is printed ending `GATC*` with no base after the
phosphorothioate mark (also in the dissertation). It is not used in the model.

How they interlock (computed by the module):

- JH0807 = Read 1 + 4-nt tag `ACTG` + `*T`; JH0808 begins `CAGT` (tag complement) and pairs
  over 18 nt, leaving a 3′ T overhang and an unpaired 19-nt arm
  (`GTTCAGCAGGAATGCCGAG`, the Illumina paired-end adapter 2 tail). JH0801 does not match that
  arm; it primes through its 3′ 13 nt next to the tag complement, and its P7 tail replaces the
  arm in the copies.
- JH0804 = Read 1 with the phosphorothioate before the 3′ T; JH1139 (`/5Phos/`) pairs over
  12 nt and leaves an 8-nt arm. JH1141/JH1147 pair across all 20 nt of JH1139.

## Routes modelled

1. **Predigestion uracil (yeast YJH516/YJH532).** HMW genomic DNA → 5 U UDG + 10 U
   “T4 Endonuclease IV” (NEB), 2 h 37 °C → released duplex fragments → T4 DNA polymerase
   (150 U), T4 PNK (50 U), 1 mM dNTPs, 30 min 20 °C → Klenow (15 U, Enzymatics) + dATP,
   30 min 37 °C → T4 Rapid DNA ligase (3000 U, Enzymatics), JH0807/JH0808, 15 min 15 °C →
   2% Size-select E-gel, 200–400 bp → PCR JH0801 + JH1140, Platinum Taq → AMPure XP → pooled
   for Illumina sequencing.
2. **Post-digestion uracil (yeast).** Bioruptor shearing (20 min, 30 s on/off, maximum) →
   the same end repair, A-tailing and ligation with JH0804/JH1139 → size selection → 5 U UDG +
   10 U T4 Endonuclease IV, 2 h 37 °C → PCR JH1140 + JH1147, Platinum Taq → AMPure XP → pooled.
   Strands carrying uracil are broken and cannot link both adapters; the intact strand is the
   PCR template. Broken DNA stays in the tube.
3. **Pyrimidine dimers (CPD shown).** UV-irradiated, alpha-factor-arrested yeast; 10 µg DNA
   + 10 µg UVDEΔ288, 2 h 30 °C → E. coli CPD photolyase (or A. thaliana 6-4 photolyase), 2 h
   room temperature under UVA → library “as above” with JH0804/JH1139 → ~400 bp gel fraction,
   AMPure → Phusion PCR JH1140 + JH1141 (CPD) or JH1147 (6-4pp) → pooled, HiSeq. The article
   states that UVDE cleaves upstream of the dimer and that the photolyase-repaired
   5′-dipyrimidine ends become read 5′ ends. Initial preparations used Trevigen UVDE and
   Vibrio cholerae / X. laevis photolyases; the page shows the later UVDEΔ288 recipe.

Not drawn separately (same route, other oligos): E. coli libraries (JH0813/14, JH0815/16),
5-FU libraries (JH0804/JH1139, primers JH1140 + JH1151), the 6-4pp library.

## Read layout and interpretation

- 🟢 Predigestion: Figure 1A — the modified base lies one base upstream of the 5′-most read
  position. 🟡 Read 1 from the Read 1 site first reads the adapter tag `ACTG` and the adapter
  T (computed from the oligos). SRR1015389 stores 31 bases per read; whether these were
  trimmed of the tag was not checked (no reads sampled).
- 🟢 Post-digestion: coverage reflects strands that survived digestion (Figure 1B); read
  starts are shearing ends. SRR1015390: MiSeq, single-end, 51 bases.
- 🟢 UV: the dinucleotide at read 5′ ends is analysed (Analysis of dipyrimidine data).
- 🟡 Read 1 and index read sequencing primers are inferred standard Illumina chemistry.
  The index read used for the JH1147/JH1141 libraries is not reported.

## Source discrepancies shown on the page

- Methods name MiSeq or HiSeq 2000; SRR1015389 (predigestion) is Genome Analyzer II.
- The Supplement prints JH0807/JH0808 and non-indexed JH0801/JH1140 for yeast predigestion;
  the SRA library-protocol text (shared across samples) says “Illumina Truseq adapters” and
  “barcoded Illumina Truseq primers”. The model draws the Supplement.

The main text and Supplement both print “T4 Endonuclease IV” (NEB) while Figure 1 labels the
step “UDG/EndoIV”. The printed name is kept; its catalogue identity is not resolved and no
error is claimed.

## Open questions

- Whether the deposited predigestion reads retain the tag and adapter T.
- Index reads and archive runs for the UV libraries were not reviewed.
