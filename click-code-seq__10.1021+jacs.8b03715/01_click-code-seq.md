# Click-code-seq

Wu, McKeague and Sturla (2018), *Nucleotide-Resolution Genome-Wide Mapping of Oxidative DNA Damage by Click-Code-Seq*. [Defining article](https://doi.org/10.1021/jacs.8b03715)

## Selected yeast library handoff

The defining study's GEO sample GSM3061025 identifies the specimen as *Saccharomyces cerevisiae* BY4741. The Supplemental Methods describe transfer of the single-stranded DNA supernatant into a first indexing PCR with P5-uni and one of P7-index01–03. SPRIselect cleanup yields the material for a separate Q5 PCR with Pr-P5-2nd and Pr-P7-2nd. The study also reports another SPRIselect cleanup, a Tapestation size check, and a 150-base single-end MiSeq acquisition. [Study sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3061025) · [Author-posted Supporting Information, yeast genomic DNA methods and Figure S7](https://www.academia.edu/50081376/Nucleotide_Resolution_Genome_Wide_Mapping_of_Oxidative_DNA_Damage_by_Click_Code_Seq)

🟢 Table S1 prints Pr-P5-2nd as `AATGATACGGCGACCACCG` and Pr-P7-2nd as `CAAGCAGAAGACGGCATACG`. 🟡 The private graph derives their inward-facing annealing sites from the ends installed by P5-uni and the P7 indexing primer family. The six-base sample index and yeast insert/code interior are symbolic. [Supporting Information, Table S1](https://www.academia.edu/50081376/Nucleotide_Resolution_Genome_Wide_Mapping_of_Oxidative_DNA_Damage_by_Click_Code_Seq)

## Adapter and indexing contacts

The 12 written bases of the L-P7-c arm pair to the end of L-P7, leaving the five random bases on the L-P7-c 5′ end. The preview shows the local adapter pair and marks the phosphorylated genomic end. The occupied genomic bases and splint member remain open. [Supporting Information, Table S1](https://www.academia.edu/50081376/Nucleotide_Resolution_Genome_Wide_Mapping_of_Oxidative_DNA_Damage_by_Click_Code_Seq)

```
{{scene: chem.lp7_adapter_scene()}}
```

The private indexing model reconstructs the released strand, with P5-uni's nine-base 3′ arm spanning the first eight L-P5-azido bases and the lesion-site propargyl-dG. A separate reference shows the P7 primer's terminal arm annealing to the Vent copy. The two successive copies give a representative indexed duplex for checking the Q5 contacts. Actual occupied Q5 sites remain open. The preview continues through the post-Q5 cleanup and the reported MiSeq endpoint. The eight copied locator bases occupy the first eight read cycles in the authors' reported analysis. The physical sequencing primer and specific sample index choice remain unresolved. [Supporting Information, yeast library construction and read analysis](https://www.academia.edu/50081376/Nucleotide_Resolution_Genome_Wide_Mapping_of_Oxidative_DNA_Damage_by_Click_Code_Seq)

The yeast Supplementary Methods mention both biotin-modified L-P5-azido and L19-azido in one sentence. Table S1 gives the biotinylated L-P5 order, which the model uses as the conditional capture molecule. GEO extraction metadata names L19-azido. The GEO sample annotation leaves the actual per-sample reagent assignment open. [GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3061025) · [Supporting Information](https://www.academia.edu/50081376/Nucleotide_Resolution_Genome_Wide_Mapping_of_Oxidative_DNA_Damage_by_Click_Code_Seq)

The bounded recheck used the browser-readable published supplement, sections S5–S7, Figure S7 caption and Table S1, and the cached GEO sample extraction metadata. The mandatory scraper found no local extracted original in the source cache. The browser-readable Table S1 supplied the checked orderings. The defining full text, physical lesion and bead-ligation stages, and applicable historical vendor instructions remain open. No study reads were sampled.

The cached published ACS supporting information now verifies the yeast
method on pp. S6–S7 and the Table S1 adaptor orders. After T4 PNK
treatment and washing, the pre-annealed L-P7 duplex enters ligation on
the beads. The magnetic partition after heat recovery supplies the
single-stranded library supernatant for the first indexing PCR.
The exact ligating genomic end and the composition of the bead
remainder remain open. [Published Supporting Information](https://doi.org/10.1021/jacs.8b03715.s001)

## Bead capture and 5′ end preparation

The published yeast Methods (pp. S6–S7) and Fig. S7 distinguish heat
denaturation, capture of the biotinylated strand, washing, and ATP-dependent
T4 PNK phosphorylation before L-P7 ligation. The private workflow now
connects those operations from the click-labelled preparation and
carries the representative 5′-phosphorylated strand through the
post-PNK wash into the adapter ligation. The unbound DNA and washes
are separate physical fractions. The local genomic–adapter alignment,
earlier lesion-marking reactions, sample index and exact sequencing
primer remain open. No reads were sampled.
[Published Supporting Information](https://doi.org/10.1021/jacs.8b03715.s001)

Figure S7 (p. S16, steps 7–9) places the attached adapter upstream of the
tagged genomic strand and depicts the opposite strand as a separate splint.
Table S1 and the yeast Methods (pp. S5–S7) identify the pre-annealed L-P7 /
L-P7-c reagent and place T4 PNK before ligation. The preview marks the
inferred L-P7 3′ hydroxyl to genomic 5′ phosphate seal on the selected
bead-associated product. Heat release retains the seam on the selected
library strand while leaving splint carryover and other products unassigned.
[Published Supporting Information](https://doi.org/10.1021/jacs.8b03715.s001)

## Installing the locator at a reporter site

The yeast Methods direct the reader from preblocked genomic DNA to
the supplement's Steps I–III. In the private schematic, Fpg and APE1
process a selected 8-oxoG site. Therminator IX adds a single
3′-O-propargyl-dG opposite C and stops extension, as shown in the
separate Figure S1 benchmark. The yeast route then uses the biotin-tagged
L-P5-azido to form the triazole junction at the modified terminus.
Purified DNA from that reaction enters the existing denaturation
and bead capture steps. The schematic leaves exact genomic occupancy,
early extraction conditions and the details of the post-click
purification open. [Published Supporting Information, Steps I–III,
yeast Methods and Figures S1 and S7](https://doi.org/10.1021/jacs.8b03715.s001)

## Yeast DNA preparation before lesion marking

The published yeast library method and Fig. S7 show DNA extraction,
Covaris shearing, APE1 treatment of pre-existing abasic sites, ddNTP
blocking with the reported polymerase, and Monarch purification before
lesion excision. The private workflow now carries the recovered
preparation into the lesion-marking step. The Roche kit instructions
and exact occupied blocking sites remain open.
[Published Supporting Information](https://doi.org/10.1021/jacs.8b03715.s001)

After L-P7 ligation, the yeast protocol washes the beads twice, resuspends
them in water and heats the suspension. It then pellets the beads immediately
on a magnetic rack and transfers the single-stranded library supernatant.
The graph follows these separate preparations through to Vent indexing.
[ACS Supporting Information, p. S7](https://ndownloader.figshare.com/files/12533270)

### Read 1 starts at the copied locator

The published yeast Methods put the locator in the first eight cycles.
The standard TruSeq Read 1 primer matches the modeled indexed duplex and
starts immediately before those eight bases. The lesion-associated base
follows the locator. The contact is a reference calculation, and the
original run oligo and sample index assignments remain open.
[Published supporting information, pp. S7–S8 and Table S1](https://doi.org/10.1021/jacs.8b03715.s001)

### Delegated yeast genomic DNA extraction

The yeast Methods name Roche's DNA Isolation Kit for Cells and Tissues.
The matching kit manual, catalogue 11814770001, version 09 (September 2017),
pp. 12–13, describes lysis and protease treatment, RNase treatment,
precipitation of protein, transfer of the DNA-bearing supernatant, and
alcohol recovery of genomic DNA. The graph follows these preparations
into the study's Covaris shearing step. The paper does not name its kit
revision or specify how its antioxidants were allocated within individual
kit operations, so the kit-derived steps are inferred.
[Roche kit manual, pp. 12–13](https://www.sigmaaldrich.com/deepweb/assets/sigmaaldrich/product/documents/195/967/11814770001.pdf#page=12)

The study's second BY4741 replicate, GSM3061026, links to BioSample
SAMN08773084 and SRA experiment SRX3832355, corroborates the MiSeq platform,
and records trimming eight 5′ bases during alignment. This is post-acquisition
processing of the locator interval. Its record repeats the P7-index1–3 primer
family without identifying the assigned member. The original SRR6879696 run XML identifies one fixed 151-base stored read on MiSeq.
The sequencing plan retains the supplement's reported SE150 acquisition
and records the archive value separately. The physical cycle and index
masks remain open.
No reads were sampled.

[Study BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA445275) · [GEO replicate](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3061026)

[NCBI run metadata](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX3832355)

Supporting Information p. S7 places TapeStation size verification before
MiSeq loading. The private workflow carries the size readout and the
retained library into the loading step and keeps the aliquot used by
the instrument on the analytical branch. Loading amount and exact
cycle mask remain open.
[Published Supporting Information](https://doi.org/10.1021/jacs.8b03715.s001)

🟡 The source Table S1 provides both short Q5 primers for the second PCR. The graph checks both contacts directly on the same conditional indexed duplex recovered from the preceding SPRIselect cleanup. Its scope is the represented copied family; native product distribution remains open.

## Source follow-up

The selected yeast replicate GSM3061026 names 1× ThermoPol buffer in the Vent exo− indexing reaction. The graph records it as a condition of the first PCR, before the distinct Q5 amplification. The sample deposit supports this component independently of the precise physical read-primer geometry. [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112212).

### Checkpoint 3740 source follow-up

Wu’s 2019 ETH thesis places the yeast study in Chapter 2 and names Appendix B as a detailed Click-code-seq library-preparation protocol. The library item viewed here exposes front matter. The actual appendix and its applicability to the 2018 yeast preparation remain to be checked. NCBI RunInfo for PRJNA445275 independently corroborates the selected GEO sample and the other two BY4741 replicates, all single-end MiSeq runs with 151 mean deposited bases per spot. [ETH thesis 26118](https://www.research-collection.ethz.ch/server/api/core/bitstreams/fe0b5a2c-bab8-40ca-93f3-b5f677f1b61b/content) [NCBI RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA445275)

### Reference index read contact

🟡 The source PCR orders place the six-base P7 index next to the standard TruSeq Index 1 contact. The diagram checks this contact on the same duplex as the locator-bearing Read 1 contact. A physical index interval in the library leaves the acquired Index 1 role and the selected index member unresolved. The ACS full article and the ETH thesis appendix remain open source items. [Published Supporting Information](https://doi.org/10.1021/jacs.8b03715.s001)

## The retained genomic contact window

The published supplement's Table S1 prints a five-position random arm
on L-P7-c. The private page now assigns one corresponding unknown
five-position genomic window to the selected yeast strand. That same window
passes through the ligated product, released first strand and indexed
duplex. The local lesion-side contact is still shown before denaturation.
The actual genomic bases and occupied splint member remain open.

The first eight bases are removed before alignment. The strand-facing end
of the mapped read supplies the lesion coordinate. The candidate six-base
P7 index interval is a physical feature of the library, with its member
and acquisition unassigned. The supplement reports SE150 and the matched
archive stores single reads of 151 bases.
[Published Supporting Information](https://ndownloader.figshare.com/files/12533270?format=pdf) · [SRR6879696](https://www.ncbi.nlm.nih.gov/sra/SRR6879696)

## Published article and publisher SI (read 2026-12-20)

The user supplied the JACS article (`user_click_code_seq_ja8b03715.pdf`) and the publisher
Supporting Information (`user_click_code_ja8b03715_si_001.pdf`). `tools/scrape_primers.py`
was run on the source directory.

- 🟢 Article body ("Labeling and Amplifying 8-oxoG in DNA", yeast genome paragraph,
  Figure 1): Fpg/APE1 excision to a one-nucleotide gap with 3′ OH, Therminator IX fill-in
  with 3′-O-propargyl dGTP, Cu(I) click ligation of the 5′-azido code, Vent exo− bypass of
  the triazole; for yeast BY4741 DNA, APE1 pretreatment and ddNTP blocking, streptavidin
  capture of biotinylated strands, T4 PNK, adapter ligation (Figure S7), indexing and
  amplification, Illumina MiSeq (about 2 million reads). The library procedure itself is
  delegated to the SI.
- 🟢 Every Table S1 oligo in the publisher SI matches the copy used earlier (L-P5-azido,
  L-P7, L-P7-c, P5-uni, P7-01/02/03, Pr-P5-2nd, Pr-P7-2nd). No new discrepancy.
- The held item `library_completion` is discharged. The page now uses the shared
  graph workflow and sequencing readout and carries the completion marker. The
  per-replicate P7 index member and the index read remain unreported and are shown
  as the printed whitelist and an unassigned Index 1 role.

No further paper is needed for the drawn route.
