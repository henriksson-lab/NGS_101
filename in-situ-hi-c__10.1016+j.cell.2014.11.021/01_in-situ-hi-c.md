# in situ Hi-C

## 1. What it is

In situ Hi-C converts pairs of chromosomal loci held close together in a crosslinked
nucleus into chimeric DNA molecules whose two ends can be identified by paired-end
sequencing. The defining implementation moved restriction digestion and proximity
ligation into intact nuclei and used a four-base cutter for dense genome-wide sampling.

Defining paper: Rao *et al.*, “A 3D map of the human genome at kilobase resolution reveals
principles of chromatin looping,” *Cell* (2014),
doi:[10.1016/j.cell.2014.11.021](https://doi.org/10.1016/j.cell.2014.11.021).

## 2. Sources read

- 🟢 The PMC author manuscript, PMCID PMC5635824: Results, “In situ Hi-C methodology and
  maps,” and Experimental Procedures, “In situ Hi-C Protocol.”
- 🟢 Extended Experimental Procedures I.a.1 through the ENCODE transcription of the Rao
  supplement. ENCODE says it is a transcription and marks its own deviations; only the
  undeviated Rao procedure is used here.
- 🟢 Bounded pass 2026-10-17 (round 11): the published Cell article with its Extended
  Experimental Procedures (non-publisher course mirror carrying the Cell DOI and S-page
  pagination; `Rao-3D-map-human-genome-cell-2014-extended.pdf.txt` lines 6632–6802,
  section I.a.1 steps 1–70, and lines 6888–6890, I.a.10). This is the original behind the
  ENCODE transcription; the gated PMC supplement zip itself remains unread.
- 🟢 Published Cell Document S1 and Table S1 were retrieved directly below. The publisher
  document supplies the complete procedures and the workbook identifies the selected experiment.
- 🔴 The Rao procedure specifies an “Illumina indexed adapter” and Illumina PCR primers
  but does not identify a kit generation, index count, or oligo sequences.
- 🟡 Since 2026-12-20 the schematic draws the standard TruSeq single-index Y adapter
  and TruSeq-compatible P5/P7 enrichment primers as inferred standard vendor chemistry
  (see "Inferred TruSeq library ends" below). The HIC003 sample-index bases, index
  width and the actual primer stocks remain open.

## 3. Restriction digestion as a strand operation

🟢 MboI recognizes palindromic `GATC`: the top strand is cut as `5′-^GATC-3′`
and its paired strand as `3′-CTAG^-5′`.

The cuts occur at different coordinates on the two strands. Each product therefore has a
four-nucleotide 5′ `GATC` cohesive end. `lib/restriction.py` stores those two cut coordinates
and derives both product strands from them; the overhang is not copied into two independent
drawings.

🟢 The paper permits MboI or DpnII. The detailed procedure uses 100 U MboI at 37 °C for at
least two hours or overnight, then heat-inactivates it at 62 °C for 20 minutes.

## 4. Biotin fill-in and the contact junction

🟢 Klenow fills the recessed 3′ ends using dCTP, dGTP, dTTP and biotin-14-dATP. For one
orientation, the new top strand is `GATC`; for the other, the new bottom strand is `GATC`
when written 5′→3′. Each filled end therefore receives one biotin-dA.

🟡 Blunt ligation of two filled MboI ends produces the top-strand motif `GATCGATC`. This
is derived by `Digest.fill_in().junction`; the schematic does not carry a separately typed
junction sequence. The two biotins occur on opposite strands around the ligation boundary.

🟢 T4 DNA ligase acts for four hours at room temperature with slow rotation. Because the
nuclei remain intact, ends constrained near one another are favored over random DNA ends
in bulk solution.

## 5. Junction selection and library preparation

🟢 After proteinase K treatment and crosslink reversal, DNA is sheared to 300–500 bp and
size-selected. Streptavidin T1 beads capture molecules containing biotinylated ligation
junctions. On-bead end repair both repairs sheared ends and removes biotin from unligated
ends; Klenow exo-minus then adds 3′ dA.

🟢 An Illumina indexed adapter is ligated, and the library is amplified from the beads with
Illumina primers. The paper reports paired-end sequencing. The reads start at opposite
genomic ends of the sheared molecule, while the selected contact junction is internal.

## 5a. Step order from the published Extended Experimental Procedures

🟢 I.a.1 (lines 6632–6802) gives this order, now declared in the protocol graph:
lysis in 0.2% Igepal buffer and 0.5% SDS permeabilization at 62 °C quenched by Triton X-100
(steps 7–11); 100 U MboI (NEB R0147) overnight or ≥2 h, 62 °C inactivation (12–13);
Klenow fill-in with biotin-14-dATP and dCTP/dGTP/dTTP (14–15); T4 DNA ligase (NEB M0202)
4 h at room temperature (16–17); proteinase K/SDS 55 °C then NaCl 68 °C (18–19); ethanol
precipitation (21–25); Covaris LE220 shearing to 300–500 bp (26), transfer
with the vial rinse and a separate gel quality check (27); **double-sided AMPure XP
size selection before pull-down** (0.55×, then +30 µl; 28–36; optionally moved to final
amplicons for <2×10⁶ cells); MyOne Streptavidin T1 capture with 55 °C TWB washes (37–41);
on-bead end repair with T4 PNK, T4 DNA polymerase and Klenow, which also removes biotin
from unligated ends (43–44); Klenow exo minus dA-tailing (48–49); NEB Quick ligase with
3 µl “Illumina indexed adapter”, recording the sample index (53–55); 4–12 PCR cycles off
the beads with “Illumina primers and protocol (Illumina, 2007)”, optionally after 98 °C
release (60); bead removal and AMPure XP 0.7× plus a 70 µl re-cleanup (61–70).
Sequencing used MiSeq, HiSeq 2000 and HiSeq 2500 paired-end runs (I.a.10, line 6890).
Most of the data used 101-base mates (II.a.1). The analysis aligned the mates
independently and retained junction-crossing pairs with an unambiguous two-locus
assignment (II.a.1–2). The native index-read cycles remain unassigned.

Not inspected in this capped pass: the cited Illumina (2007) genomic-DNA sample-prep
guide, the gated PMC supplement zip, and dilution/variant sections I.a.2–I.a.9 beyond
headings.

## 6. Scope

This page is the Rao 2014 MboI in situ Hi-C workflow. Dilution Hi-C, single-cell Hi-C,
DNase Hi-C, Micro-C, capture Hi-C, HiChIP and later Hi-C 2.0/3.0 variants are distinct
protocols and are not silently folded into it.

## Bounded library-ligation review — 2026-12-03

Rao Extended Experimental Procedures I.a.1 steps 43–55 describe on-bead
end repair, Klenow exo-minus dA-tailing and ligation of an indexed Illumina
adapter. Its PCR section cites Illumina 2007. The historical *Preparing
Samples for Sequencing Genomic DNA*, part 11251892 Rev A, Fig. 2 and
pp. 11–12, specifies ligation after dA-tailing. Those sources support an
inferred compatible adapter 3′ dT. The workflow shows both opposing insert dA ends and the inferred local A/T
ligation junctions. The retained PCR copies carry both local terminal
bases and the contact junction. The outer arms and exact primer orders remain open.
Rao specifies the native cleanup and bead-bound PCR route.
[Illumina 11251892 Rev. A comparator](https://studyres.com/doc/22186796/preparing-samples-for-sequencing-genomic-dna)

No public reads were sampled.

### Recovery after library amplification

The [Rao et al. Extended Experimental Procedures](https://web.stanford.edu/class/gene211/pdfs/Rao-3D-map-human-genome-cell-2014-extended.pdf), steps 54 and 60–70, place indexed adapter ligation before PCR. In the main
route PCR copies the bead-bound library. The T1 beads are then removed by
magnet and the amplified supernatant is transferred into two successive
AMPure XP workups. Step 60 also describes a pre-PCR heat release and
magnetic removal for inhibitory bead lots. The graph follows the main route.
The preparation record leaves the actual bead lot and whether this alternate
was used for library HIC003 open.

## Published procedure and original sequencing candidate, 2026-12-19

Cell’s Document S1 contains the full Extended Experimental Procedures
and both supplemental data sections. Section I.a.1 step 32 places the
degraded RNA and short DNA in the second size-selection supernatant,
which is discarded before Tris elution and streptavidin T1 capture.
The stated RNase A treatment is in the separate 3D-FISH assay. Its
probes in Table S5 identify optical validation loci. The sequenced
contact library comes from the biotin-tagged DNA route.
[Rao et al., Document S1](https://ars.els-cdn.com/content/image/1-s2.0-S0092867414014974-mmc1.pdf)

The published Table S1 identifies HIC003 as standard in situ Hi-C from
GM12878, biological replicate 1, using MboI and bio-dATP. It records
486,848,169 sequenced pairs. The matching original records identify it as
GEO GSM1551552, BioSample SAMN03203268, experiment SRX764938 and run
SRR1658572 on a HiSeq 2000. The sample’s GEO preparation summary gives
8–12 PCR cycles and 400–600 bp for the final library including adapters.
The paper describes a 4–12-cycle range in its general method.
The diagram uses the HIC003 range for the selected preparation. Its
submitted library description places the purified library on the
flow cell for cluster generation. The instrument field identifies the
HiSeq 2000 for this run.
[Cell Table S1](https://ars.els-cdn.com/content/image/1-s2.0-S0092867414014974-mmc2.xlsx)
· [Original GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1551552&targ=self&view=full&form=text)
· [ENA experiment metadata](https://www.ebi.ac.uk/ena/browser/api/xml/SRX764938?download=false)

The original series README directs readers to each experiment’s SRA
record for the paired FASTQ data and points to Table S1 and the sample
records for the preparation. The separate merged-nodups archive is a
post-alignment and post-duplicate-filtering product. Those records leave
the sample sheet and any presubmission clipping open.
[Author GEO series README](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63525/suppl/GSE63525_OVERALL_README.rtf)

Document S1, step 54, directs the operator to record the sample-index
combination when adding the adapter. The deposited GM12878 run does
not identify that record or its selected oligo. The 2015 record titled
`SanbornRao-2015-HIC003` instead describes Hap1 and links SRX1341873.
The 2016 `RaoHuntley-2014-HIC003` record identifies GSM1551552 as
its input reanalysis sample. Its generic later instrument list adds no
original acquisition information to the matched HiSeq 2000 record.
[Rao et al., Document S1](https://ars.els-cdn.com/content/image/1-s2.0-S0092867414014974-mmc1.pdf)
· [2015 Hap1 record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1909123)
· [2016 GM12878 reanalysis](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2360313)

After the second post-PCR AMPure selection removes residual short
products, the wash is removed and the retained library is eluted in
Tris. The transferred liquid is the preparation that proceeds to the
flow cell. [Rao et al., Document S1, steps 66–70](https://ars.els-cdn.com/content/image/1-s2.0-S0092867414014974-mmc1.pdf)

The ENA run specifies a 202-base spot with forward and reverse reads
starting at positions 1 and 102. The archived layout is two 101-base
genomic reads and has no separate index read. This identifies the
deposited read lengths and leaves the instrument’s index acquisition
open. NCBI counts 486,848,169 spots with mates, matching the paper.
[ENA run layout](https://www.ebi.ac.uk/ena/browser/api/xml/SRR1658572?download=false)
· [NCBI RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRR1658572)

The paper’s section II.a.1 describes alignment without read trimming or
quality filtering. The archive leaves preprocessing before submission or
loading unverified. NCBI identifies the original submitted files as
`HIC003_R1.fastq.bz2` and `HIC003_R2.fastq.bz2`. Both require restoration
from cold storage. The ENA paired FASTQs are available as archive
exports. Adapter retention in the submitted copies remains unverified.
[NCBI submission metadata](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=1104673&rettype=full&retmode=xml)
· [NCBI original file inventory](https://locate.ncbi.nlm.nih.gov/sdl/2/locality?acc=SRR1658572)
· [Rao et al., Document S1](https://ars.els-cdn.com/content/image/1-s2.0-S0092867414014974-mmc1.pdf)

Step 60 directly delegates the PCR protocol to Illumina’s 2007
*Preparing Samples for Sequencing Genomic DNA Using the Genomic DNA
Sample Prep Oligo Only Kit*, part 1003492 Rev. A. The recovered original
lists Genomic Adapter Oligo Mix 1000521 and PCR Primer 1.1 and 2.1
(stocks 1000537 and 1000538) on page 5. Page 11 identifies the vendor
adapter’s 3′ dT for ligation to a 3′ dA-ended insert. That provides a
reference for the inferred local dA/dT contact on the indexed route.
[Illumina document 1003492 Rev. A](https://web.archive.org/web/20150511051555id_/http://support.illumina.com/content/dam/illumina-support/documents/myillumina/ee4267b1-4dc8-4692-b7db-ac55b8637de3/genomic_dna_sample_prep_oligoonly_1003492_rev_a.pdf)

The vendor PCR on page 15 uses Phusion High Fidelity PCR Master Mix
with HF Buffer and the two named primers. The master mix is inferred
for the illustrated Hi-C workflow from the explicit procedure citation.
Rao specifies the local changes to the reaction, starting from the
washed T1 bead-bound library, using 4–12 cycles and purifying the
amplified supernatant with AMPure. Page 15 describes the reference
kit’s 18-cycle PCR and column-based cleanup. Step 54 specifies a
separate indexed adapter without giving its stock or bases. The
vendor guide leaves the orders and binding sites on that indexed
construct open.
[Rao et al., Document S1](https://ars.els-cdn.com/content/image/1-s2.0-S0092867414014974-mmc1.pdf)

### HIC003 adapter read-through

The ENA paired gzip exports for SRR1658572 yielded the first 100,000
spots from HTTP byte ranges 0–16,777,215 of each mate. Both mates carried
matching spot IDs and 101 bases, with no additional trimming in this
check. Search each read for the full reverse complement of the opposite
TruSeq sequencing primer after the first 20 bases. Require both matches
in the same spot, at the same offset, with exactly reverse-complementary
preceding inserts. Four successive groups of 25,000 spots yielded 2,
1, 0 and 6 matching pairs. The nine inserts span 24–66 bases, and none
contains the expected MboI contact motif GATCGATC.
[ENA file report](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRR1658572&result=read_run&fields=run_accession,library_layout,fastq_ftp,fastq_bytes,submitted_ftp&format=tsv)

Six Read 1 tails continue after the primer complement through the same
eight-base word `GACCTAAC` into at least four bases of reverse-complement
P7. Seven Read 2 tails extend the P5 overlap by 12–25 bases beyond the
primer-complement interval. Spot 94879 spans both full P5 and P7
intervals with a 24-base insert. These observations support TruSeq-compatible
adapter read-through on a short-insert subset. The occupied primer sites,
physical arms on the intended contact library, and acquisition of the
eight-base word as an index read remain open.

## Inferred TruSeq library ends — 2026-12-20

Following the project decision that standard Illumina adapters and primers need no
exact study revision, the final library is drawn with the standard TruSeq single-index
arms, all marked 🟡 inferred:

- Adapter: TruSeq Universal Adapter `{{= illumina.TRUSEQ_P5_FULL }}` (3′ dT) annealed through
  its 12-base stem to the 5′-phosphorylated indexed strand
  `{{= illumina.CANONICAL_ARM_READ2 }}` + i7 + `{{= illumina.P7_RC }}`, as printed in Illumina
  Adapter Sequences 1000000002694 v00 (TruSeq LT section). Rao step 54 names only
  “an Illumina indexed adapter”. The i7 is kept as an
  {{= insitu_hic.INDEX_PLACEHOLDER_NT }}-position placeholder with an `unknown` feature;
  the HIC003 read-through word `GACCTAAC` at that position is a read observation, not an
  assigned index.
- Ligation: the dA-tailed bead-bound insert (steps 48–49) meets the adapter 3′ dT;
  both strands keep their unpaired distal forks until PCR.
- PCR: inferred TruSeq-compatible P5 primer `{{= illumina.TRUSEQ_P5_FULL }}` and P7 primer
  `{{= insitu_hic.P7_PRIMER }}`. `PCRGeometry.exact` places both on the ligated strand.
- Readout: TruSeq Read 1, Index 1 and Read 2 primers land on the drawn library. The
  index read is declared unassigned because the archive reports only two 101-base mates.

Published discrepancy (declared in the graph and shown on the page): step 60 cites the
2007 Oligo Only guide, whose Primer 2.1 (`CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT`, Hodges et
al. 2009 Table 1, PMC2990409) serves the non-indexed Genomic Adapter. Its 3′
`CTCTTCCGATCT` cannot extend on a TruSeq indexed arm. The model uses primers that match
the indexed adapter; Rao may cite the guide for the PCR procedure only.

Remaining open: the HIC003 index member and width, whether an index read was acquired,
and the primer stocks used. A sample sheet or index-read FASTQ for SRR1658572 would
resolve the i7 interval.
