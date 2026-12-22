# PLAC-seq — research notes

Defining source: Fang *et al.*, [10.1038/cr.2016.137](https://doi.org/10.1038/cr.2016.137).

## Evidence used

- 🟢 PLAC-seq means Proximity Ligation-Assisted ChIP-seq.
- 🟢 Crosslinked nuclei undergo restriction digestion, biotin fill-in and proximity ligation before chromatin shearing.
- 🟢 Immunoprecipitation after ligation enriches contacts anchored at the chosen protein or histone mark; biotin selects contact junctions for paired-end library construction.
- 🟢 The selected H3K27ac sample record describes end repair, dA addition and Illumina adapter ligation after fragmentation. Restriction-end fill-in and proximity ligation create the contact junction. [GEO GSM2295898](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2295898)
- 🟡 The recovered historical PCR guide and matched ENA run descriptor support reference stock roles and nominal archive mate spans. Native adapter stock, index assignment, occupied sequencing sites and actual instrument cycles remain open.

## Published Data S1 (round 2026-10-17-breadth-first-15)

Sources read: published PMC article text (PMC5143423, lines 1161–1174, Fig. 1A legend
line 1169) and the published Supplementary information obtained from the
nature.com ESM links (the PMC copies sit behind the download gate): Data S1
"Methods & Materials" (`41422_2016_BFcr2016137_MOESM56_ESM.pdf`, text lines 1–73) and
Table S1 (`..._MOESM55_ESM.xlsx`). The bioRxiv preprint 10.1101/074294 is superseded and
was not used for this pass.

- 🟢 Fixation: 1% methanol-free formaldehyde, 15 min RT, quenched with 0.2 M glycine.
- 🟢 In situ proximity ligation "similar to" in situ Hi-C (Rao et al. 2014): 0.5–5 M
  cells lysed (0.2% IGEPAL), 0.5% SDS at 62 °C 10 min, quenched with Triton X-100;
  100 U MboI in NEBuffer 2, 2 h at 37 °C; MboI inactivated at 62 °C for 20 min;
  fill-in with 15 nmol each dCTP, dGTP, dTTP and biotin-14-dATP and 40 U Klenow,
  1.5 h at 37 °C; ligation at RT in 1.2 mL with 4000 U T4 ligase, 1% Triton X-100 and
  0.1 mg/mL BSA (duration not printed).
- 🟢 ChIP: nuclei pelleted, lysed in RIPA, sonicated on a Covaris M220 (75 W, 10%
  duty, 200 cycles/burst, 10 min, 7 °C), cleared at 14,000 rpm; pre-cleared 3 h with
  Protein G Sepharose; ~5% saved as input; 2.5 µg H3K27ac (ab4729) or H3K4me3
  (04-745) or 5 µg Pol II (ab817) antibody overnight; BSA-blocked Protein G beads 3 h;
  washes RIPA ×3, high-salt RIPA ×2, LiCl ×1, TE ×2; RNase A, proteinase K reversal at
  65 °C; phenol/chloroform/isoamyl alcohol and ethanol precipitation.
- 🟢 Biotin pull-down and library construction follow the in situ Hi-C protocol except
  20 µL MyOne Streptavidin T1 beads (instead of 150 µL) and a qPCR-chosen minimal
  PCR cycle number. No adapter or index oligo is printed in Data S1; the end-processing
  and adapter steps live in the cited Rao et al. 2014 protocol. The follow-up below records what that original establishes.
- 🟢 Read processing: paired-end reads, each end mapped separately with BWA-MEM (mm9),
  uniquely mapped (MAPQ > 10) cis pairs kept, ends within 500 bp of an MboI site,
  Picard duplicate removal. Read lengths are not stated in Data S1.
- 🟢 Table S1 sheet 2 lists 4C-seq validation primers (TruSeq-tailed); they belong to
  the 4C comparison, not to the PLAC-seq library.

## Open questions

- Library construction after pull-down (end repair, dA-tailing, adapters, index PCR):
  the kit stock and exact index assignment remain open after checking the cited Rao et
  al. procedure. Since 2026-12-20 the arms and primer sites are drawn as inferred
  standard TruSeq chemistry (see the last section).
- The matched run descriptor gives nominal archived mate spans. Actual
  acquisition cycles and pre-submission clipping remain open.

## Protocol boundary

The order is defining: PLAC-seq ligates in intact nuclei before shearing and ChIP. HiChIP remains a separate named protocol.

## Local chemistry ownership migration — 2026-10-18

Re-read the published Data S1, Methods & Materials, text lines 13–73. Ran the
bundle oligo scraper and checked its scope: its printed sequence hits belong to
Table S1's 4C validation assay, not the PLAC-seq endpoint. This migration reads one
original; the linked Rao method and GEO run metadata remain deferred.

The local graph now owns the library PCR and read plan. Data S1 lines 57–61
establishes library amplification with a qPCR-selected minimum cycle count, while
its adapter/primer/enzyme choices are delegated. The unknown PCR geometry is
attached to the actual adapter-bearing pre-PCR substrate. It is not inferred from
the final product. Unknown roles retain unknown molecular lengths. The former
canonical dual-index TruSeq endpoint has been removed: neither adapter sequence
nor index layout is selected by platform convention. The paired-end plan stays
explicit with unassigned primers and cycle counts. Existing branch fates and the
warned delegated-library transition remain in place. This resolves recipe
ownership; it does not complete source review or establish published absence.

## Molecular population display correction (2026-10-18)

The two filled locus ends now occupy separate Scene rows before proximity ligation. The true ligated A–B product and later library segment order remain intact. This implementation-only correction reuses the original migration source scope; no additional originals were read and no new chemistry or missing-information conclusion is asserted.


## Delegated library construction and visible reaction sequence

Re-read Fang et al. Data S1, lines 18–30 and 57–61, and the original
[Rao et al. Extended Experimental Procedures](https://web.stanford.edu/class/gene211/pdfs/Rao-3D-map-human-genome-cell-2014-extended.pdf),
section I.a.1 steps 37–60 (local text lines 6724–6788). The scope is
biotin capture and subsequent library preparation, with Fang's own bead
volume and qPCR-selected cycle count. Rao specifies on-bead end repair
with T4 PNK, T4 DNA polymerase and Klenow; 3′ dA-tailing with Klenow
exo-minus; and ligation of an indexed Illumina adapter with Quick Ligase.
The schematic records these transitions separately. Rao step 60 references
Illumina's 2007 *Genomic DNA Sample Prep Oligo Only Kit* guide, part 1003492
Rev. A. The source check below reviews the recovered revision. The study’s exact
adapter stock, index assignments, PCR binding sites and acquisition remain open.

The defining Data S1 specifies MboI, biotin-14-dATP during fill-in, and T4
proximity ligation. The fill-in diagram draws two separate blunt duplex
ends. The next step draws the representative derived `GATCGATC` junction
and marks the biotin-dA on opposite strands around the seal. The genomic
flanks are paired placeholders. These are restriction-derived bases rather
than an assigned library adapter sequence.

The delegated [Rao procedure, section I.a.1 steps 55–60](https://web.stanford.edu/class/gene211/pdfs/Rao-3D-map-human-genome-cell-2014-extended.pdf)
recovers the adapter-ligated contacts on T1 beads, washes them, and
resuspends the beads in Tris before direct PCR. The schematic now shows
that physical handoff and carries the internal biotinylated contact mark
into the dA-tailed state. Rao also describes an optional heat release
after step 59 for interfering bead lots. Fang's Data S1 reports a changed
bead volume and a qPCR-selected PCR cycle count, and gives no reason to
assign that optional release to these samples. The exact adapter ends
and sealed adapter–contact junction remain open.

The bead-bound product of the delegated indexed-adapter ligation retains
the paired contact DNA and its internal biotinylated junction. The
workflow carries that contact through the washes to the PCR input.
The adapter stock strands and the outer sealed junctions remain open.

## PCR source identity and cleanup

Rao step 60 cites the 2007 Illumina *Genomic DNA Sample Prep Oligo Only
Kit* guide, part **1003492 Rev. A**. The recovered original names Phusion
HF master mix, PCR Primer 1.1 (1000537) and PCR Primer 2.1 (1000538) on
printed pp. 5 and 15. The schematic labels Phusion as inferred through
Rao’s delegated PCR. The guide uses Genomic Adapter Oligo Mix 1000521 and
18 cycles. Rao uses an indexed adapter and changes the PCR input and cycle
count. Fang selects its own amplification cycle count by qPCR. The study’s
indexed adapter order and occupied primer sites remain open.
[Illumina 1003492 Rev. A, original PDF](https://web.archive.org/web/20150511051555id_/http://support.illumina.com/content/dam/illumina-support/documents/myillumina/ee4267b1-4dc8-4692-b7db-ac55b8637de3/genomic_dna_sample_prep_oligoonly_1003492_rev_a.pdf)

The documented delegated cleanup in Rao steps 61–70 transfers the PCR
solution off the T1 beads, then binds the amplified library to AMPure XP,
washes it and elutes it in Tris. The schematic now shows the discarded
T1 beads separately from the later AMPure cleanup fractions. [Rao
Extended Experimental Procedures, section I.a.1](https://web.stanford.edu/class/gene211/pdfs/Rao-3D-map-human-genome-cell-2014-extended.pdf)

## Pre-cleared ChIP input and immunoprecipitation

The defining Data S1 (published MOESM56, lines 38–48) separates
Protein G pre-clearing, saving an input control, overnight antibody
binding, and subsequent capture on a fresh supply of BSA-blocked
Protein G beads. The workflow now makes those handoffs explicit
for the H3K27ac route and keeps the H3K4me3 and Pol II alternatives
identified. Pre-clearing rejects and immunoprecipitation washes have
separate physical fates.
[Defining paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC5143423/)

The delegated library workup now shows the initial AMPure capture, then the ethanol wash and Tris resuspension before a second treatment with fresh beads to remove traces of short products. The final Tris eluate goes to sequencing. Native primer contacts remain unresolved. [Fang et al., Data S1](https://doi.org/10.1038/cr.2016.137) · [Rao et al., Extended Experimental Procedures I.a.1, steps 61–70](https://doi.org/10.1016/j.cell.2014.11.021)

## Adapter interfaces and matching sample

The H3K27ac sample's extraction protocol independently reports end repair,
dA addition and Illumina adapter ligation. Rao I.a.1 step 54 names an
indexed Illumina adapter, so the dA/dT ligation inference also applies to the
bases copied into the sequencing library. The series identifies the HiSeq
4000 and links the H3K27ac sample to SRA experiment SRX2059713. The sample
record does not select an adapter, give its stock sequences, or map the index
into the final construct.
[GEO sample GSM2295898](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2295898) ·
[GEO series GSE86150](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE86150)

The matched ENA experiment lists one HiSeq 4000 paired-end run, SRR4081395.
ENA lists two archive-generated mate FASTQs and gives no submitted-file
link or library trimming record. The selected GEO record and Data S1
describe mapping and pair filtering. No raw reads were sampled in this
source pass.
[ENA experiment SRX2059713](https://www.ebi.ac.uk/ena/browser/view/SRX2059713)

## Retained H3K27ac library and current source scope

Data S1 separates the post-ligation nuclei pellet from its supernatant before RIPA lysis and shearing. The retained material passes through pre-clearing, then H3K27ac antibody binding and Protein G capture. After crosslink reversal, streptavidin selects biotin-bearing DNA. The delegated Rao procedure then removes biotin from unligated ends during on-bead end repair. The open diagram follows one internally biotinylated GATCGATC contact through those separations and leaves the amount and fate of any other bead-bound material unresolved. [Fang et al. Data S1, PLAC-seq procedures 1–3](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fcr.2016.137/MediaObjects/41422_2016_BFcr2016137_MOESM56_ESM.pdf) · [Rao et al. I.a.1 steps 37–47](https://web.stanford.edu/class/gene211/pdfs/Rao-3D-map-human-genome-cell-2014-extended.pdf)

The local dA/dT adapter contacts are inferred from dA-tailing followed by indexed Illumina adapter ligation. The same local interfaces flank the copied GATCGATC contact after PCR. The two inferred junctions and the copied genomic contact are carried through AMPure recovery into the graph’s paired-end library. The native outer adapter strands, actual sample index, read-cycle allocations and occupied sequencing primer sites remain open. [Rao et al. I.a.1 steps 48–70](https://web.stanford.edu/class/gene211/pdfs/Rao-3D-map-human-genome-cell-2014-extended.pdf) · [Selected H3K27ac sample GSM2295898](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2295898)

The open route shows the PCR solution leaving the T1 beads and follows the kept
products through both AMPure captures. Rao’s second capture removes traces of
short products before the final two washes and Tris elution. The selected
PLAC-seq fragment-size distribution remains open. [Rao et al. I.a.1 steps 61–70](https://web.stanford.edu/class/gene211/pdfs/Rao-3D-map-human-genome-cell-2014-extended.pdf)

All four publisher supplements have been recovered. Figure S1 documents the ChIP enrichment and replicate comparison. Figure S2 shows locus-level result comparisons with 4C and ChIA-PET. Table S1’s printed primers belong to the separate 4C validation. Data S1 describes the native preparation shown. [Published Figure S1](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fcr.2016.137/MediaObjects/41422_2016_BFcr2016137_MOESM53_ESM.pdf) · [Published Figure S2](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fcr.2016.137/MediaObjects/41422_2016_BFcr2016137_MOESM54_ESM.pdf)

Fang’s 2019 dissertation identifies chapter 3 as a reprint of the 2016
article. Its supplementary methods agree with the published Data S1 on
the reduced streptavidin-bead input and the qPCR choice of library
amplification cycles. The chapter leaves the study-specific adapter and
primer assignments open.
[Fang dissertation, §3.7, printed pp. 187–190](https://web.archive.org/web/20240916222324id_/https://escholarship.org/content/qt4926j7s2/qt4926j7s2_noSplash_371397206dda41be241932206dcc832b.pdf)

## Nominal archive spans and the period adapter comparison

ENA run SRR4081395 identifies GSM2295898_r1, the 2.5-million-cell mouse
H3K27ac replicate 1. The graph carries its eluted library to the HiSeq
4000. Its paired-end spot descriptor puts forward
and reverse application reads at positions 1 and 102 in a nominal 201-base
spot. These coordinates yield nominal archive spans of 101 and 100 bases.
The aggregate archive count is 34,678,543,257 bases in 172,729,727 spots,
or about 200.77 bases per spot. The archive descriptor therefore supplies
neither a fixed length for every pair nor the instrument acquisition cycles.
It describes only the two application reads. [ENA run XML](https://www.ebi.ac.uk/ena/browser/api/xml/SRR4081395)

The matched GEO record names CASAVA 1.4 and the authors' PLACseq repository.
Data S1 describes independent BWA-MEM alignment followed by paired filtering.
Neither record specifies adapter removal before submission or the clipping
rules used to generate the deposited reads. The linked GitHub repository
returned 404 through the public API, and an exact-path Wayback index lookup
returned no captures. Subsequent bounded sampling via NCBI SRA recovered
the first 4,096 spots and spots 1,000,001–1,004,096 for this paired library.
Mate 1 ranged from 75 to 101 bases in the first slice, and mate 2 was
100 bases throughout. Both mates ranged from 56 to 101 bases in the
second slice. Neither slice contained the tested 16-base TruSeq read-through
motifs. One read from the second slice contained the reverse-complemented
P5 motif, with no recognizable adjacent Read 1 primer motif. This single
match leaves the terminal junction unassigned.
[GEO sample GSM2295898](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2295898)
[NCBI SRA run SRR4081395](https://www.ncbi.nlm.nih.gov/sra/SRR4081395)
[Authors’ original analysis repository](https://github.com/r3fang/PLACseq)

Illumina Adapter Sequences #1000000002694 v01, February 2016, pp. 17–19 and
34–35, distinguishes TruSeq LT/v1/v2 pre-indexed ligation adapters, TruSeq
HT pre-indexed ligation adapters and the older Multiplexing kit, which
assigns the index through PCR. These documented families share common P5
and P7 termini despite distinct index layouts. Rao step 54 names an
indexed Illumina adapter at ligation, but gives no family, SKU or index.
The comparison explains why the PCR-only indexed kit is a weaker candidate
and why a matching vendor stock is still needed to assign the Fang library’s
physical ends. [February 2016 Illumina original, Eurofins mirror](https://eurofinsgenomics.com/media/802404/illumina-adapter-sequences.pdf)

Hodges et al. 2009, Table 1, prints the Illumina genomic DNA orders for the
two primer names in 1003492 Rev. A, Primer 1.1 (part 1000537) and Primer 2.1
(part 1000538). The February 2016 Illumina guide independently prints both
orders on p. 33 for the legacy, unindexed Genomic DNA kit. Primer 1.1 equals
the published TruSeq LT universal
adapter sequence. Primer 2.1 has 22 exact initial bases in common with the
reverse complement of the vendor’s LT Index 1 arm. The next base is C in
Primer 2.1 and A in the reverse-complemented arm. This comparison establishes
the reference orders and their sequence differences. The indexed adapter
and PCR orders used for this H3K27ac library remain open.
[Hodges et al. Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC2990409/) · [Illumina Adapter Sequences, pp. 19 and 33](https://eurofinsgenomics.com/media/802404/illumina-adapter-sequences.pdf)

### Original mate inventory and recovery of the contact DNA

NCBI identifies `H3k27ac.25M.R1.rep1.fastq.bz2` and
`H3k27ac.25M.R2.rep1.fastq.bz2` as the original pair for
GSM2295898/SRR4081395. Its run statistics give means of 100.39 and 100.38
bases with standard deviations of 1.85 and 1.98. Anonymous access to the
original file objects returned HTTP 403, so no native mate contents were
opened in this review. The stored lengths leave the acquisition cycles
and clipping history open. [NCBI experiment package](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=3053920&retmode=xml)

Data S1 treats the washed ChIP material with RNase before proteinase K
and crosslink reversal. In the published route, the aqueous phase
carries the released contact DNA into ethanol precipitation before
streptavidin capture. The archived experiment lists two possible
purification routes, so its metadata leaves the executed cleanup for
this sample open. [Published Data S1, pp. 2–3](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fcr.2016.137/MediaObjects/41422_2016_BFcr2016137_MOESM56_ESM.pdf)

## Inferred TruSeq library ends — 2026-12-20

Under the project decision that standard Illumina adapters and primers need no exact
study revision, the schematic now draws the delegated Rao library (Rao Document S1,
I.a.1 steps 48–60) with standard TruSeq single-index arms, all 🟡 inferred:

- Adapter: TruSeq Universal Adapter `{{= illumina.TRUSEQ_P5_FULL }}` (3′ dT), annealed
  through its 12-base stem to the 5′-phosphorylated indexed strand
  `{{= illumina.CANONICAL_ARM_READ2 }}` + i7 + `{{= illumina.P7_RC }}` (Illumina Adapter
  Sequences, TruSeq LT section). Rao step 54 names only “an Illumina indexed adapter”.
  The i7 is a {{= chem.INDEX_PLACEHOLDER_NT }}-position placeholder with an `unknown`
  feature.
- PCR: TruSeq-compatible P5 primer `{{= illumina.TRUSEQ_P5_FULL }}` and P7 primer
  `{{= chem.P7_PRIMER }}`; `PCRGeometry.exact` places both on the ligated strand.
- Readout: TruSeq Read 1, Index 1 and Read 2 contacts land on the drawn library; index
  acquisition is declared unassigned.

Published discrepancy (declared on `library_pcr` and shown on the page): Rao step 60
cites the 2007 Oligo Only guide, whose Primer 2.1 (Hodges et al. 2009 Table 1,
`{{= chem.REFERENCE_PCR_ORDERS["Primer 2.1"] }}`) cannot extend on a TruSeq indexed
arm. The model uses primers that match the indexed adapter.

Still open: the GSM2295898 adapter stock, i7 member and width, index acquisition and
primer stocks. Native run records or an index-read FASTQ would resolve the i7 interval.
