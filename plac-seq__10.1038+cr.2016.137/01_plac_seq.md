# PLAC-seq — research notes

Defining source: Fang *et al.*, [10.1038/cr.2016.137](https://doi.org/10.1038/cr.2016.137).

## Evidence used

- 🟢 PLAC-seq means Proximity Ligation-Assisted ChIP-seq.
- 🟢 Crosslinked nuclei undergo restriction digestion, biotin fill-in and proximity ligation before chromatin shearing.
- 🟢 Immunoprecipitation after ligation enriches contacts anchored at the chosen protein or histone mark; biotin selects contact junctions for paired-end library construction.
- 🟢 An [original PLAC-seq GEO sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2295907) describes end repair, dA addition and Illumina adapter ligation after fragmentation, without naming a custom contact-specific oligonucleotide. The contact junction is created by restriction-end fill-in and proximity ligation, rather than an oligo bridge.
- 🟡 Adapter and index identities remain unassigned within the inspected source scope. The current endpoint records adapter roles without selecting a canonical TruSeq shell; the historical Illumina PCR guide and run metadata remain open. This is not a confirmed absence claim.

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
  kit stock, primer sites and exact index assignments remain open after checking the cited Rao et al. procedure.
- Read lengths and adapter/index identities: not in Data S1; GEO GSE86150 run
  metadata not re-read in this pass.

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
Rev. A. The exact original revision remains open, as do the study's adapter
stock, index assignments, PCR binding sites and read lengths. No public reads
were sampled for this pass.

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
Kit* guide, part **1003492 Rev. A**. The accessible manufacturer PDF
mirrored by UMass Chan identifies itself as **11251892 Rev. A** on its
printed pages and describes the complete Genomic DNA Sample Prep Kit.
The matching revision letter and overlapping part numbers do not establish
identity with the cited Oligo Only guide. Illumina’s Oligo Only support
entry identifies catalog FC-102-1003 and FC-102-1004, but the exact guide
remains open. PCR primer identities and contacts therefore remain open.
[Full-kit manual, printed pp. 5–7](https://www.umassmed.edu/globalassets/deep-sequencing-core/protocols/11251892_genomic_dna_sample_prep.pdf#page=5)
· [Oligo Only Kit support](https://support.illumina.com/sequencing/sequencing_kits/genomic_dna_sample_prep_kit_oligo.html)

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

Illumina's Oligo Only support page lists kits FC-102-1003 and FC-102-1004.
The contents page lists Genomic Adapter Oligo Mix 1000521 and PCR Primers
1.1 and 2.1, but provides no copy of 1003492 Rev. A. The 2007 manufacturer
manual mirrored by UMass Chan and SEQanswers prints part 11251892 Rev. A.
A similarly titled 2007 manual in USPTO records prints part 1003806 Rev. A
on its cover. Rao's bibliography specifies part 1003492 Rev. A without a
download link. This retrieval pass did not establish the stock used in Rao's
indexed-adapter ligation or obtain the cited PCR procedure. No archive sequences
were sampled while that procedural source remains open.
[Illumina Oligo Only contents](https://support.illumina.com/sequencing/sequencing_kits/genomic_dna_sample_prep_kit_oligo/contents_storage.html) ·
[SEQanswers manual mirror](https://www.seqanswers.com/filedata/fetch?id=307372) ·
[USPTO exhibit](https://ptacts.uspto.gov/ptacts/public-informations/petitions/1544165/download-documents?artifactId=xAxzG-Eq3GfNs340ETBkt_4JG-fmPAv0ufu-eqEPYKMLyX3uI1gIBjM)
