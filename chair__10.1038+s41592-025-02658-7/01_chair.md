# ChAIR

**Defining paper:** Chai et al., "Tri-omic single-cell mapping of the 3D epigenome and
transcriptome in whole mouse brains throughout the lifespan", *Nature Methods* (2025),
doi:10.1038/s41592-025-02658-7 (author manuscript PMC12955729). The bioRxiv preprint
doi:10.1101/2024.05.03.592322 is superseded and not used.

> 🟢 verbatim from a source read for this note · 🟡 derived/inferred · 🔴 not published or
> not read. The model is `tools/chem.py`.

## Sources read (2026-10-17 bounded pass)

All in `/husky/henriksson/NGS101_papers/sources/chair__10.1038+s41592-025-02658-7/`.

| File | What | Sections read |
|---|---|---|
| `s41592-025-02658-7_PMC12955729.xml.txt` | published article (author manuscript JATS) | Methods "ChAIR" line 179; "ChAIR data processing" line 187 |
| `s41592-025-02658-7_41592_2025_2658_MOESM1_ESM.pdf.txt` | Springer Supplementary Information, "A step-by-step ChAIR protocol" (dated 9.30.2024; fetched 2026-10-17) | Materials list; steps 1–82; Addendum "Bridge linker preparation" |
| `10x-chromium-single-cell-multiome-atac-gene-expression/10x_CG000338_…_RevG.pdf.pdf.txt` | the 10x guide ChAIR names (no revision cited) | Section 7.1–7.3 (cDNA fragmentation, end preparation, SPRI and adapter ligation) and Appendix "Sequences", p. 80 (library structures) |

The PMC NIHMS supplement rows in `MANIFEST.tsv` remain behind the PMC download gate; the
Springer Supplementary Information was read instead, and their identity with it was not
compared 🔴.

## Oligos

🟢 Bridge linker, printed identically in Methods (line 179) and the SI Addendum:

```
top     5'-/5Phos/CGTGATATT/iBIOdT/CACGACTCT-3'
bottom  5'-/5Phos/GAGTCGTGAAATATCACGT-3'
```

`/iBIOdT/` is the biotinylated T at position 10 of the top strand, as printed. Annealed (SI: 95 °C 2 min then a stepped 0.1 °C/s ramp to 4 °C, top:bottom
ratio chosen on a TBE gel), the strands form an 18-bp duplex with a single 3′-T overhang
on each strand 🟡 (computed by `chem.bridge_linker_ends()`, which raises otherwise). That
matches the preceding Klenow (3′→5′ exo−) dA-tailing: the linker joins two dA-tailed
restriction ends, and the sealed top strand reads dA of fragment A + the top oligo + fragment B in one
of the two linker orientations (`chem.contact_junction()` checks that this equals the
reverse complement of dA + the bottom oligo) 🟡.

All other oligos are 10x kit reagents (ATAC Enzyme B adapters, Multiome Gel Beads,
Pre-Amp Primers, SI-PCR Primer B, Sample Index N, cDNA Primers, GEX adaptors) whose
sequences ChAIR does not print 🔴. CG000338 Rev G lists their part numbers without bases
(reagent tables, lines 333–357, 739–759). Other 10x guides print the same part numbers,
and the graph uses them, marked inferred (2026-12-20 prose-round pass):

- 🟡 SI-PCR Primer B PN-2000128 `5′-AATGATACGGCGACCACCGAGA-3′` and Single Index Plate N
  Set A PN-3000427 `5′-CAAGCAGAAGACGGCATACGAGAT-N8-GTCTCGTGGGCTCGG-3′`
  (CG000496 Rev A Appendix, Sample Index PCR).
- 🟡 cDNA Primers PN-2000089 `5′-CTACACGACGCTCTTCCGATCT-3′` and
  `5′-AAGCAGTGGTATCAACGCAGAG-3′` (CG000331 Rev E Appendix).
- 🟡 Dual Index Kit TT Set A PN-1000215 `5′-AATGATACGGCGACCACCGAGATCTACAC-N10-ACACTCTTTCCCTACACGACGCTC-3′`
  and `5′-CAAGCAGAAGACGGCATACGAGAT-N10-GTGACTGGAGTTCAGACGTGT-3′` (CG000317 Rev C Appendix §3.5;
  the earlier model used a 20-nt i7 arm, now the printed 21 nt).
- 🟡 Adaptor Oligos PN-2000094 `5′-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC-3′` and
  `3′-TCTAGCCTTCTCG-5′` (CG000317 Rev C Appendix §3.3); no 5′ phosphate is printed. The short
  strand's 3′ dT pairs with the end-prepared cDNA dA, so the ligation is drawn as a cohesive
  contact.
- 🔴 Pre-Amp Primers PN-2000271: no inspected 10x guide prints bases for this part number
  (CG000338 Rev G reagent tables, §4.1 and Appendix). Both pre-amplification PCRs carry a
  source-scoped `PCR_PRIMER_EXCEPTIONS` entry.
- 🔴 ChAIR does not report which N Set A or TT Set A wells it used; the index windows stay
  placeholders.

## Steps (Methods line 179 and SI steps; conditions 🟢)

1. FA (2%) then EGS (2 mM) crosslinking; lysis in 0.1% SDS FA buffer (omitted for nuclei);
   permeabilization in 0.1% SDS; quench with Triton X-100.
2. In-situ digestion with AluI, or AluI + HpyCH4V (SI step 8 uses both), CutSmart, 37 °C ≥2 h.
3. dA-tailing: Klenow (3′→5′ exo−), dATP, BSA, 37 °C 1 h; stop at 65 °C 20 min.
4. In-situ ligation of 3 µl 2 ng/µl bridge linker with T4 DNA ligase in NEB Quick ligation
   buffer, RT ≥4 h or 16 °C overnight.
5. Wash (ATAC-RSB with RNase inhibitor), resuspend in 10x Diluted Nuclei Buffer, brief
   sonication, 20 µm strainer; 12,000 nuclei tagmented with ATAC Buffer B + ATAC Enzyme B,
   37 °C 1 h.
6. Chip J / Chromium Controller GEMs "strictly following" CG000338; GEM incubation 37 °C
   45 min, 25 °C 30 min.
7. Recovery Agent; proteinase K 65 °C 2 h (decrosslinking); Dynabeads cleanup.
8. Streptavidin capture on M-280 beads (pre-blocked with iBlock and 500 ng genomic DNA):
   beads = **DNA component** (washed 5× 0.5% SDS/2× SSC); supernatant = **cDNA component**
   (1.8× SPRI).
9. DNA: pre-amplification on beads (NEBNext HF 2×, Pre-Amp Primers, 72 °C 5 min + 7 cycles),
   discard M-280 beads on the magnet, then recover the amplicons by 1.6× SPRI; sample-index PCR (SI-PCR Primer B + Sample Index N, 7
   cycles); 1× SPRI, then 0.55×/0.8× double-sided selection → **ChAIR-DNA** library.
10. cDNA: same pre-amplification, followed by 1.6× SPRI and transfer of 35 µL to cDNA
    amplification (cDNA Primers, 7 cycles). Recover the amplified material by 0.6× SPRI
    and transfer 42 µL for GEX fragmentation, end repair/A-tailing, adaptor ligation, sample-index PCR
    per CG000338 → **ChAIR-RNA** library.

The graph keeps the 10x GEM step and the GEX library construction as warned unmodelled
boundaries.

## Libraries and readouts

There are **two physical libraries**, ChAIR-DNA and ChAIR-RNA 🟢. ChAIR-ATAC and
ChAIR-PET are computational partitions of the ChAIR-DNA reads: ChAIR-PIPE starts with
ChIA-PIPE linker trimming and mapping, then assigns cell barcodes from Cell Ranger ARC
(Methods line 187) 🟢. An earlier revision of this model drew three separately amplified
libraries (RNA, ATAC and PET) from a generic shared recipe; that was a repository
modelling error and has been replaced.

The drawn ChAIR-DNA molecule uses the CG000338 Rev G appendix ATAC shell
(P5 · 16-nt cell barcode · `CGCGTCTG` spacer · Read 1N · insert · Read 2N · 8-nt
Sample Index N · P7) 🟢 for Rev G; ChAIR cites no revision 🔴. Read lengths: "prepared and
sequenced in accordance with the manufacturer's guidelines" 🟢; no ChAIR cycle counts are
assigned 🔴.

## Published discrepancies (shown on the page)

- Permeabilization: Methods "10 µl 0.1% SDS at RT for 2 h" vs SI steps 4–5 "1.5 h"
  (optimize per cell type).
- SDS quench: Methods 37 °C 20 min vs SI step 7 15 min.
- Declumping sonication: Methods "1 second" vs SI step 27 "43% for 1.5 s".

The model records none of these durations.

## Open questions

- 🔴 Kit revision of CG000338 used; kit oligo sequences and the selected sample indices.
- 🔴 Fate of linker-free (non-biotinylated) DNA left in the M-280 supernatant and of
  half-ligated linker products; not stated in the inspected passages.
- 🔴 Whether the gated PMC NIHMS supplements differ from the Springer Supplementary
  Information.
- 🔴 Read lengths actually acquired for each dataset.
- 🔴 Predecessor ChIATAC (ref. 11) and the Current Protocols ChIA-PET linker source
  (Wang et al. 2021) were not read in this pass.


🟡 The graph separates Chip J emulsion generation from copying during GEM
incubation. The copying enzymes remain part of the same loaded master
mix. The ChAIR-DNA and cDNA PCR views reference their own recovered or
pre-amplified preparations, before sample indexing and GEX library
construction. The DNA and cDNA intermediates are traced as barcode and insert
roles, so the printed primers are assigned without drawn binding sites; only the TT
Set A i7 contact on the ligated adaptor strand is placed.

The ChAIR-RNA workflow follows Supplementary Information steps 78–81 through combined fragmentation and end preparation, SPRI size selection, adapter ligation, cleanup, sample-index PCR and final recovery. The dA-tailed duplex shows the expected local end class. The ligation panel shows the Adaptor Oligos PN-2000094 strands as printed in CG000317 Rev C and seals the long strand to the cDNA 3′ dA and the short strand's 3′ dT to the cDNA 5′ end. ChAIR does not state which CG000338 revision it followed. [10x CG000338 Rev G, section 7](https://cdn.10xgenomics.com/image/upload/v1728078404/support-documents/CG000338_ChromiumNextGEM_Multiome_ATAC_GEX_User_Guide_RevG.pdf.pdf)

The Rev G guide's p. 19 diagram places the Read 2-side tract on the
GEX duplex before sample-index PCR. The representative ChAIR-RNA view
uses the printed PN-2000094 long strand (CG000317 Rev C §3.3), which equals the
Read 2-side tract of the Rev G final-library appendix, p. 80, ligated directly to the
cDNA 3′ dA. This assignment remains inferred because the study cites CG000338 without
a revision and does not reprint the adaptor.

### RNA library size selection

The [ChAIR Supplementary Information, steps 79 and 81](https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41592-025-02658-7/MediaObjects/41592_2025_2658_MOESM1_ESM.pdf) calls for two-sided selection after end preparation and again after index PCR. The referenced Multiome guide CG000338 Rev G sections 7.2 and 7.6 transfer the first supernatant and recover the second bead-bound fraction. The schematic now shows the two separate physical selections at each point and preserves ChAIR's local 32 µL final transfer.

## cDNA allocation to gene-expression end preparation

ChAIR Supplementary Information reports recovering 42 µL of
amplified cDNA before QC and delegates the end-preparation procedure
to CG000338. The Rev G guide takes a 10 µL aliquot of purified cDNA
for the fragmentation and end-preparation reaction. The schematic
shows the reference aliquot and remaining stock separately. The
study's actual allocation, kit revision and remaining stock fate
are open.
[ChAIR Supplementary Information, steps 74–79](https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41592-025-02658-7/MediaObjects/41592_2025_2658_MOESM1_ESM.pdf)

## Indexed DNA allocation after analytical QC

The published detailed protocol recovers 50 µL of indexed DNA after
the 1× SPRI cleanup, measures concentration by Qubit and checks the
size profile on a Bioanalyzer. It then takes 48 µL of purified product
and adds 2 µL of EB for double-sided size selection. The diagram shows
that handoff and leaves the separate analytical withdrawals and any
reserve unassigned.
[ChAIR Supplementary Information, steps 69–73](https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41592-025-02658-7/MediaObjects/41592_2025_2658_MOESM1_ESM.pdf)


## File roles in the K562 replicate 1 pipeline example

The authors’ ChAIR-PIPE example identifies DNA run HRR1686121 and RNA
run HRR1686122. Its inputs are three DNA FASTQ files named R1, R2 and R3,
and two RNA FASTQ files named R1 and R2. The Cell Ranger ARC 2.0 ATAC
three-file convention uses R2 for the cell barcode and R3 for the second
genomic mate. These names document the analysis inputs. The instrument
cycle count, separate sample-index acquisition and native bound
primers are still open.
[ChAIR-PIPE example](https://github.com/fengchuiguo1994/ChAIR-PIPE#example)
[Cell Ranger ARC 2.0 FASTQ input naming](https://www.10xgenomics.com/support/software/cell-ranger-arc/2.0/analysis/inputs/specifying-input-fastq-count)


Carry the guide-supported 3′ dT into one conditional partner-side ligation bond on the retained cDNA. Keep the original retained dA and insert visible. Close detached comparator diagrams by default. Exact study oligo, distal junction, sealed native occupancy and acquisition remain unverified. No reads sampled.
