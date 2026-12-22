# PHAGE-ATAC

**Defining source:** Fiskin E. et al., "Single-cell profiling of proteins and chromatin
accessibility using PHAGE-ATAC", *Nature Biotechnology* 40, 374 (2022),
doi:10.1038/s41587-021-01065-5. Read as the published version of record (typeset PDF,
`source_pdf_3584551824b65674004c.pdf`, fetched 2026-12-21) and the published Supplementary
Information PDF (Springer `41587_2021_1065_MOESM1_ESM.pdf`). The author manuscript
PMC10549956 was read earlier and agrees on the passages used. The bioRxiv preprint (doi:10.1101/2020.10.01.322420)
is superseded and no longer supplies active claims; earlier review entries that read it
are history.

## Sources read (bounded pass 2026-10-17)

- PMC10549956 Methods, text lines 106–108 (PAC-tag/RD1 phagemid cloning; EF79 introduces
  the PCR handle for PDT amplification), 136–148 (staining, fixation, lysis, 10x loading,
  linear PCR, split, PDT library, sequencing), 154–156 (PDT read processing).
- Supplementary Table 1 (MOESM1 text lines 10–193, EF147/EF91/EF77–79/EF170) and
  Supplementary Table 4 (lines 1174–1200, CDR3 barcode readouts with R1/R3 assignment).
- `scrape_primers.py` run on the source bundle; EF91 found once, exact, at MOESM1 line 81.

## Molecular boundary

🟢 Nanobodies are displayed as Nb–PAC–p3 fusions; the 12-amino-acid PAC tag is the
reading-frame-modified RD1, introduced so that the 10x scATAC bead oligo captures the
CDR3 barcode alongside accessible chromatin during droplet indexing (Methods line 108).

🟢 Cells are stained with phage (20 min, 4 °C), fixed in 1% formaldehyde (10 min RT,
glycine-quenched) and permeabilized in a custom lysis buffer (10 mM Tris pH 7.5, 10 mM
NaCl, 3 mM MgCl2, 0.1% NP-40, 1% BSA; 3 min on ice) because the standard 10x scATAC
lysis buffer lost pNb staining. Intracellular staining instead fixes and lyses first,
then stains. Tagmentation, chip loading and encapsulation follow the Chromium Single Cell
ATAC Solution protocol.

🟢 After linear PCR the emulsion is broken, products are cleaned with MyOne silane beads
and eluted in 40 µl; 5 µl goes to the PDT library and 35 µl to the scATAC library.

## PDT library (published Methods)

| PDT PCR oligo | 5′→3′ sequence (Supplementary Table 1) |
|---|---|
| EF147 | AATGATACGGCGACCACCGAGA |
| EF91 | GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGGATACCGCGGTGTATTATTGC |

🟢 PDT PCR: 100 µl, 2× KAPA polymerase, EF147 + EF91; 95 °C 3 min, 20 × (95 °C 20 s,
60 °C 30 s, 72 °C 20 s), 72 °C 5 min. Double-sided SPRIselect: 65 µl beads, keep 160 µl
supernatant, add 192 µl beads, two 80% ethanol washes, elute 40 µl EB.

🟢 Indexing PCR: 15 ng, 100 µl with 50 µl 10x Amp-Mix, 7.5 µl SI-PCR Primer B and 2.5 µl
10x i7 sample-index primer; 98 °C 45 s, 6 × (98 °C 20 s, 67 °C 30 s, 72 °C 20 s),
72 °C 1 min; 120 µl SPRIselect, elute 40 µl EB; Qubit HS and Bioanalyzer HS QC.

🟡 EF91's 3′ 21 nt (GATACCGCGGTGTATTATTGC) occur inside EF79 (handle mutagenesis primer) and begin every
R3-read CDR3 barcode in Supplementary Table 4, so EF91 primes at the FR3 handle and
adds a Nextera ME/Read 2 tail; EF147 is a P5 primer. The resulting region order drawn on
the page is derived, not printed.

🟢 Supplementary Table 4: CDR3 barcodes are read in R3 for most clones and in R1 for
hashtags PH-C and PH-D.

## Sequencing

🟢 PDT and ATAC libraries pooled; paired-end 2 × 34 cycles, NextSeq 550 High Output;
demultiplexed with CellRanger-ATAC mkfastq into R1/R2/R3; PDT counts by kallisto|bustools
with a dummy poly(A) UMI (phages have no UMI). Index-read cycles are not stated.

## PAC-tag orientation and the PDT library (2026-12-21)

🟢 EF77 (Supplementary Table 1) inserts `{{= chem.PAC_SENSE }}` between the Nb cloning arm and the
HA-tag arm. That is Nextera Read 1 written antisense to the Nb–p3 reading frame.

🟡 The 10x gel-bead oligo ends in s5 (`{{= nextera.S5 }}`), so it pairs with the PAC tag and extends
toward the nanobody's N-terminal side: through FR4 and the CDR3 to the EF79 FR3 handle. EF91's 3′
21 bases are that handle, so EF91 copies the barcoded strand and adds the mosaic end and s7
(`{{= nextera.S7 }}`); EF147 is the first 22 bases of P5. The model stages these primer
extensions and the 10x sample-index PCR and checks that they reproduce the drawn PDT library.
The PDT library therefore has the same ends as a 10x scATAC library: Read 2 starts in the FR3
handle and continues into the CDR3, matching Supplementary Table 4.

🟡 The 10x gel-bead oligo, SI-PCR Primer B (`{{= chem.tenx.SI_PCR_PRIMER_B }}`, identical to EF147)
and i7 sample-index primer are standard Chromium Single Cell ATAC parts, drawn from CG000168
Rev A (v1) under the 2026-12-20 standard-vendor-chemistry rule.

🟢 Sequencing: 2 × 34 cycles plus the 16-base cell-barcode read (archive SRR12588803 stores R1,
R2 and R3 fields of 34, 16 and 34 bases). Index 1 cycles are not stated.

## Remaining questions

- Clone-specific CDR3 and FR4 sequences are not drawn (Supplementary Tables list them per clone).
- The i7 sample-index member and its cycle count are not stated.
- The cloning junction between the Nb C-terminus and the PAC tag after SapI cloning is not drawn.
- MOESM2/MOESM3 (image-only/near-empty text) not inspected; they are source-data files.

## Archived human PBMC chromatin readout

The selected PBMC Channel 1 ATAC sample, GSM4766872, reports host
chromatin fragments. Paired fragment ends support genome alignment and
the cell barcode assigns fragments to cells. GSM4766873 is the matching
protein-tag dataset and has its own output. These measurements can be
linked by cell barcode. The selected view follows the host chromatin
output. The matched archive SRR12588803 lists NextSeq 550 and three
fixed stored fields of 34, 16 and 34 bases. The archive metadata does
not assign their physical roles. [Published paper](https://doi.org/10.1038/s41587-021-01065-5),
[PBMC Channel 1 ATAC BioSample](https://www.ncbi.nlm.nih.gov/biosample/SAMN16058302)
