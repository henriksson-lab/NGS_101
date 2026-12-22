# PhoTag: positive component notes, central preparation pending

Oslund et al. (2022), **Detection of cell–cell interactions via photocatalytic cell tagging**, DOI10.1038/s41589-022-01044-0.

## Actual inspected scope

🟢 Published Supplementary Information MOESM1 identity and selected Fig16–17/37/39–42 captions were inspected; published main HTML identity/abstract/SI labels were inspected. The received main is a subscription preview, with actual central preparation Methods unavailable. Two originals; investigation closed. Mandatory source-bundle scraper ran again after main retrieval. Other downloaded tables, source data, code and preprint do not establish core preparation. The automatically attempted2021preprint is superseded and unused.

## Source-positive components, kept separate

🟢 SI Fig16–17 describes MHC-multimer–RFT conjugates, visible-light/biotin-tyramide labeling of antigen-specific CD8T cells, physical cell sorting and pairedTCR sequencing. This is a separate experimental branch from cell–cell translabeling; its peptide, selection and readout are not merged with the protein/RNA experiment.

🟢 Fig37 describes direct VHH-Fc-RFT targeting in a Jurkat–Raji co-culture, two-minute light treatment and physical sorting of biotin-high versus biotin-low populations for comparative RNA-seq. Fig39 describes five-minute translabeling in PBMC–Raji co-culture. Fig40–42 compares protein/RNA-defined clusters and refers to a single-cell multiomics sequencing section for actual processing. These are positive component/selection observations, not a complete operational library recipe.

## Collection and access limit

(Historical, superseded 2026-12-21: the published Methods have since been read; see the end of these notes.) The deposited sample records below establish a limited downstream route. No graph, source-derived DNA adapter, vendor version or whole photocatalytic/NGS recipe is invented from comparison figures. The actual main Methods is requested at https://www.nature.com/articles/s41589-022-01044-0.pdf. After receipt, separate the TCR, bulkRNA and protein/RNA preparations, actual staining/light/wash/sort allocations, controls, library kits and sequencing oligos. Exact retained versus physically removed fractions remain unassigned. No disclosure absence or complete source audit is claimed.


## Matched transcript and protein readouts

The author-deposited GSE206140 records label GSM6244176 and GSM6244191
as the transcript and protein portions, respectively, of the same
isotype donor 1 sample. Both name the 10x Single Cell 5′ v2 dual-index
workflow and NovaSeq 6000. The sample records reuse a general extraction
description, including poly(dT) priming. Poly(dT) primes the transcript
branch; the protein branch reports the antibody-associated oligos.
Keep these distinct from the separate bulk RNA-seq and paired TCR
experiments in the article.

The matching kit-family guide CG000331 Rev E, Step 1, describes
poly(dT)-primed cDNA and a distinct bead oligo that contributes the
16-base cell barcode and 10-base UMI by template switching. This
supports the vendor reference geometry. The sample records do not
establish the exact historical guide revision, sample indexes, protein
tag sequences, or run-specific read lengths. The original central
Methods and protocol exceptions remain open.

## Transcript library reference

The first private workflow starts with the donor 1 isotype cell preparation
in the author-deposited transcript record. It shows the manufacturer
reference for poly(dT) priming and template switching, Silane recovery,
and amplification. The reference gene-expression product retains the
16-base cell barcode, 10-base UMI and two sample-index regions. The
deposited processing masks specify 26/10/10/90 for the transcript sample
and 26/10/10/25 for the matched protein sample. These masks do not
establish the complete instrument configuration. The actual oligos,
physical protein-library processing and study-specific exceptions need
the original Methods. No sequencing reads were sampled.
[Transcript sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6244176) ·
[Protein sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6244191) ·
[10x guide CG000331 Rev E](https://cdn.10xgenomics.com/image/upload/v1660261285/support-documents/CG000331_ChromiumNextGEMSingleCell5-v2_UserGuide_RevE.pdf)

The transcript reference now separates Rev E steps 5.3–5.4, adapter
ligation and recovery, from step 5.5, sample-index PCR. The oligonucleotide
appendix on page 75 shows distinct dual-index i5 and i7 primer orders with
ten-base index windows. The graph shows these orders as kit references.
The exact guide revision used for PhoTag and index members assigned to the
donor library remain unresolved. The matched protein preparation remains
outside this transcript-library reference.
[10x guide CG000331 Rev E, steps 5.3–5.5 and p. 75](https://cdn.10xgenomics.com/image/upload/v1660261285/support-documents/CG000331_ChromiumNextGEMSingleCell5-v2_UserGuide_RevE.pdf#page=75)

## 2026-12-21 published article Methods and rebuilt model

🟢 The published PDF (Nature Chemical Biology 18:850–858, August 2022) was supplied as a user browser download; its Supplementary Information is byte-identical to the cached copy. The Methods describe three separate sequencing experiments:

- Single-cell TCR sequencing of sorted MHC-multimer-labelled CD8 T cells: 10x V(D)J with TotalSeq-C feature barcoding, 150 × 150 bp on a HiSeq 2500.
- Bulk RNA-seq of sorted biotin-high and biotin-low Jurkat cells: TruSeq stranded mRNA prepared by Q2 Solutions, 50 bp paired-end on a HiSeq 2500.
- Single-cell multiomics of PBMC–Raji PD-L1 cocultures (Fig. 4). Raji cells carry isotype or PD-L1 VHH–Fc–RFT, PBMCs are added, biotin tyramide is added and the sample is irradiated for 5 min, and CD3 T cells are enriched with microbeads. The cells are stained with 204 TotalSeq-C antibodies plus TotalSeq-C streptavidin PE (BioLegend 405261) and captured on a 10x Chromium chip (5,000 cells). Amplified cDNA is split by size: the gene-expression library is fragmented, adapter-ligated and index-PCR amplified, and the cell-surface-protein library is made by one-step sample-index PCR. NovaSeq runs follow 10x specifications and are processed with CellRanger 6.0.0.

The page now draws the multiomics route as one connected graph, from the photolabelled coculture to the two libraries.

- 🟢 Photolabelling, CD3 enrichment and staining are from the published Methods.
- 🟢 The TotalSeq-C oligo is /5AmMC12/CGGAGATGTGTATAAGAGACAG-N10-N15-N9-CCCATATAAGAAA (10x CG000529 Rev C p. 4: Nextera partial Read 2, 15-nt Feature Barcode, capture sequence). Its capture sequence CCCATATAAGAAA is the reverse complement of the bead TSO end TTTCTTATATGGG, so the bead primer and the oligo extend on each other in the GEM.
- 🟢 The 10x chemistry follows CG000330 Rev A (5′ v2 Dual Index with Feature Barcode; Appendix Oligonucleotide Sequences): gel bead primer, Poly-dT RT primer PN-2000007, Feature cDNA Primers 4 (partial Read 1, non-poly(dT) and Read 2N reverse primers), 0.6X SPRIselect pellet (cDNA) and supernatant (feature DNA), GEX Adaptor (Read 2), TT Set A GEX index primers, and TN Set A one-step protein index PCR. The earlier CG000331 Rev E reference for the transcript library is superseded.
- 🟡 The Read 2 for the protein library is the Nextera Read 2 (Read 2N) site; the guide sequences it with TruSeq Read 1 and Nextera Read 2.
- 🔴 The 15-base barcode of the TotalSeq-C streptavidin reagent (BioLegend 405261) is not printed in the article or the 10x guides and no datasheet is on disk. It is a placeholder on the page. The N10 and N9 flanks are placeholders as printed.

Published discrepancies (both in the 10x guide, declared on the page and in the register): the printed i5 primer line (…GAGATCT-N10-…) lacks the ACAC that the printed PCR product contains; the Adaptor Oligos carry PN-2000094 in the step tables and PN-220026 in the appendix. No discrepancy was found in the article.

The TCR and bulk RNA-seq experiments are named on the page and not drawn: both use unmodified vendor kits and print no oligo. The GEO sample records (GSM6244176 transcript, GSM6244191 protein) give processing masks 26/10/10/90 and 26/10/10/25; the page uses the guide's recommended 26/10/10/90 as the plan and shows the archive layouts separately.
