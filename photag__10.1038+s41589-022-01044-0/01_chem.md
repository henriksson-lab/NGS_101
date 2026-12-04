# PhoTag: positive component notes, central preparation pending

Oslund et al. (2022), **Detection of cell–cell interactions via photocatalytic cell tagging**, DOI10.1038/s41589-022-01044-0.

## Actual inspected scope

🟢 Published Supplementary Information MOESM1 identity and selected Fig16–17/37/39–42 captions were inspected; published main HTML identity/abstract/SI labels were inspected. The received main is a subscription preview, with actual central preparation Methods unavailable. Two originals; investigation closed. Mandatory source-bundle scraper ran again after main retrieval. Other downloaded tables, source data, code and preprint do not establish core preparation. The automatically attempted2021preprint is superseded and unused.

## Source-positive components, kept separate

🟢 SI Fig16–17 describes MHC-multimer–RFT conjugates, visible-light/biotin-tyramide labeling of antigen-specific CD8T cells, physical cell sorting and pairedTCR sequencing. This is a separate experimental branch from cell–cell translabeling; its peptide, selection and readout are not merged with the protein/RNA experiment.

🟢 Fig37 describes direct VHH-Fc-RFT targeting in a Jurkat–Raji co-culture, two-minute light treatment and physical sorting of biotin-high versus biotin-low populations for comparative RNA-seq. Fig39 describes five-minute translabeling in PBMC–Raji co-culture. Fig40–42 compares protein/RNA-defined clusters and refers to a single-cell multiomics sequencing section for actual processing. These are positive component/selection observations, not a complete operational library recipe.

## Collection and access limit

The published Methods remain inaccessible. The deposited sample records below establish a limited downstream route. No graph, source-derived DNA adapter, vendor version or whole photocatalytic/NGS recipe is invented from comparison figures. The actual main Methods is requested at https://www.nature.com/articles/s41589-022-01044-0.pdf. After receipt, separate the TCR, bulkRNA and protein/RNA preparations, actual staining/light/wash/sort allocations, controls, library kits and sequencing oligos. Exact retained versus physically removed fractions remain unassigned. No disclosure absence or complete source audit is claimed.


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
