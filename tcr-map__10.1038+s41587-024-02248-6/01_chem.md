# TCR-MAP: bounded source-qualified chemistry

Kohlgruber et al. (2024), **High-throughput discovery of MHC class I- and II-restricted T cell epitopes using synthetic cellular circuits**, Nature Biotechnology. [Defining DOI](https://doi.org/10.1038/s41587-024-02248-6).

## Sequencing readout

The published analysis assigns reads to reference library entries and
compares their relative representation in selected samples with the
independent input library. The output is a relative sequencing count
comparison. Data Availability points to the figure source data included
with the paper. An exact archived control run and its mate and index
assignments remain unresolved.

## Earlier source review

The positive wet-preparation boundary is cell-associated sortase transfer of a biotinylated peptide onto nearby antigen-presenting target cells after TCR engagement, followed by target-cell isolation and genomic antigen-library sequencing. This differs from T-Scan's granzyme reporter selection. G5-target APC-library cells and SrtA-Jurkat/TCR cells enter as premade stocks; complete upstream circuit, MHC and antigen-cassette assembly is unassembled.

Published main PMC11994455.1 sections74/104/110 and Methods252–280 were read. The other two original identity inspections were MOESM1 (reporting summary) and MOESM2 (UBMTA implementing letter), **administrative documents, not chemistry supplements**. The three-original cap includes those identity checks and is closed. The downloaded XLSB originals remain unreviewed; no XLSB absence claim is made and no reader/fetcher migration was attempted. Mandatory scraper12 candidates/two files; no oligo sequence was borrowed from an unrelated table or another version.

🟢 Cell-associated SrtA transfers LPETG-biotin to the engineered target surface. Biotin is a peptide/cell-surface capture label, not a DNA index. The default graph follows FACS: anti-CD40 and BV421-streptavidin staining30min4°C, PBE wash, Sony MA900 selection of the top1% biotinylated target cells. Enrichment does not establish perfect functional specificity or gate purity.

🟢 A separate magnetic route uses enzyme-free dissociation with PBS/2mM EDTA, three PBE washes, streptavidin microbeads and a magnetic column (Miltenyi130-048-101). Bound-cell eluate is plated and grown one week before further coculture/enrichment. The source saves isolated target cells after each enrichment round for gDNA/NGS; the graph preserves a first-round saved branch alongside the regrowth/re-enrichment route. The CMV coculture's1:1 ratio,8–12h and50uM LPETG-biotin are source-specific conditions, not silently assigned to every FACS sample or all second-round preparations.

🟢 Source GeneJET Genomic DNA Purification isolates DNA from selected cells. Removed kit fractions are physical waste; exact historical lysis/wash species and recovery remain unassembled. A separate input library covers at least40-fold representation and is not physically pooled into selected-cell DNA as a normalizer.

🟢 Main NGS Methods280 explicitly follows T-Scan2019 (10.1016/j.cell.2019.07.009, ref13) and TScan-II2023 (10.1016/j.cell.2023.10.024, ref15), and uses **standard** Illumina MiSeq/NextSeq sequencing primers. The private graph therefore retains an opaque cited-NGS preparation boundary. It does not import the older T-Scan custom-primer PCR recipe merely because that paper is cited. Actual primers, sample indexes, PCR program, workups and full read geometry in the selected recipe are deferred for the directly cited originals and unreviewed supplemental material. Antigen-library identity/enrichment is not automatically a molecular UMI.

The main's explicit T-Scan references support a scoped method-development/cited NGS link, not inheritance of the whole cell circuit or every adapter. TScan-II is **TScan-II: a genome-scale platform for the de novo identification of CD4+ T cell epitopes**, Dezfulian et al.2023; its printed identity is verified within the current main, but that original was not read in this capped pass. No confirmed missing information or complete chemical validation is claimed.

## Bounded publication follow-up (2026-10-30)

The required `pending` full source-specific substrate/adapter/end/read and historical-original scope remains uncovered. Published Methods280 explicitly delegates antigen-library preparation to T-Scan2019 (ref13, DOI10.1016/j.cell.2019.07.009) and TScan-II2023 (ref15, DOI10.1016/j.cell.2023.10.024), then states standard Illumina sequencing primers. Their actual selected recipe applicability remains unreviewed; no older custom sequencing primer, whole circuit or library constructor is inherited. Merely naming a final library does not satisfy that obligation.

The limited FACS fix represents the actual anti-CD40/BV421-streptavidin staining supplies separately from the30min4°C conditions, followed by physical PBE washing and SonyMA900 collection of the top1% of biotinylated target cells (Methods256). The source35µl antibody-reagent quantity in1ml per80million cells is retained without assigning individual component volumes or assuming known premix packaging. Wash rejects are physical waste; unselected cells outside the FACS collection have an unresolved later fate instead of automatic disposal.

GeneJET and the source-delegated NGS supply collections are now physical molecular inventories with unknown internal formulations and packaging, rather than conditions alone. This does not supply unreviewed PCR/adapter chemistry or turn the opaque NGS continuation into complete molecular coverage. Literal source-qualified selection/gDNA input/step lists deliberately leave that delegated NGS recipe and library-identity boundary outside reviewed coverage. FACS and magnetic variants stay distinct; the latter retains first-round saved material and regrowth/re-enrichment.

One existing published main original, Methods252/256/260/280 and reference identities only; administrative documents were not reopened. Nine affected checks pass, including staining-before-selection and the unselected-cell fate. Both variants construct, and the selected graph renders in a temporary private preview. No public builder, completion marker, new original or acquisition; notes status remains a source-scope hold.

## Wave-3 publication check (2026-12-21)

🔴 Blocker: Methods 280 delegates antigen-library NGS preparation to T-Scan 2019 ([doi:10.1016/j.cell.2019.07.009](https://doi.org/10.1016/j.cell.2019.07.009); version of record unavailable, HTTP 403) and TScan-II 2023 ([doi:10.1016/j.cell.2023.10.024](https://doi.org/10.1016/j.cell.2023.10.024); not yet read). No page builder exists yet. The protocol stays disabled.
