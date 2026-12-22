# Ucaps-seq — endogenous mammalian DNA

[Jiang et al., UdgX-Mediated Uracil Sequencing at Single-Nucleotide Resolution](https://doi.org/10.1021/jacs.1c11269), JACS 144, 1323–1331 (2022). The draft covers the endogenous mammalian DNA workflow in Figure 1 and the published [Supporting Information](https://doi.org/10.1021/jacs.1c11269.s001).

## Source review

🟢 Read the final published JACS article (user-supplied publisher PDF, 2026-12-22, J. Am. Chem. Soc. 2022, 144, 1323−1331): Results with Figure 1d, Discussion and Associated Content. It contains no separate Methods; all procedures are deferred to the Supporting Information, and its Figure 1d route agrees with the early-release text used before. Read also the Results accompanying Figures 1 and 3 in the publisher-typeset article and the original Supporting Information, “Ucaps-seq library preparation” (pp. S9–S11), “Data processing” (p. S14), and the rendered Table S1 (pp. S27–S28). The ACS Figshare record links the exact 3,490,251-byte PDF to the article DOI. Its checksum matches the archived PDF. Ran the mandatory oligo scraper and checked the relevant orders in the rendered table.

## Endogenous DNA workflow

🟢 The source shears genomic DNA by sonication, prepares the ends and ligates Adaptor 1. Following heat denaturation, biotinylated UdgX excises the uracil and forms a covalent complex with the deoxyribose at that site. The study purifies the product and retains labelled DNA on streptavidin beads. KAPA HiFi extends O3p on the retained template. The method digests residual primer, washes the beads, and releases the extension products in an alkaline eluate. The extension duplex and captured template remain distinct at this handoff.

🟢 The source hybridizes biotinylated SH to full-length extension products, captures the hybrids on streptavidin 6FF and recovers DNA from the supernatant. That fraction enters Adaptor 2 ligation. The study uses a 2% aliquot for PCR and native PAGE to check ligation and advances the rest through library PCR and cleanup.

The fixed SH interval and its neighboring two variable positions occur within the ordered Ad1-R pattern. The selected full-length extension copies that original 5′ adaptor interval and therefore carries the complement of the SH probe. The stopped extension lacks that interval. The diagram shows one compatible SH hybrid separately from the stopped copy and follows the supernatant into Adaptor 2 ligation. The ACS typeset early-release copy confirms the full-length-copy distinction in Figure 1d and Discussion. Final pagination and exact historical PCR stock remain open. [ACS early-release mirror](https://pdfs.semanticscholar.org/a0a6/41d33e2b54c072508c07b706a945868f7ba2.pdf?skipShowableCheck=true) · [Published Supporting Information pp. S10, S27–28](https://ndownloader.figshare.com/files/33287658)

🟡 The draft follows one selected molecule and models O3p pairing across the printed Ad1-F sequence and adjacent dA. It models the Ad2-R variable 3′ end as a splint and the selected product as joined to the ordered Ad2-F 5′ phosphate. The genomic sequence, the possible exact member of the Ad2-R pool and the complete library duplex are unresolved.

## Sequencing boundary and remaining review

🟢 The supplement reports paired 150-base reads on NovaSeq 6000. The reported positional analysis uses the Read 1 alignment start.

The Supplementary Methods cite the DNAzol instructions for genomic DNA
extraction. The vendor guide supports lysis, precipitation, washing and
solubilization before sonication in the private schematic. The study's
exact revision and solvent remain open. [DNAzol guide](https://assets.thermofisher.com/TFS-Assets/LSG/manuals/10503.pdf)

The NEBNext Ultra II DNA guide identifies the end-prep enzyme and reaction
buffer and the separate ligation mix. The source specifies a custom Ad1
and overnight ligation, so only the relevant kit-family components apply.
🟡 Supporting Information p. 11 names "NEBNext Multiplex Oligos for
Illumina" with NEBNext Ultra II Q5 Master Mix for the production PCR.
Under the 2026-12-20 standard-chemistry rule these are drawn as inferred
standard NEBNext single-index primers: the universal primer (P5 + TruSeq
Read 1 arm) anneals to Ad2-F, and the index primer (P7, i7 window, TruSeq
Read 2 arm) repeats O3p and primes on its complement. The per-sample i7
member and the index-read length are not reported. A dual-index NEBNext
set would add an i5 window between P5 and Read 1 without changing either
read-primer site. No public reads were sampled: the read-relevant sites
are fixed by Table S1 (Ad2-F, O3p) and the index member is sample-specific.

### Conditional indexed duplex

The E7335 oligo manual gives one single-index example from the
NEBNext multiplex family. Both terminal read-primer cores fit the
representative copied O3p and Adaptor 2 product. The example duplex
carries forward through library cleanup, with an unassigned index
window. Study kit selection, the occupied first-PCR contacts,
index length and acquisition remain open.
[NEBNext E7335 series oligo manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335.pdf#page=5)

Supporting Information p. 11 distinguishes the 2% ligation inspection
aliquot, which is PCR-amplified and run on 5% native PAGE, from the remaining
ligation products, which enter the named library PCR. The graph now tracks
the independent analytical preparation. Its exact PCR reagents remain
unassigned. The authors' repository lists PRJNA728500 as the archived study
and gives sample names for several cell and synthetic routes. This pass did
not recover an official run record tied to a specific instance of the
representative library; no reads were sampled.

[Author repository](https://github.com/Jyyin333/Ucaps-seq) · [Study BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA728500)

Published Supporting Information p. 11 specifies the Qubit dsDNA HS kit for measuring library concentration after DNA FragSelect XP cleanup. The graph follows the analytical sample separately from the retained paired-end sequencing library. The analytical volume and loading concentration are unassigned.

### The paired alignment and the single-mate dU call

Supporting Information, Data analysis, Ucaps-seq pre-analysis, aligns both reads to the human reference, requires proper unique pairs, and uses the Read 1 genomic boundary to place the dU call. The position is one nucleotide upstream of the alignment start on the positive strand or downstream of the alignment end on the negative strand. PRJNA728500 is the study deposit. The metadata endpoints did not establish the exact modeled run or its index cycles in this pass. [Published Supporting Information](https://pubs.acs.org/doi/suppl/10.1021/jacs.1c11269/suppl_file/ja1c11269_si_001.pdf)

## Library PCR primer contacts (inferred)

Table S1 gives the orders of Ad2-F and O3p. The NEB single-index oligo
manual, p. 5, gives the universal and index primer orders with their
terminal phosphorothioate bonds. The schematic models both contacts on
the retained Ad2-ligated copy as an exact PCR geometry (inferred). The
separate 2% analytical PCR names no primers in the source and is
recorded as a step-specific primer exception.

## Published article read (2026-12-22)

The user supplied the published JACS article PDF and the SI (the SI is
byte-identical to the Figshare copy already read). The article confirms the
route; no published-versus-early-release chemistry difference and no
published error were found.
