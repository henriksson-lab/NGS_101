# Ucaps-seq — endogenous mammalian DNA

[Jiang et al., UdgX-Mediated Uracil Sequencing at Single-Nucleotide Resolution](https://doi.org/10.1021/jacs.1c11269), JACS 144, 1323–1331 (2022). The draft covers the endogenous mammalian DNA workflow in Figure 1 and the published [Supporting Information](https://doi.org/10.1021/jacs.1c11269.s001).

## Source review

🟢 Read the Results accompanying Figures 1 and 3 in the publisher-typeset article and the original Supporting Information, “Ucaps-seq library preparation” (pp. S9–S11), “Data processing” (p. S14), and the rendered Table S1 (pp. S27–S28). The ACS Figshare record links the exact 3,490,251-byte PDF to the article DOI. Its checksum matches the archived PDF. Ran the mandatory oligo scraper and checked the relevant orders in the rendered table.

## Endogenous DNA workflow

🟢 The source shears genomic DNA by sonication, prepares the ends and ligates Adaptor 1. Following heat denaturation, biotinylated UdgX excises the uracil and forms a covalent complex with the deoxyribose at that site. The study purifies the product and retains labelled DNA on streptavidin beads. KAPA HiFi extends O3p on the retained template. The method digests residual primer, washes the beads, and releases the extension products in an alkaline eluate. The extension duplex and captured template remain distinct at this handoff.

🟢 The source hybridizes biotinylated SH to full-length extension products, captures the hybrids on streptavidin 6FF and recovers DNA from the supernatant. That fraction enters Adaptor 2 ligation. The study uses a 2% aliquot for PCR and native PAGE to check ligation and advances the rest through library PCR and cleanup.

🟡 The draft follows one selected molecule and models O3p pairing across the printed Ad1-F sequence and adjacent dA. It models the Ad2-R variable 3′ end as a splint and the selected product as joined to the ordered Ad2-F 5′ phosphate. The genomic sequence, the possible exact member of the Ad2-R pool and the complete library duplex are unresolved.

## Sequencing boundary and remaining review

🟢 The supplement reports paired 150-base reads on NovaSeq 6000. The reported positional analysis uses the Read 1 alignment start.

The cited DNAzol extraction and NEBNext Ultra II DNA Library Prep Kit instructions for the HeLa/B-cell route remain unread. The historical NEBNext Multiplex Oligos documentation and study primer members remain open, along with exact PCR contacts, final duplex and index layout. The graph follows the supplemental operations to sequencing and retains a publication blocker for the remaining original-source review and exact final library assembly. Public reads have not been sampled pending that procedural source review. No claim of confirmed absence has been made.

### Conditional indexed duplex

The E7335 oligo manual gives one single-index example from the
NEBNext multiplex family. Both terminal read-primer cores fit the
representative copied O3p and Adaptor 2 product. The example duplex
carries forward through library cleanup, with an unassigned index
window. Study kit selection, the occupied first-PCR contacts,
index length and acquisition remain open.
[NEBNext E7335 series oligo manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335.pdf#page=5)
