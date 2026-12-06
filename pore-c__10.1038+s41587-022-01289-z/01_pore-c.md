# Pore-C — research notes

## Defining source

Deshpande AS, Ulahannan N, Pendleton M, et al. *Identifying synergistic high-order 3D chromatin conformations from genome-scale nanopore concatemer sequencing.* Nature Biotechnology 2022. [doi:10.1038/s41587-022-01289-z](https://doi.org/10.1038/s41587-022-01289-z)

Operational sources read: Oxford Nanopore Technologies, *Restriction Enzyme Pore-C protocol* (v5) and its linked information sheet. These document a later vendor implementation of the method class. The defining article (Nature Biotechnology 40:1488–1499) was retrieved by hand through institutional access on 2026-10-17 (local `s41587-022-01289-z.pdf`, MANIFEST row) and its Methods are read; see the paragraph below. Its published Supplementary Information (MOESM1: Supplementary Tables 1–5, Supplementary Fig. 1) lists samples and enzymes (DpnII, HindIII, NlaIII; GM12878, HCC1954, HG002, LNCaP) but contains no wet-lab methods; MOESM2 is a two-page image-only PDF without extracted text; inspected rendered (round deferred-followup-03), it is the Nature Research Reporting Summary (statistics, code, GSE149117 data availability, cell-line sources) with no library chemistry.

**Superseded preprint, provenance only (2026-10-17 pass):** the 2019 bioRxiv preprint (Ulahannan, Pendleton, Deshpande et al., doi:10.1101/833590 v1, now fetched) Methods report 1% formaldehyde 10 min, glycine quench; IGEPAL permeabilization; SDS 65 °C 10 min then Triton X-100 quench; 1 U/µl DpnII, NlaIII or HindIII, 37 °C 18 h; heat inactivation 65 °C 20 min (DpnII/NlaIII) or 0.1% SDS 65 °C (HindIII); NEB T4 ligase (M0202L) 16 °C 6 h; proteinase K/SDS/Tween-20 56 °C 18 h; phenol-chloroform and ethanol precipitation; SPRI selection >1.5 kbp; **SQK-LSK109**; MinION/GridION/PromethION. The published article adds samples (LNCaP) absent from the preprint; the values used on the page now come from the published Methods (below), not from the preprint.

**Published-version-linked GEO record (2026-10-17 follow-up pass):** the publicly visible part of the Nature Biotechnology article page (Data availability) deposits the data in GEO GSE149117. Its full SOFT record (series linked to PMID 35637420; samples GSM4490689–91 and LNCaP GSM5923734–35) carries identical sample protocols for all five samples: 🟢 crosslinking, IGEPAL permeabilization, SDS 65 °C 10 min/Triton X-100 quench, 1 U/µl DpnII, NlaIII or HindIII 37 °C 18 h, heat inactivation 65 °C 20 min (DpnII/NlaIII) or 0.1% SDS 65 °C then Triton (HindIII), T4 ligase (NEB M0202L) 16 °C 6 h, proteinase K/SDS/Tween-20 56 °C 18 h, phenol-chloroform/ethanol precipitation, and 🟢 "Purified DNA was SPRI size selected for fragments >1.5 kb, then prepared for sequencing using Oxford Nanopore Technologies SQK-LSK109". The size-selection step now uses this value. The updated model uses the matched-kit guide in the audit below.

**Published Methods (read 2026-10-17 by two independent readers):** the Nature Biotechnology article Methods (`s41587-022-01289-z.pdf.txt` lines 2525–2600: Cell culture, Cross-linking, Restriction enzyme digest, Proximity ligation and reverse cross-linking, Protein degradation and DNA purification, Nanopore sequencing) print 🟢 1% formaldehyde 10 min, 125 mM glycine quench; IGEPAL CA-630 permeabilization; 1% SDS added, 65 °C exactly 10 min, Triton X-100 quench to 1%; 1 U/µl DpnII, NlaIII or HindIII (NEB), 37 °C 18 h; DpnII/NlaIII heat-inactivated 65 °C 20 min, HindIII inactivated with 0.1% SDS 65 °C 20 min and Triton quench; T4 ligase (NEB M0202L) in 1 ml, 16 °C 6 h; proteinase K/SDS/Tween-20 56 °C 18 h; phenol–chloroform extraction and ethanol precipitation; 🟢 "Purified DNA was SPRI size selected for fragments >1.5 kb and prepared for sequencing using ONT SQK-LSK109" on MinION, GridION or PromethION. Results (lines 120–131) report NlaIII as the preferred enzyme, matching the drawn branch. These agree with GEO GSE149117 and with every condition already in the step labels; no model change was needed. The article prints no adapter or primer bases (scraper: 0 hits) and does not describe SQK-LSK109 end-prep or adapter geometry.

## Evidence record

- 🟢 Formaldehyde fixes spatially proximal chromatin within intact nuclei.
- 🟢 In-situ restriction digestion exposes cohesive ends. The ONT procedure uses NlaIII as an example and its information sheet discusses NlaIII and DpnII; this page draws the NlaIII/CATG branch.
- 🟢 T4 DNA ligase diffuses into the crosslinked nuclear scaffold and joins nearby restriction monomers into chimeric Pore-C polymers. The ONT procedure uses 16 °C for 6 h and warns that prolonged ligation can increase trans contacts.
- 🟢 ONT extraction protocol v5 (change log v5, 2 March 2022) Day 1–2: SDS denaturation 65 °C 10 min and detergent quench; NlaIII 1 U/µl, 37 °C 18 h; "Proximity ligation A with heat denaturation" at 65 °C 20 min (enzymes not heat-labile use chemical denaturation B); T4 ligation 16 °C 6 h; proteinase K 56 °C 18 h. These conditions are now in the step labels (model correction 2026-10-17: the heat-inactivation step was missing and the digest was described only as "overnight").
- 🟢 Proteinase K digestion reverses crosslinks and releases the covalent dsDNA polymers. The graph carries the released concatemer through the aqueous fraction of the phenol–chloroform extraction, then through ethanol precipitation. Only the recovered DNA enters long-fragment SPRI selection. Molecular recovery and carryover remain open.
- 🟢 The linked ONT information sheet recommends 0.85X SPRI size selection when extract yield exceeds 1 µg, but sends lower-yield extracts to library preparation without selection. It recommends a native ligation kit when input permits and offers a Rapid PCR Barcoding branch for lower yields. The page draws the native, size-selected branch; its selection threshold (>1.5 kb) comes from the published Methods (and GEO GSE149117), not this later sheet.
- 🟢 The later ONT SQK-LSK114 kit documentation repairs and dA-tails DNA before ligating a dT-tailed adapter. This establishes the displayed end geometry for that later kit, not the historical kit used in the defining paper. Native preparation is PCR-free and retains DNA modifications.
- 🟡 A three-locus concatemer is the smallest visually useful multiway example. It is not a claim that Pore-C molecules contain exactly three fragments.
- 🔴 The published Methods and GEO GSE149117 name SQK-LSK109 for the defining 2022 article's samples, and the exact historical adapter configuration remains unresolved. Later ONT SQK-LSK114 documentation publishes an adapter duplex, so the page does not claim that ONT adapter bases are universally unpublished. The bracketed AMX bodies represent unresolved native strands and motor assembly.

The maintainer source checklist in `catalogue/source_reviews/pore-c__10.1038+s41587-022-01289-z.json` records the published article (Methods read by two independent readers), the superseded preprint (identity and supersession only), two independently checked publisher supplements, the GEO record, independently checked later ONT originals, and each linked-information disposition. The historical kit identity remains blocked; no missing-information claim is accepted.

**Source discrepancy:** the current ONT information-sheet overview prints document version `RPC_S1015_v1_revL_12Nov2019`, while its library-preparation section recommends SQK-LSK114 and calls SQK-LSK109/110 older alternatives. We treat that section as later kit guidance; the metadata does not establish which adapter the 2022 article used.

## Distinction from Hi-C

Hi-C commonly shears a proximity-ligation product and reads two ends, reducing each sequenced molecule to a pair. Pore-C instead keeps a long ligated polymer intact and reads through multiple junctions. Pairwise contacts can be computed later, but the original molecule's multiway membership remains available.


## SQK-LSK109 end audit

The period [ONT SQK-LSK109 genomic DNA guide](https://ostr.ccr.cancer.gov/wp-content/uploads/2023/06/gDNA-sqk-lsk109-GDE_9063_v109_revAJ_14Aug2019-minion.pdf.pdf),
GDE_9063_v109_revAJ_14Aug2019 pp. 7–11, separates AMX, Quick T4 DNA Ligase
and Ligation Buffer (LNB). It recovers the ligated library in an eluate after
bead cleanup. Pages 7–8 also recommend an optional cleanup before AMX
ligation. The representative route carries the dA-tailed concatemer through
that cleanup and into ligation. Its use in the study remains unassigned.
The defining Pore-C article names this kit and describes its
earlier size selection. 🟡 The compatible 3′ dT end and sealed junctions
follow from direct ligation to the dA-tailed concatemer. The study guide
revision, post-ligation wash-buffer choice, AMX oligos, motor assembly and
number of occupied ends remain open.

## Reference example in the NlaIII digest

The paper uses GRCh38 to predict restriction sites and shows the MYC
region in Fig. 3c. The digestion diagram illustrates 20 bases upstream
of one NlaIII site in that region, GRCh38 chr8:127735837–127735860
including the site. The rest of the fragment is abbreviated. The
model follows that flank into the illustrated concatemer and
adapted library. Contact partners and study-specific haplotypes
remain open.
[UCSC GRCh38 MYC interval](https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=chr8%3A127735837-127735860)
