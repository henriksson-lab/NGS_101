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

The published Methods place the IGEPAL permeabilization and detergent treatment before NlaIII. This prepares the enzyme-accessible state while retaining the same displayed duplex windows. The NlaIII step then supplies the first sequence change at those windows.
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

The [ONT SQK-LSK109 genomic DNA guide](https://ostr.ccr.cancer.gov/wp-content/uploads/2023/06/gDNA-sqk-lsk109-GDE_9063_v109_revAJ_14Aug2019-minion.pdf.pdf),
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

## Facing NlaIII ends and the pore-facing strand

The depicted concatemer follows one strand through three genomic fragments. Fragment A presents the upper strand’s right-hand 3′ CATG overhang. Fragment B presents the complementary lower strand’s left-hand overhang and its upper strand’s right-hand overhang. Fragment C provides the final facing lower-strand overhang. Each seal restores one CATG site, with the two bonds at opposite edges of that site. The representative MYC flank remains in the retained concatemer. [Published Methods, Restriction enzyme digest and Proximity ligation](https://doi.org/10.1038/s41587-022-01289-z)

The defining Methods name SQK-LSK109 and list MinION, GridION and PromethION as study platforms. Supplementary Tables 1–2 document counts by enzyme and cell line. The mirrored Rev AJ MinION guide has the printed identifier GDE_9063_v109_revAJ_14Aug2019. Its PDF export is dated 22 February 2022. The current Oxford Nanopore revision index lists Rev AP and AQ. The study guide revision remains open. Rev AJ documents separate FFPE DNA repair and Ultra II end-preparation mixes, optional cleanup, AMX ligation with Quick T4 and LNB, and recovery after LFB or SFB washes. The graph uses these details for the inferred workup. The study’s cleanup and wash choices remain unassigned. [Published article and supplements](https://doi.org/10.1038/s41587-022-01289-z) · [Rev AJ genomic guide, pp. 7–11](https://crtp.ccr.cancer.gov/wp-content/uploads/fsgc-protocols/gDNA-sqk-lsk109-GDE_9063_v109_revAJ_14Aug2019-minion.pdf.pdf) · [Oxford Nanopore revision index](https://nanoporetech.com/document/gDNA-sqk-lsk109?format=versions)

The middle fragment has a separate NlaIII site at each retained contact. The two outer fragments show the site that faces the middle fragment. The outer genomic flanks stop at the edge of the displayed windows, with no assigned native terminal bases. The [NEB Technical Reference, printed p. 44](https://media.neb.com/m/bd28765a734dba9/original/us_neb_catalog_technicalreference_2025_26.pdf#page=46) shows cuts after CATG on one strand and before GTAC on the strand drawn in the reverse direction, giving 3′ CATG overhangs.

🟡 The ligation scene now shows one doubly adapted concatemer. Each end carries the inferred 22-base AMX arm `{{= pore_c.AMX_TOP_ARM }}` (top strand 5′ end) and its reverse complement `{{= pore_c.AMX_BOTTOM_ARM }}` (top strand 3′ end), joined through the adapter dT and the insert dA. The arm is the interval shared by ONT’s Dorado 2.1.0 SQK-LSK109 front motif (`{{= pore_c.DORADO_FRONT }}`, which ends in the arm plus dT) and rear motif (`{{= pore_c.DORADO_REAR }}`, the insert dA plus the reverse complement of the arm); model check: {{= pore_c.DORADO_MOTIF_SUPPORT }}. These are software recognition templates, not oligo orders, and the two extra 5′ front-motif bases are not used. The readout strand therefore begins and ends at the inferred arms, which are view boundaries: the AMX bodies, motor-bearing leader and distal occupancy stay unassigned, and molecules with one adapter are not drawn. The earlier one-end description follows.

The ligation scene follows one representative motor-facing AMX joint. Its inferred adapter dT pairs with the complementary concatemer strand’s terminal dA. The motor-facing strand retains both CATG junctions through ligation, recovery and MinION loading. The opposite adapter strand’s continuity at the joint, full motor-adapter sequence, distal occupancy and precise loading conditions remain open. [ONT Rev AJ genomic guide, Adapter ligation and clean-up](https://crtp.ccr.cancer.gov/wp-content/uploads/fsgc-protocols/gDNA-sqk-lsk109-GDE_9063_v109_revAJ_14Aug2019-minion.pdf.pdf)

GEO GSM4490689 describes Guppy 3.4.0rc3 in high-accuracy mode. The ENA report groups 21 single-read MinION runs under SRX8156771. The original FASTQ stems in the NCBI SRA package match the enzyme-labelled GEO output filenames for all 21 runs. The match assigns 13 runs to NlaIII, six to DpnII and two to HindIII, in agreement with published Extended Data Fig. 1. The NlaIII runs include SRR11589390 (230ad.fastq) and SRR11589409 (03044.fastq). The specific Guppy adapter settings and retained adapter extent remain unassigned. No read contents were sampled. [GEO GSM4490689](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4490689) · [NCBI SRA experiment package](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=10634004&retmode=xml)

The historical workflow's GM12878/NlaIII example supplies a basecalled FASTQ input to the read catalogue command. The period filter implementation passes or rejects each whole record by read length. The published Methods describe split alignments and downstream contact calling. The example configuration does not identify a particular archived run or its Guppy invocation. [Pinned author example](https://github.com/nanoporetech/Pore-C-Snakemake/blob/8d18f2d977b23cd748cf61024384c58049e5b314/basecalls.tsv) · [Pinned author FASTQ import rule](https://github.com/nanoporetech/Pore-C-Snakemake/blob/8d18f2d977b23cd748cf61024384c58049e5b314/rules/reads.smk) · [Pinned author length filter](https://github.com/nanoporetech/pore-c/blob/d59231ada5923e99182bcf0efb65bc35f2cc26c8/src/pore_c/analyses/reads.py#L89)

The original paper’s protein degradation and purification section transfers
the reverse-crosslink mixture and adds a water rinse of the original tube
before phenol–chloroform extraction. The workflow retains the intact
concatemer through that handoff. Rev AJ pp. 12–14 also separates SpotON
flow-cell priming with Flush Buffer and Flush Tether from mixing the DNA
eluate with Sequencing Buffer and Loading Beads. The guide first adds
800 µL and later 200 µL through the priming port. It mixes 12 µL adapted
DNA with Sequencing Buffer and Loading Beads and delivers the resulting
75 µL through the SpotON sample port. The graph shows these as inferred
guide-based handoffs. The study leaves its historical loading recipe open.
[Published Methods](https://doi.org/10.1038/s41587-022-01289-z) · [Rev AJ SpotON guide](https://ostr.ccr.cancer.gov/wp-content/uploads/2023/06/gDNA-sqk-lsk109-GDE_9063_v109_revAJ_14Aug2019-minion.pdf.pdf#page=12)

The current public Guppy guide names AMX as an example of an adapter
whose signal can be trimmed before basecalling. Its configuration and
expert settings describe a signal-level choice. This legacy help page
has later sections under the printed GPB_2003_v1_revAX_14Dec2018 header.
It does not establish a default or the exact executed trim for release
3.4.0rc3. The downstream whole-read length filter operates on called
sequences after this stage.
[ONT Guppy protocol](https://nanoporetech.com/document/Guppy-protocol)

## SQK-LSK109 stock identity and retained loading aliquot

ONT’s 2019-priority publication US20240240245A1, paragraph [0404],
identifies AMX as the ordinary commercial adapter in SQK-LSK109.
The same paragraph distinguishes its tested adapter variants. The
current ONT chemistry document also distinguishes the subsequent
SQK-LSK110 AMX-F stock from SQK-LSK109. These documents corroborate the
commercial stock name. They leave the ordered historical AMX strands,
motor contact and occupied ends of the GM12878 library open.
[ONT’s published application, commercial comparator paragraph](https://patentimages.storage.googleapis.com/7a/20/fd/6891f06896a111/US20240240245A1.pdf#page=35)
· [ONT chemistry document, legacy ligation kits](https://nanoporetech.com/document/chemistry-technical-document)

The Rev AJ procedure puts the Qubit measurement on a separate 1 µL
aliquot after recovering the adapted DNA from the cleanup beads. A 12 µL
portion of the retained library enters the guide-based loading mix. The
guide offers Long Fragment Buffer to enrich fragments around 3 kb and
longer, or Short Fragment Buffer to retain all lengths. The original
study specifies a 1.5 kb pre-library SPRI threshold. Its post-ligation
wash and Qubit choices remain unassigned.
[Rev AJ adapter cleanup, pp. 9–10](https://ostr.ccr.cancer.gov/wp-content/uploads/2023/06/gDNA-sqk-lsk109-GDE_9063_v109_revAJ_14Aug2019-minion.pdf.pdf#page=9)

The period Rev T MinION guide also permits omitting the end-preparation cleanup. In the illustrated cleanup route, it recovers 61 µL of end-prepared eluate, measures 1 µL separately by Qubit, and transfers the remaining 60 µL to AMX ligation. The graph shows this allocation as a guide-based inference. The archive is a March 2020 export with printed pp. 2–23 and no front page. The surviving headers identify `GDE_9063_v109_revT_14Aug2019`. Its AMX, LFB/SFB recovery and SpotON workup are consistent with the relevant Rev AJ handoffs. The study leaves the deployed guide revision and cleanup choices unassigned. [Period Rev T guide, printed pp. 8–15](https://raw.githubusercontent.com/chrishah/AMEB_2020_practical/253cd8ba81c82aadbc0970288bc2acdf22a130c3/assembly-long/MinION/Lab/gDNA-sqk-lsk109-GDE_9063_v109_revT_14Aug2019-minion.pdf)

The manufacturer’s much later Dorado 2.1.0 custom adapter example lists the SQK-LSK109 front motif `AATGTACTTCGTTCAGTTACGTATTGCT` and rear motif `AGCAATACGTAACTGAACGAAGT` in the orientation searched near each named read end. The same example permits the two motifs for SQK-PSK004. These are software recognition templates for called sequence. The original Pore-C library’s AMX oligo orders, molecule-specific occupancy, and Guppy 3.4.0rc3 clipping remain open. No Pore-C reads or signal were sampled. [ONT Dorado 2.1.0, example custom adapter/primer file](https://software-docs.nanoporetech.com/dorado/2.1.0/barcoding/custom_primers/#example-custom-adapterprimer-file)

## AMX leader (2026-12-20)

🟡 The Dorado LSK109 front template (5′-AATGTACTTCGTTCAGTTACGTATTGCT-3′)
has five bases, AATGT, 5′ of the inferred AMX arm and dT. The leader row
now draws those five bases (inferred) at the junction with the arm. 🔴 The
rest of the AMX leader is kept as a placeholder because ONT does not
disclose its sequence, its non-DNA components or how the motor protein
is attached. No vendor document, software template or read evidence
reviewed supplies those bases.

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 The AMX top strand now starts with the `AATGT` bases of ONT's Dorado SQK-LSK109 front template (`AATGTACTTCGTTCAGTTACGTATTGCT`, class b: Dorado v0.7.0 `AdapterDetector.cpp` l.49 and the Dorado 2.1.0 custom-primer documentation), followed by the 22-nt arm and the 3′ dT; the 22-nt partner strand comes from the rear template. Drawn inferred for the study's R9-era kit (SQK-LSK109). The former separate `AMX leader` row is replaced by the AATGT bases on the strand itself.

🔴 Still not published by ONT (class e): the motor protein and its loading, the leader and spacers 5′ of the drawn start, any modifications, and the partner strand's 3′ continuation or tether contact. The WO2018060740 SK007 patent adapter (class c) is not drawn as kit sequence. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
