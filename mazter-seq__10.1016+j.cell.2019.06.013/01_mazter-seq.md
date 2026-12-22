# MAZTER-seq

Garcia-Campos et al., *Deciphering the “m6A Code” via Antibody-Independent Quantitative Profiling*, Cell (2019), [defining article](https://doi.org/10.1016/j.cell.2019.06.013).

## Sources inspected

🟢 The [institutional copy of the publisher PDF](https://weizmann.elsevierpure.com/ws/portalfiles/portal/111306132/ss_Cell_DecipheringThe-m6ACode_PV2019.pdf) identifies itself as the version of record and prints the defining DOI, article, STAR Methods and supplemental figure captions. Read Results p732 (text lines188–219), discussion limitations (2755–2784), the resource-table oligo referrals (3148–3183), Methods “mRNA preparation”, “MazF digestion”, “RNA barcoding”, “mRNA m6A immunoprecipitation”, and “Library preparation” (3330–3376), sequence-bias controls (3377–3386), and cleavage-efficiency analysis (3464–3486). These are specific inspected sections, not a complete source review.

🟢 The publisher supplement mmc7 contains the five orders named in the Library Preparation Methods. The workbook uses the worksheet name `TableS6` and the STAR Methods refer to Table S7. The source rows identify each library reagent by name and use. [Publisher workbook](https://ars.els-cdn.com/content/image/1-s2.0-S0092867419306762-mmc7.xlsx)

| Library oligo | Published order 5′→3′ |
|---|---|
| 3ILL adapter | `/5Phos/NrNrNrNrNrNrNrNrNrNrArGrArUrCrGrGrArArGrArGrCrArCrArCrGrUrCrUr/3SpC3/` |
| rTd cDNA primer | `AGACGTGTGCTCTTCCG` |
| 5ILL adapter, 5iLL-22 in Methods | `/5Phos/AGATCGGAAGAGCGTCGTGTAG/3ddC/` |
| Library PCR F | `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT` |
| Library PCR R | `CAAGCAGAAGACGGCATACGAGATCCTGGTAGGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT` |

🟡 The terminal fixed RNA in 3ILL pairs with the full rTd DNA primer. The displayed extension copies the remaining fixed adapter bases and represents the variable tract and insert with paired unknown bases. Sample-specific barcode membership, native reverse-transcription extent and exact sequencing readout remain open. No reads were sampled.

The linked preprint is superseded and excluded. No preprint oligos are substituted. External originals and the retrieval manifest remain outside this checkout; see [retrieval manifest](ref/MANIFEST.md).

## What is new

🟢 MazF preferentially cuts immediately before an unmodified ACA motif; first-position m6A protects that site. The readout is fragment-start/end and read-through coverage, rather than a chemically converted sequencing base. The source reports incomplete, sequence/structure-dependent ACA cleavage and low non-ACA cleavage. Thus an uncut ACA is not by itself a methylation call, and the model does not predict all cuts or molecular fractions.

🟡 A local selected-event constructor validates an internal ACA, returns the two RNA substrings without loss or reordering, and rejects calling a protected first-A m6A site that susceptible event. It deliberately assigns no newly formed phosphate/hydroxyl chemistry. The drawn fragments are symbolic; they do not represent a study transcript. Uncut and protected RNA remains in the physical mixture.

## No-IP library route

1. 🟢 Enrich poly(A) RNA from extracted total RNA using the source input-dependent mRNA enrichment kit. Heat-denature, then digest with source MazF at the printed incubation conditions. Recover RNA with RLT/ethanol/MyOne SILANE cleanup. Purification does not prove that all uncut RNA is removed.
2. 🟢 Treat with FastAP, T4 PNK and Turbo DNase, then clean up. The source calls the product dephosphorylated RNA. Exact MazF terminal chemistry and the complete end-repair mechanism remain unassembled here.
3. 🟢 Combine repaired RNA with the RNA adapter named 3iLL, heat and snap-cool together, then add T4 RNA ligase1. This thermal step does not establish an annealed duplex geometry. Purify and pool source barcoded samples. The printed order establishes the mixed DNA/RNA adapter and its terminal modifications. Exact sample barcode identities remain open. No UMI is inferred from the word barcoding.
4. 🟢 For this no-IP route, proceed directly to library preparation. An optional branch instead allocates input/IP material and performs two antibody-IP rounds; that branch is not represented in this graph.
5. 🟢 Prime cDNA synthesis from the RNA adapter with the source rTd DNA primer and SuperScript III. Omit heat inactivation to preserve the RNA/cDNA hybrids. Treat residual primers with ExoSAP-IT, stop with EDTA, then hydrolyse RNA with NaOH and neutralize. RNA/primer-derived products remain molecular material until the physical cDNA cleanup.
6. 🟢 Ligate the source 5iLL-22 DNA adapter to the cDNA 3′ end with T4 RNA ligase1; clean up. Amplify with source primers F/R and KAPA HiFi HotStart ReadyMix for {{= mazter.PCR_CYCLES }} cycles, then AMPure-clean and assess the library.

The graph follows the source operations through the library but shows the selected adapter junctions and checked rTd contact. For a selected precursor, PCR F first pairs to the published 5ILL adapter. PCR R then pairs to the copied rTd interval and its four adjoining bases. A subsequent extension from full-length PCR F produces the complementary strand of the primer-bounded duplex. These are successive molecular events in the same reported PCR. The diagram carries that representative duplex through purification and library allocation. The sample-specific run geometry remains open, so the protocol stays disabled.

## Sequencing and interpretation

🟢 Published Results specify paired-end sequencing; Methods name NextSeq500. The standard TruSeq Read 1 and Read 2 primers pair across their full lengths on opposite strands of the selected PCR duplex. Read 1 faces the copied insert and Read 2 faces the adapter-variable tract preceding the insert. 🟡 Library PCR F and R in the publisher workbook are the standard TruSeq universal and indexed P7 primer orders, so under the 2026-12-20 standard-vendor-chemistry rule the page draws the standard Illumina Read 1, Read 2 and Index 1 primers as inferred contacts on that duplex. The Index 1 primer pairs on the PCR R arm next to its 8-base internal index interval. Instrument cycles are not published (the archive stores 42 + 42 bases), and Index 1 acquisition and the sample assignment of the index remain open. ACA-site start/end versus read-through counting is computational; it does not physically remove uncut molecules. The quantifiable site-distance threshold is library-dependent in the published analysis, not a universal fixed biological cutoff.

## Deferred questions

- Resolve the library’s sample-specific barcode and index assignments. The whole mmc7 workbook was read on 2026-12-20 and contains no sample-assignment table (single pass; no absence claim). The IVT route remains outside this model.
- Inspect the directly cited Imanishi et al.2017 MazF methyl-sensitivity original and historical reagent documentation for the terminal chemistry; no mechanism is asserted from the reagent name alone.
- Inspect remaining original figures/tables and the optional IP/calibration routes and their source-linked predecessors. Published discrepancy: Results describe the synthetic calibration RNA as 88 nt, whereas the IVT Methods describe 103 nt; the printed mmc7 IVT1 and IVT2 orders are each {{= len(mazter.IVT1) }} nt, agreeing with Results. The model does not reconstruct those controls; the conflict is shown on the page and in the central discrepancy register.
- Reconstruct actual index membership and the instrument cycle layout. A second independent source/linked-material review has not occurred; no missing-information claim is accepted.

## Bounded publication review, 30 October 2026

The DOI-qualified institutional published PDF was re-read at STAR Methods3330–3378: IVT control context, mRNA/MazF treatment, barcoding/pooling and the selected no-IP library preparation. Mandatory bundle scraping was repeated. This pass read one actual published original; it did not reuse the superseded preprint or treat unrelated sequence-bias/validation oligos as the library adapters.

The actual source repeatedly refers to TableS7 for 3iLL, rTd, 5iLL-22 and PCR F/R polymers. Required `table_s7` remains, with unresolved exact attachment identity: the manifest records HTTP403 for the actual published supplement index, not a failed request to a guessed workbook URL. This does not establish that TableS7 is inaccessible everywhere or that the authors omitted it. Its complete modified library oligos remain necessary to discharge the current model's declared exact-polymer scope.

The available main positively describes RNA barcoding/pooling, SSIII RT, ExoSAP-IT/EDTA, NaOH/HCl, cDNA ligation, 13-cycle KAPA PCR, AMPure cleanup, Qubit/TapeStation and NextSeq500. That preparation/readout remains distinct from exact full adapter/primer geometry, physical source pool/stock/QC/loading accounting and the optional IP/IVT controls. The graph remains private with its actual unassembled sequencing handoff. No modern kit, MAZTER-relative method or preprint supplies unreviewed TableS7 content; no source-absence claim is accepted.


## Publication readiness

The private preview now includes one possible ACA cleavage event on the separate synthetic RNA from the published sequence-bias experiment. The RNA is shown with uracil and the original four variable bases on each side of the fixed ACA. This control contributes no adapters, primers or molecular population to the no-IP library graph. The no-IP graph now shows physically separate Qubit and TapeStation aliquots and the paired-end NextSeq 500 library allocation.

The cited Imanishi et al. supporting information distinguishes a fluorescent ACA substrate from its `(m6A)CA` counterpart and identifies the Takara reagent. Those experiments support assay attribution. They supply no evidence for the 2019 library oligos or the chemistry of the modeled library junctions. [Imanishi et al. supporting information](https://www.rsc.org/suppdata/c7/cc/c7cc07699a/c7cc07699a1.pdf)

The published Table S7 still blocks release. This pass did not identify a readable publisher workbook in the Cell, ScienceDirect, or institutional routes. Historical delegated mRNA capture and SuperScript III procedures remain further source obligations.

The published STAR Methods (local text lines 3350–3354 and 3368–3377) support
separate views for the repaired RNA and 3iLL stock, then for cleaned
single-stranded cDNA and 5iLL-22 stock. The private preparation now carries
the selected adapter-bearing cDNA into PCR and marks its described 3′ adapter
attachment. Exact bases and end chemistry at either attachment remain open.

The Weizmann institutional publication record lists the final article PDF as
its only file. The publisher records and the checked candidate CDN workbook
route did not provide an inspectable Table S7 in this pass. The candidate URL
is unverified as a locator for that table. No public sequencing reads were
sampled while the procedural source review is open.
[Weizmann publication record](https://weizmann.elsevierpure.com/en/publications/deciphering-the-m6a-code-via-antibody-independent-quantitative-pr/)

The no-IP graph now shows the regional first-strand hybrid and retains
it through primer digestion until alkaline RNA hydrolysis. The STAR
Methods specify rTd pairing to 3iLL. The named SuperScript III
18080-093 insert (rev. 7 December 2004) covers first-strand synthesis.
The source-specific primer, paired bases and extension extent remain
unresolved behind Table S7. The published Cell index did not supply a
readable copy in this pass. GEO GSM3723218 points to SRX5688890 and
confirms NextSeq 500 library metadata. No reads were sampled while
Table S7 and tied procedural sources remain open.
[SuperScript III insert](https://assets.thermofisher.com/TFS-Assets/LSG/manuals/superscriptIII_man.pdf) · [GEO sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3723218)

## Sequence-bias control primer contact

The published STAR Methods section “De novo reconstruction of MazF sequence
biases” gives both the synthetic RNA and its RT primer. The private control
workflow computes the 19-base pairing interval at the original 3′ end of the
selected downstream fragment and shows the remaining primer bases as a 5′
tail. This is a local inferred contact in the independent control. Extension
extent and occupancy remain unassigned. The control orders supply no
production 3iLL, rTd or 5iLL-22 sequence evidence.
[Published STAR Methods, p. e4](https://weizmann.elsevierpure.com/ws/portalfiles/portal/111306132/ss_Cell_DecipheringThe-m6ACode_PV2019.pdf)

The published supplement index on Cell and the same article on
ScienceDirect remained inaccessible. The first author's publication page
points to the Cell article and supplies no independent Table S7 attachment.
No public reads were sampled. Table S7 and historical library source
obligations remain open, so the protocol stays disabled.
[Cell article](https://www.cell.com/cell/fulltext/S0092-8674(19)30676-2) ·
[First author's publication page](https://angelcampos.github.io/publication/2019-06-27_DecipherM6A_Cell)

## Ligation-active ends

The published STAR Methods name NEB M0437M for both no-IP library ligations. Its manufacturer reference supports a single-stranded 5′ phosphoryl donor joining a single-stranded 3′ hydroxyl acceptor. The revised diagram shows this inferred active end class for 3iLL and end-repaired RNA, then for 5iLL-22 and cleaned cDNA. It marks both resulting bonds. The view assigns the ends required for the selected successful attachments. Exact ordered adapter polymers, terminal modifications, ligation occupancy and PCR contacts remain open pending Table S7. No public reads were sampled.

[Published STAR Methods, p. e4](https://weizmann.elsevierpure.com/ws/portalfiles/portal/111306132/ss_Cell_DecipheringThe-m6ACode_PV2019.pdf) · [NEB M0437M](https://www.neb.com/en-us/products/m0437-t4-rna-ligase-1-ssrna-ligase-high-concentration)

The published STAR Methods distinguish the EDTA stop after ExoSAP,
alkaline RNA hydrolysis and HCl neutralization. The private model
carries the stopped digest and then the neutralized cDNA mixture
through separate steps. Hydrolysis products remain present until the
subsequent silane cleanup. Table S7 remains required for the native
attachment and primer geometry.

### RNA recovery and matched human acquisition

The published MazF digestion and RNA barcoding Methods describe SILANE
capture, ethanol washing and water elution for each of the three RNA
cleanups. The model now follows the bead-bound RNA through wash and elution
before passing the recovered liquid to the next reaction. The ligated RNA
uses a different capture ethanol addition from the digest and repaired RNA.
[Published STAR Methods](https://weizmann.elsevierpure.com/ws/portalfiles/portal/111306132/ss_Cell_DecipheringThe-m6ACode_PV2019.pdf)

GSM3723218 identifies the wild-type human embryonic stem-cell replicate.
The matched ENA run XML for SRR8903048 describes an 84-base spot with
forward and reverse reads starting at coordinates 1 and 43. The
deposited layout is 42 bases per mate on NextSeq 500. Instrument cycles,
index acquisitions and loaded primer stocks remain open.
[GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3723218) · [ENA run XML](https://www.ebi.ac.uk/ena/browser/api/xml/SRR8903048)

### Small-input capture and selected duplex readout

🟡 The named mRNA-DIRECT 61012 guide verifies the bead-bound dT25 probe. The preview shows its full contact on a selected sufficiently long poly(A) tail. The study also names a separate large-input kit, and the archived replicate does not assign the capture kit or tail occupancy. [Thermo Fisher 61012 guide](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/dynabeads_mRNA_direct_man.pdf)

🟡 The inferred standard TruSeq Read 1 starts in the copied insert. Read 2 first passes through the ten-base variable 3ILL tract and enters the insert in the opposite direction. The diagram derives these boundaries from the same PCR product carried into the sequencer. These are inferred standard Illumina contacts; the cycle mask and index acquisition remain open. No reads were sampled because the selected source review still has delegated procedures to check. [Defining Methods](https://weizmann.elsevierpure.com/ws/portalfiles/portal/111306132/ss_Cell_DecipheringThe-m6ACode_PV2019.pdf)

### Cited first-strand procedure

The STAR Methods identify standalone SuperScript III 18080-093 and
delegate to its first-strand procedure. The matching Invitrogen guide
covers nucleotides, first-strand buffer, DTT and RNase inhibitor. The
workflow keeps the published rTd primer and the study’s 50 °C incubation
with no heat inactivation. ExoSAP acts on the retained RNA–cDNA mixture.
The exact run primer, programmed cycles and index acquisition remain open.
[Invitrogen guide, pp. 1–2](https://www.thermofisher.com/TFS-Assets/LSG/manuals/superscriptIII_man.pdf)

Read alignment and cleavage scoring use different coordinates from the
reference primer diagram. The aligned first-mate start and second-mate
end delimit fragment coverage. The analysis compares ACA-site end counts
with coverage at the same site, with neighboring ACA sites and sequence
context determining which comparisons are usable. The hESC wild-type
replicate 3 archive stores fixed 42-base mates.
[Published STAR Methods, Read Alignment and Cleavage efficiency](https://weizmann.elsevierpure.com/ws/portalfiles/portal/111306132/ss_Cell_DecipheringThe-m6ACode_PV2019.pdf)
