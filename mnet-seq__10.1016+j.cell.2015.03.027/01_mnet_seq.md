# mNET-seq

[Nojima et al., Cell (2015)](https://doi.org/10.1016/j.cell.2015.03.027) profiles native Pol II-associated RNA, including cotranscriptional processing intermediates. It is distinct from Mayer's human NET-seq library and does not inherit its linker, UMI, RT primer or circularization route.

## Selected 2015 chemistry

🟢 The defining main article (JATS lines 83, 199–211) and Extended Experimental Procedures (Document S1, current text lines 2497–2510) specify:

1. Wash isolated chromatin (from ~1.6 × 10^8 cells) in 1× MNase buffer, digest with MNase (40 U/µl, 37 °C, 90 s, 1,400 rpm) and stop immediately with 25 mM EGTA.
2. Centrifuge (13,000 rpm, 5 min) and collect the soluble chromatin supernatant; dilute in 9 ml NET-2 and immunoprecipitate the selected Pol II CTD state with antibody-conjugated beads (40 µg antibody, 4 °C, 1 h); wash six times with NET-2 and once with PNKT.
3. Treat the washed immunoprecipitation beads with **T4 PNK, 3′ phosphatase minus**, and ATP. This phosphorylates RNA 5′ ends before extraction while preserving the informative Pol II-protected 3′ hydroxyl.
4. Wash once with NET-2, extract RNA with Trizol, resolve on an 8% acrylamide/7 M urea gel, elute the 35–100-nt interval (1 M NaOAc, 1 mM EDTA) and ethanol-precipitate.
5. Prepare libraries using the named TruSeq Small RNA kit and sequence paired reads on HiSeq 2000/2500.

The former repository model extracted RNA before a generic kinase reaction. It also supplied an eight-base index through a shared helper. These were repository modelling errors, not publication errors. The new graph owns its route and keeps unassigned molecular details as explicit roles.

## Positive kit-family information and version boundaries

🟢 The recovered manufacturer guide is **15004197 Rev. C, March 2011**, mirrored by Boston University. It describes sequential 3′/5′ adapter ligation, truncated T4 RNA ligase 2, kit T4 RNA ligase with ATP, SuperScript II, RT/PCR and a six-base RPI index family. Its title identifies its own edition, not the exact guide or kit lot used in 2015.

🟢 The current official manufacturer sequence table, document **1000000002694 v22**, prints these family references:

- RA5 (RNA): `GUUCAGAGUUCUACAGUCCGACGAUC`.
- RA3 (DNA): `TGGAATTCTCGGGTGCCAAGG`.
- RTP: `GCCTTGGCACCCGAGAATTCCA`.
- RP1: `AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA`.
- RPI: `CAAGCAGAAGACGGCATACGAGAT[6 bases]GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA`.

These are source-positive manufacturer-family data. The visible workflow uses the April 2015 confirmation below for the inferred RA3 junction. They do not identify a selected sample index, exact historical modifications or the physical sequencing primers for that experiment. The declaration leaves the ordered 2015 endpoint unassembled; it does not call these sequences unpublished.

🟢 The separately recovered [Nojima et al. 2016 detailed protocol](https://doi.org/10.1038/nprot.2016.012), PMC5152764, is a successor. Its author PDF steps 69–95 names deletion-mutant ligase for RA3, wild-type ligase for RA5, SuperScript III, RP1/RPI, a partial RT transfer with a retained remainder and final gel selection of 150–230-bp product excluding 120–125-bp background. Those enzyme, transfer and gel details are not automatically assigned to the 2015 implementation. The difference from the 2011 manufacturer guide is retained as source-version context, not labelled a publication error.

## Published source difference

The defining article (JATS line 201) and original Document S1 (text line 2502) specify **0.1% Triton X-100** in the PNKT bead wash. The repeated mNET-seq extraction paragraph in the deposited GSE60358 metadata instead specifies **0.05%**. Both original values are retained in a public schematic notice. The graph preserves the physical wash and phosphorylation order without selecting this concentration; the actual experimental value remains unresolved. No typographical error is assumed.

The same sources also differ in the MNase-buffer chromatin wash: **100 µl** in the article (JATS line 201) and Document S1 (text line 2498), **1 ml** in the GEO paragraph repeated for 18 samples. This is also shown on the schematic; the graph selects no wash volume. The GEO paragraph renders several other microlitre/microgram amounts as ml/mg (500 ml PNKT, 100 ml PNK mix, 40 mg antibody, 40 u/mL MNase), so those unit renderings are not interpreted as dose changes. The PNK amount printed in the article (0.05 U/ml) is transcribed but not assigned as a model concentration.

## Readout and molecule fates

🟢 The defining processing section states that **Read 2's first base** marks the RNA 3′ end; Read 1 supplies strand direction. Exact acquisition cycles and index reads remain unassigned in this model. Figure S1's explicit 51-base statement describes the separate ChrRNA-seq panel and is not silently transferred to mNET-seq.

The insoluble chromatin pellet, unbound immunoprecipitation material and excluded RNA gel intervals are physical separations. Adapter trimming, exclusion of short/unpaired reads, mapping and keeping the informative nucleotide are computational operations. They do not imply molecular discard. Signals from processing intermediates are not all equated to polymerase positions.

## Supplement and linked-source scope

The separate original Table S1 is a six-factor CPA CLIP peak-position result table, not an oligo table; both readers inspected its complete body. Document S1 contains the original article, extended methods and Figures S1–S7. Its siRNAs, validation RT-PCR primers and ChIP primers have distinct experimental roles and are not assigned as sequencing-library oligos.

Original GSE60358 metadata contains 28 samples, including 18 mNET-seq extraction descriptions and ten comparator/control descriptions; its instrument fields report HiSeq 2000 and HiSeq 2500. RAW archives and processed bigWig files were not downloaded. Identified linked predecessors, remaining figure contents, experiment-level metadata and software/vendor scope remain explicitly pending in the source review. No source absence is accepted from an unassigned study revision or sample member.


## 2026-11-17 — visible PolII-associated RNA end preparation

🟢 Re-read defining published PMC4410947 Results83, Method201 and preprocessing209,
with the retained source/model version boundaries. Mandatory bundle scraper rerun;
the20MB GEO text was skipped by its default size guard and is not counted as a
fresh full inspection in this pass. The attempted old supplementary line range
on the short mmc1 text contained no content; it is not counted as a newly read
extended-method section. One defining original supports the added steps. Existing
independently sourced discrepancy records and vendor/successor comparisons remain
unchanged current context, not new absence conclusions.

Eight connected visible molecular steps now show MNase soluble-complex recovery,
PolII CTD-state immunoprecipitation, on-bead5′phosphorylation, extraction/35–100nt
selection and the qualified kit/paired-read boundary. T4PNK is explicitly
3′phosphatase-minus; the informative RNA3′OH class is retained. ATP is corrected
from a condition port to a molecular structural phosphate donor in that actual
reaction. Focused behavior checks guard that distinction and rendering checks
ensure every pre-existing source-discrepancy/annotation slot remains present.

The actual2015 ordered polymers, occupied junctions, selected index member and
acquisition cycles remain unassembled. The page does not use dated2011 or current
manufacturer-family references, or the2016 successor's enzymes/transfers/gel cut,
as proof of the actual2015 molecular recipe. In particular no family-derived
terminal nucleotide or RT-primer footprint is silently assigned. Source Read2's
first base reports the informative RNA3′end; not every processing-intermediate
end is interpreted as an elongating-polymerase coordinate. Computational trimming
and read filtering remain distinct from physical molecular recovery.

Both existing PNKT detergent and chromatin-wash-volume source discrepancies are
rendered through their graph-owned notices. No source values are silently corrected,
no imported human NET-seq circularization/linker route is reinstated, and no
complete molecular or missing-information validation is claimed.

The defining Results83 also explicitly identifies MNase-generated RNA5′OH. The selected post-MNase reference now shows that5′OH-to5′P change; it does not assign a5′OH to the initial uncut RNA.

## RA3 sequence in the original library route

The 2015 article’s extended methods name TruSeq Small RNA, and Illumina’s April 2015 Small RNA v1.0 release notes list the same TruSeq Small RNA adapter bases as the current RA3 sequence table. The workflow now shows the inferred 5′ end of the RA3 DNA attached at the protected RNA 3′ end and retains it during the subsequent 5′ ligation. The 5′ ligation view shows the phosphorylated RNA end meeting the RA5 3′ joining end, followed by a separate product with the junction marked. Exact ordered modifications, RA5 bases, primer and index assignments, and sequencing acquisition remain open. [April 2015 Illumina release notes](https://emea.support.illumina.com/content/dam/illumina-support/documents/documentation/software_documentation/basespace/small-rna-v1-0-release-notes-15061994-a.pdf#page=2) · [Illumina sequence table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)

## Kit-family reverse-transcription contact

The Cell Methods name the TruSeq Small RNA manual for library preparation.
Illumina's 15004197 Rev. C guide, “Perform Reverse Transcription,” combines
RTP with the doubly adapter-ligated RNA. The vendor oligo table prints an RTP
whose terminal 21 bases are complementary to the RA3 body. The workflow now
shows the local duplex, leaving the primer's initial G outside that paired
window. The diagram does not assign a chemical modification or base beyond
the documented RA3 body. Exact historical kit assignment, primer occupancy
and the post-RT PCR product remain open.

The cited 2013 Nojima supplement's Table S1 lists linker and primer orders
for CLIP-seq and PCR assays. The Cell Methods cite that predecessor for
chromatin and nucleoplasmic RNA preparation. Its CLIP-seq oligos do not
establish the 2015 TruSeq library orders.
[Illumina oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)
[Nojima et al. 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3644702/)

The original mNET-seq Methods specify a single NET-2 wash of the
kinase-treated beads before TRIzol extraction. The graph now follows
the washed beads into extraction and keeps the removed wash separate
from the extraction residue. The selected RNA continues into the
35–100-nt gel interval. [Original mNET-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4410947/)

The defining mNET-seq Methods (PMC4410947, line 201) orders Pol II
immunoprecipitation, six NET-2 washes, and one PNKT wash before on-bead
kinase treatment. The schematic separates capture from this sequential
wash and follows the washed bead fraction into kinase. The PNKT
concentration discrepancy and component-specific recovery remain open.

## Inferred paired library boundaries

The selected 2015 workflow names the TruSeq Small RNA kit. Its separate
manufacturer oligo table gives the RA5, RA3, RTP, RP1 and RPI family
sequences. The open view shows the inferred RA5 branch on the same RNA
already carrying RA3, then the RTP copy and successive RP1/RPI contacts.
Both outer flow-cell sequences and a six-base RPI-family window are
carried through gel recovery to the loaded duplex. The actual primer
orders, index member and acquisition remain open.

The RA5-side Read 1 footprint and RA3-side Read 2 footprint face into
opposite ends of the protected RNA-derived interval. Read 2 begins at the
copied RNA 3′ end that the study retains during analysis.
[Original methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4410947/) ·
[Illumina oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)

## Standard TruSeq Small RNA components (2026-12-20 unresolved-primer round)

🟡 Under the 2026-12-20 standard-vendor-chemistry rule, the RA3, RA5, RTP, RP1 and RPI
components are drawn as the standard Illumina TruSeq Small RNA sequences, marked inferred,
with the study's kit named; no exact 2015 manual revision is required. The page no longer
labels these components "unassigned". The library PCR now checks the RP1 3′ contact on the
copied RA5 interval of the first-strand cDNA (`StrandPCRGeometry`); the RPI contact on the
RP1 daughter stays in the detail view. 🔴 Nojima et al. do not report which RPI index each
sample used (drawn as N6), the acquisition cycle counts, or the reverse transcriptase and
PCR mix formulation; Illumina does not print the adapters' terminal modifications.
