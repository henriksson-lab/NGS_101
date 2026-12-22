# SUGAR-seq

Defining original: **SUGAR-seq enables simultaneous detection of glycans, epitopes, and the transcriptome in single cells**, DOI[10.1126/sciadv.abe3610](https://doi.org/10.1126/sciadv.abe3610).

Capped source/model pass,2026-10-29. Private and incomplete;structural graph validity is separate from source completeness. No missing-information claim has passed the two-reader gate.

## Originals inspected

- `sciadv.abe3610_PMC7895430.xml`: Published article Results78–90/Fig1A and Methods160–162: biotinylated/nonbiotinylatedL-Pha, cold washes, anti-biotin/epitope/hashtag staining, 5prime Chromium GEX/TCR/combinedADT–HTO library branches and named indexkit. Separate validation assays not imported into SUGAR acquisition.

## Chemistry and scope

🟢 This preparation converts glycan affinity recognition into an antibody-tag readout. Surface glycans bind L-Pha; biotinylated lectin is then detected by an anti-biotin oligo-antibody. Glycan, lectin, biotin, antibody and DNA tag remain distinct physical components. The source does not establish a covalent glycan–DNA or glycan–RNA product, one DNA tag per glycan, complete binding occupancy or perfect specificity. The local qualitative reporter complex preserves those limits.

🟢 FACS-sorted TILs are incubated with biotinylated/nonbiotinylatedL-Pha at1:5,1µg/ml,20min on ice. Three coldPBS washes precede cellhashing/CITE-seq antibody staining. Source Results identifies anti-biotin,PD-1,TIM3 reporters;stained cells are washed,counted and loaded at~1000cells/µl. Unbound lectin/antibodies are removed only at actual washes. Secondary reporter binding is separate from original lectin–glycan affinity binding.

🟢 The main specifies 5′ SingleCellV(D)J withFeatureBarcoding for GEX,TCR and surface features. This is not a license to reuse a3′ CITE-seq size selection or a modern kit recipe. The source separately prepares GEX,TCR enrichment with the mouseTcellV(D)J kit,and one combined5′HTO/ADT library with the5′FeatureBarcodeLibraryKit, indexed using i7MultiplexKitNSetA. These remain source-named operational continuations with exact capture/RT/primer/fragment/cleanup geometry unassembled. The matching single-index manufacturer guide separates the amplified preparation into a cDNA pellet and a transferred feature-DNA supernatant at its SPRIselect cleanup. The model adopts this routing as an inference. The cDNA fraction supplies GEX and TCR aliquots, while the feature-DNA fraction supplies the combined ADT/HTO library. Exact study revision, volumes, purity and reporter oligo orders remain open. [10x CG000186 Rev A, steps 3.2 and 7](https://assets.ctfassets.net/an68im79xiti/qK5OD1PkukyaGakaui8yC/665db7617ec8de13b40f8c84b25e9366/CG000186_ChromiumSingleCellV_D_J_ReagentKit_FeatureBarcodingtechnology_RevA.pdf)

The separate genome-wideCRISPR screen,75bp bulkRNA-seq and75bp ATAC validation in other main Methods sections are not SUGAR acquisition settings. The selected SUGAR subsection does not itself assign those run cycles or sequencers to its libraries; this pass leaves acquisition geometry unassembled rather than declaring absent information. Computational doublet filtering does not remove DNA in the protocol graph.

Source limitation: the JATS supplementary-material links exactly `http://advances.sciencemag.org/cgi/content/full/7/8/eabe3610/DC1`. The standard PMC supplementary ZIP contains only F1–F5 image aliases;it is not the chemistry supplement. One declared standard retry of DC1 returnedHTTP403. No guessed supplement filename,challenge bypass or newer revision supplied missing details.

Component ancestry: Methods162 cites CITE-seq staining(ref1) and the named historical5′ manufacturer workflow. The local lectin/secondary-antibody complex is the distinct preparation interface;neither tumor application nor the shared platform establishes complete recipe identity. Historical guides and linked chemistry SI remain pending.

## Deferred originals and questions

- Exact published supplement index http://advances.sciencemag.org/cgi/content/full/7/8/eabe3610/DC1 — actual standard retrieval HTTP403
- Cited CITE-seq staining source and historical 5primeVDJ/FeatureBarcode/MouseTCR/i7MultiplexKitNSetA guides with exact revisions
- Whole antibody/hashtag/capture polymers, identifier widths, primer/end/read/run geometry
- Remaining linked chemistry originals and independent review

## Validation

Local source transcription and physical branch/state checks are recorded in the source-review JSON. Full chemical products,library completion and complete source coverage are not established.

## Bounded publication follow-up (2026-10-30)

The required `unassembled` linked-original/full-geometry item remains uncovered. Main Methods162 names historical5′ GEX, mouse-TCR and one combined HTO/ADT preparation, but does not supply the detailed manufacturer chemistry or exact allocation/workup schedule. The private graph now preserves that schedule as an explicitly opaque preparation interface instead of asserting a literal three-way physical split or pure-modality fractionation. These coarse outputs are not promoted to completed DNA libraries.

Lectin–glycan association and subsequent antibody staining are physical binding operations, without glycan→DNA conversion. Protein and DNA-tag component classes derive from the same aggregate actual conjugate supplies; component views are not physical conjugate dissociation or extra fresh free-DNA additions. Whole tag bodies, component multiplicity, link geometry and kit inventories remain unassembled. A literal staining-stage reviewed target list replaces runtime graph enumeration and does not cover unread manufacturer library operations by their presence in the graph.

The historical5′ guides, cited CITE-seq staining source and exact published DC1 supplementary index remain real follow-up targets. The figure-only PMC ZIP is not that chemistry supplement; its historical access limitation is not a new failure claim. Selected SUGAR Methods do not authorize importing75bp RNA/ATAC or screen sequencing settings from separate validation branches. One existing published main original only; no source acquisition or expanded reading. Notes status remains a source-scope hold, not an absence finding.

## Matched tumor-infiltrating-cell deposit

GSE166326 identifies one Chromium capture of pooled B16-Ova and MC38-Ova
tumor-infiltrating lymphocytes, distinguishable by hashtags 1 and 2.
It lists GEX GSM5068563, the feature sample GSM5068564 and TCR
GSM5068565 on NextSeq 500. The feature record’s Characteristics section
reports five 15-base barcode intervals: PD-1, TIM3, anti-biotin and
the two hashtags. These now appear in the private staining workflow.
Their flanking handles and exact capture contacts remain open.
[GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166326) · [Feature sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5068564)

The same record’s Extraction protocol describes 3′ v3 cDNA processing
and separate ADT and HTO PCRs. Published Methods 162 specifies the
5′ workflow and a combined HTO/ADT library. The preview retains the
published library route, with the disagreement shown explicitly. This
record supports barcode identities and the reported instrument while
leaving the actual primer contacts, cycle settings and precise study
preparation unresolved. The defining local bundle scraper returned no
candidates. No public read sequences were sampled.

## Combined feature library indexing

Published Methods 162 specifies one combined 5′ HTO/ADT library and the
Chromium i7 Multiplex Kit N, Set A. The historical 10x CG000186 Rev A guide,
section 7.1 and Appendix p. 87, places sample index PCR on the purified
feature-DNA fraction. It lists separate sample-index and SI Primer stocks
and shows the forward primer contact on a vendor reference. The private
preview represents the source-named indexing step and shows that contact in
a conditional guide reference. The study's exact kit revision, actual
primer contacts and selected index well remain open. [10x Rev A guide](https://assets.ctfassets.net/an68im79xiti/qK5OD1PkukyaGakaui8yC/665db7617ec8de13b40f8c84b25e9366/CG000186_ChromiumSingleCellV_D_J_ReagentKit_FeatureBarcodingtechnology_RevA.pdf)

The same guide’s §7.2 describes SPRIselect capture after the feature index
PCR, ethanol washes of the retained pellet, and transfer of the Buffer EB
eluate for the completed feature library. The preview places that
physical recovery step after the combined HTO/ADT index PCR as a Rev A
inference. The study’s exact cleanup schedule and recovery remain open.
[10x CG000186 Rev A, §7.2](https://assets.ctfassets.net/an68im79xiti/qK5OD1PkukyaGakaui8yC/665db7617ec8de13b40f8c84b25e9366/CG000186_ChromiumSingleCellV_D_J_ReagentKit_FeatureBarcodingtechnology_RevA.pdf#page=72)

The kit comparator CG000186 Rev A, §3.1 (pp. 41–42), places a common
amplification of cDNA and feature reporter products before their SPRIselect
separation. It identifies SC5′ Feature cDNA Primers PN 2000119 as one
stock and Amplification Master Mix PN 220125. The schematic uses a typed
PCR at this inferred transition. The exact study revision, cycle count,
primer orders and native contacts remain open. [10x CG000186 Rev A](https://assets.ctfassets.net/an68im79xiti/qK5OD1PkukyaGakaui8yC/665db7617ec8de13b40f8c84b25e9366/CG000186_ChromiumSingleCellV_D_J_ReagentKit_FeatureBarcodingtechnology_RevA.pdf#page=41)

The first view reports two fixed 30-base blocks from the matched feature archive. The archive establishes their lengths. The paper establishes reporter and hashtag functions, with physical block assignments still open. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7895430/) [Matched feature run SRR13649035](https://www.ncbi.nlm.nih.gov/sra/SRR13649035)

## Source retry (2026-12-21)

The published Supplementary Materials are still needed: the DC1 pointer and the current
[science.org suppl_file PDF](https://www.science.org/doi/suppl/10.1126/sciadv.abe3610/suppl_file/abe3610_sm.pdf)
returned HTTP 403, and PMC/Europe PMC hold only the figure images. The protocol stays disabled until the
file is obtained. The page also fails the ends gate: the GEX and TCR routes are opaque kit steps and the
feature-library ends are placeholders.
