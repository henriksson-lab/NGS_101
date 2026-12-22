# m6A-label-seq

Defining article: [A metabolic labeling method detects m6A transcriptome-wide at single base resolution](https://doi.org/10.1038/s41589-020-0526-9).

🟢 Originals read: the published version-of-record PDF with full Methods (see below), the published SI31, FigS4 originalPDFpage5/legend207, plus final Nature HTML abstract661 and supplement identities1515–1535. The cached HTML is a subscription excerpt; the PDF supplies the Methods. SI32 is labelled Reporting Summary by that main and remains unopened. Mandatory bundle scraper returned686candidates across eight extracted files; its hits are pointers, not proof of core-library oligo identity. No whole production adapter/primer is taken from the validation tables or synthetic-probe RT screens.

The source-positive biochemical workflow is distinct from ordinary antibody m6A-RIP: Se-allyl-l-selenohomocysteine feeds native methionine-adenosyltransferase/SAM metabolism, enabling native RNA methyltransferases to deposit N6-allyladenosine at candidate m6A-generating positions. Anti-a6A enrichment and iodination-induced cyclization allow an altered RT readout. The source does not establish that every native m6A site is quantitatively labelled or recovered.

## Published workflow boundary

🟢 The rendered FigS4 shows metabolically labelled mRNA, fragmentation with some saved as input, a6A-antibody immunoprecipitation, competitive elution witha6ATP(4), then untreatedIP and iodination/cyclization-treatedIP comparison libraries. Both branches undergo RT/library construction and high-throughput sequencing. The figure reports A readout for a6A versusT/C/G opposite cyc-A; this is a source-described readout, not a computed chemical-product or occupancy assertion.

The model starts with already labelled mRNA; cell feeding and mRNA purification are upstream. Figure S4 alone did not establish the physical allocation; the version-of-record Methods (below) now give it (50 ng untreated, 100 ng to iodination). The saved input and unallocated IP RNA remain unresolved terminals. No polymerase from the analytical-probe screen is assigned beyond what the Methods name for the libraries.

The SI's Table1/2 synthetic probes and their analytical RT/PCR primers, locus-validation Table3 and SELECT Table4 are separate assays. They are not substitutes for sequencing-library oligos. They are not used as library oligos, and the page makes no absence claim.

## Version-of-record Methods (2026-12-20)

🟢 The published Nature Chemical Biology PDF (16, 887–895, August 2020) was retrieved through institutional access and its Methods read in full (source text lines 2459–2680). It supersedes the earlier subscription preview for procedure.

- a6A-RIP and its post-chemical treatment: 20 µg a6A-labelled mRNA fragmented to 100–300 nt; 5 µg per RIP with the Agrisera anti-N6-isopentenyladenosine antibody (AS09 415) and a6ATP elution “in the same ratio as described above in the RIP assay” (protein A beads, IP buffer, 3 h a6ATP elution at 4 °C). Enriched RNA is recovered with NaOAc, isopropanol and glycogen.
- 50 ng IP RNA goes to the a6A library. 100 ng IP RNA in 26 µL receives I2 in KI (37 °C, 0.5 h), Na2S2O3 until colourless, then Na2CO3 pH 9.5 (37 °C, 0.5 h), giving cyc-A; 50 ng cyc-A RNA goes to the mutation library.
- Library preparation: Illumina TruSeq Stranded mRNA kit “following the manufacturer’s protocol with some modifications”. RevertAid replaces SuperScript II for the input and IP libraries; HIV RT (Worthington) is used for the treated IP library. HiSeq X10, paired-end 2 × 150.
- Mutation analysis calls a site when the mismatch rate is ≥5% higher and ≥3-fold above the a6A-RNA library.

🟡 The model draws the TruSeq Stranded mRNA route (random priming, first strand with the substituted RT, dUTP second strand, dA-tailing, TruSeq adapter ligation, PCR Primer Cocktail) for both the untreated and treated IP libraries. Adapter, index-site and sequencing-primer bases are inferred from the official Illumina templates for the named kit (standard vendor chemistry, 2026-12-20 rule). The kit edition, index family and members, and any further “modifications” for prefragmented IP RNA (for example how the kit’s poly(A) capture and heat fragmentation were bypassed) are not reported. The cocktail strands are not printed, so the PCR carries a primer exception. The input library (RevertAid route, used for peak calling) is not drawn.

The main PDF prints only analytical oligos (FAM RT primer and ladders for the probe assay). Reference 37 is cited for probe synthesis, and the iodination recipe is restated in full, so it is not a procedural delegate for the library. No published discrepancy was found.

## Source-backed cyclization example

🟢 Published Figure 5g identifies the QRICH1 site chr3:49057338 and its TGACA motif. Supplementary Table 4 associates the site with NM_017730. The two target-specific SELECT primer segments bracket A1103 in human RefSeq NM_017730.4. The preview shows reference positions 1094–1112 with the selected a6A at that site before cyclization and cyc-A after cyclization, following the source-described transformation in Supplementary Figure 4. The remaining transcript and fragment endpoints are unspecified. This selected molecule illustrates the conversion without estimating yield. [Figure 5](https://www.nature.com/articles/s41589-020-0526-9/figures/5), [RefSeq NM_017730.4](https://www.ncbi.nlm.nih.gov/nuccore/NM_017730.4)

The site example gives the model a visible sequence-bearing reaction and is carried into both inferred libraries.

The authors’ later detailed protocol (a comparator; the 2020 libraries used the TruSeq kit named in the Methods) distinguishes first-strand synthesis from
the subsequent NEBNext Ultra II Directional RNA library preparation. It names
RevertAid for the input/IP preparation and HIV reverse transcriptase for the
cyclized preparation. These are documented for the later protocol. Applicability
to the defining study’s exact enzyme and library kit choices remains open. The
graph represents the first-strand cDNA separately from the downstream
library steps named in the defining supplement.
[Detailed protocol, step 11](https://pmc.ncbi.nlm.nih.gov/articles/PMC8760545/)


The published comparison figure appears through both sequencing submissions. The matched treated record and the Methods both give HiSeq X Ten. The later authors’ protocol remains a separate source and is not applied to the 2020 libraries.

The later STAR Protocols paper specifies a directional NEBNext E7760/E7765
library workflow with a first-strand substitution. This is a comparator for
the native-RNA readout. Its orders have not been assigned to the original
2020 libraries. [Published follow-on protocol](https://www.sciencedirect.com/science/article/pii/S2666166721008029)
