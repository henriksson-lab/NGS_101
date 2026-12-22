# TRAPS-seq

Defining original: **Time-resolved assessment of single-cell protein secretion by sequencing**, DOI[10.1038/s41592-023-01841-y](https://doi.org/10.1038/s41592-023-01841-y).

Capped source/model pass,2026-10-29. Private and incomplete;no accepted source-absence claim. Structural graph checks are separate from chemistry/source completeness.

## Selected originals

- `s41592-023-01841-y_41592_2023_1841_MOESM1_ESM.pdf`: Published SupplementaryMethods selected validation sections (CD45 stability/proliferation,cytokine supernatant,qPCR,FAM-polyT and on-array buffer-exchange/saturation controls), Table2 customoligos;rendered originalPDFp28 verifies fullwrapped reporter/5biotinTEG/twoPS notation. Validation assays not used as coreNGS recipe.

## Chemistry and limits

🟢 The defining published abstract describes surface trapping of secreted proteins followed by oligonucleotide-antibody probing and joint sequencing with transcriptomes. That supports the broad interface,not a full library chemistry. The inspected published SI supplies validation experiments and custom reporters;the defining main's core conjugation,capture,pulse,copying and library Methods remain unread. The small local graph therefore uses explicit opaque source boundaries and remains private/incomplete.

🟢 SupplementaryTable2 antiIFNγ barcode1 is `CCTTGGCACCCGAGAATTCCAACGAGTAGCTCGAGACAAAAAAAAAAAAAAAAAAAAAAAAA*A*A`;barcode2 changes the16-base reporter window to `AGATCAAGAAGCTTCG`. Both are physically5′Biotin-TEG modified and have two terminal phosphorothioate links. TheA27 tail is preserved as printed. Barcode1/2 are named source reporter identities;exact temporal pulse assignment is not reconstructed,and neither is assigned a per-RNA UMI meaning. Published SI Fig3 caption202–203 explicitly states covalent antibody–streptavidin coupling before oligo association;the graph preserves those two source-supported stages. Exact coupling reagent/site,workup and stoichiometry remain unassembled. No direct covalent antibody–DNA bond or ideal binding occupancy is inferred.

🟢 The original table wraps barcode1 after its first11identity bases,and the intervening modification column prints5′Biotin-TEG before continuation `GAGAC...`. The rendered original verifies the complete polymer;local transcription checks independently preserve both fragments and modifications. No synthetic source text or per-strand sourceguard exemption is used for this extraction limitation.

The SI qPCR/FAM-polyT standards,fluorescent saturation assays and cell-array validation establish their stated assay contexts. They do not disclose the missing core NGS reaction order in this pass. In particular,FAM-polyT extension/qPCR is not inserted as a transcriptome-library construction step;fluorescent antibody exchange is not silently converted into sequential DNA reporter pulses. SI Table2 additive/amplification primer names alone are not complete operations or a historical kit recipe.

The model distinguishes secreted protein,cell-surface capture complex,antibody-associated DNA reporter and cellular RNA. It does not convert protein into DNA,declare all unbound reporters removed,predict perfect same-cell secretion capture,or add an unreviewed kit default. Published joint sequencing is represented only as an unresolved source continuation with no invented read configuration.

Access scope: the defining paper identity/abstract was verified at candidate screening. Direct publisher access redirected to an inaccessible Nature identity endpoint;completed standard source acquisition supplied published SI and records the defining DOI full text as manual: no open full text found (publisher page only). Remaining source PDFs/tables are not promoted to a complete method review. No absence claim is accepted.

Component ancestry: no whole CITE-seq or SEC-seq inheritance is declared from endpoint similarity. Source-specific cell-surface trapping distinguishes this candidate from nanovialSEC-seq;actual core chemistry must be inspected before a stronger component ancestry edge or temporal barcode contract.

## Deferred

- Defining final published main and core capture/conjugation/pulse/library Methods https://www.nature.com/articles/s41592-023-01841-y
- Source-specific exact library/index/cell identifier/copying geometry and operational order
- Remaining published SI/originals and independent source review

## Validation

Local source transcription and physical branch/state tests are recorded in the source-review JSON. No finished library or full source review is claimed.

## Bounded publication follow-up (2026-10-30)

The required `defining_methods_unread` and `other_sources` items remain uncovered. The inspected published SI supplies a positive antibody–streptavidin covalent-coupling statement (Fig3, printed202–203; extracted658/662), followed by association with biotinylated oligo reporters. That latter association is now typed as physical binding without copied DNA or a new covalent antibody–DNA product. Exact coupling sites, reagents and geometry remain unassembled.

The reporter Table2 original (printedp27; prior PDFp28 locator) was visually rechecked: the wrapped anti-IFNγ barcode1,5′Biotin-TEG and terminal phosphorothioate notation are retained literally. It is not a per-transcript UMI or an automatically assigned pulse code. SI qPCR, FAM-polyT and fluorescence validation are not promoted into core NGS copying or library-production operations. Main capture/pulse/library Methods and full molecular assembly still require review; no opaque captured product becomes sequencing-ready DNA.

One existing published SI original only; no acquisition or new source expansion. Literal limited source-review targets remain distinct from the uncovered main/full-geometry obligations. Private preview and notes status are retained, with no absence claim.

### Reporter-to-library handoff

Figure 1e shows antibody-reporter-stained cells entering droplets with barcoded primers. The private model carries the physical reporter DNA into that partition. The original study deposition reports distinct mRNA, hashtag, surface-marker and cytokine reporter library classes for both sample groups. Those classes are recorded independently; their exact copying reactions, physical separation and pooling still require the defining Methods and applicable historical protocol. This pass used sample metadata and did not analyze reads. [Published Figure 1](https://www.nature.com/articles/s41592-023-01841-y) · [Study deposition](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200690)

## Deposited library fractionation

The GSM6042328 extraction record in the author-deposited GSE200690 SOFT
file names Chromium 3′ v3.1 and describes Silane cleanup before joint
preamplification with separate surface-protein and hashtag primer
additions. The private model now follows the 35 µL preamplification
input through 12 cycles and double SPRIselect separation. The short
oligo-tag fraction supplies distinct 5 µL preparations for the
combined surface-marker/cytokine library and the hashtag library.
The transcript-derived fraction goes to the delegated kit procedure.
The published Reporting Summary specifies that the cDNA and hashtag
libraries enter one HiSeq X pool. It places protein libraries on MiSeq
with Reagent Kit v3 and custom sequencing primers. The defining full
Methods, exact custom primer orders and native read geometry remain open.
No sequencing reads were sampled.
[GSM6042328 sample metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6042328)

Supplementary Table 2, printed p. 27, names the first-round surface
protein additive primer and marks its two terminal phosphorothioate
bonds. The private preview checks its 20-base contact on a representative
copy of the printed reporter handle. This contact requires copying to
reach the handle. The preparation's full precursor and other primer
contacts remain open.

The rendered Supplementary Table 2 uses a broad caption that includes
sequencing primers. Its populated page names the assay reporters, qPCR
primers, additive primers and amplification primers. The final page has no
additional table rows. The Reporting Summary describes custom primers for
protein-library acquisition on MiSeq, so their identities and occupancy
remain open pending the defining Methods. [Published Supplementary Information](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41592-023-01841-y/MediaObjects/41592_2023_1841_MOESM1_ESM.pdf)

## Selected endogenous cytokine archive

GEO GSM6042329 identifies the captured-cytokine library from primary PBMC/T
cells. Its author-deposited preparation describes separate recovery of the
cytokine library from the amplified material. Its processing entry identifies
per-cell barcode and UMI use. The retained view begins at the copied cytokine
reporter and follows the selected library. The reporter sequence identifies the
feature, while the separate hashtag identifies sample of origin.

The linked SRR18735443 archive reports HiSeq X Ten, one fixed 28-base
stored read and one variable stored read averaging 26.29 bases (SD 4.76).
The published Reporting Summary names MiSeq for the protein libraries.
The deposit leaves cycle counts and native read/feature assignments open.
Publisher PDF retrieval returned a non-PDF response, leaving the full defining
Methods, custom sequencing-primer orders and native read geometry unverified.
[GSM6042329](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6042329) · [SRR18735443](https://www.ncbi.nlm.nih.gov/sra/SRR18735443)

## Source retry (2026-12-21)

The published Nature Methods article ([10.1038/s41592-023-01841-y](https://doi.org/10.1038/s41592-023-01841-y))
is still needed. It is not in PMC or Europe PMC; nature.com redirected to an institutional sign-in and the
Springer PDF route is in host cool-down. The bioRxiv preprint now on disk does not substitute for it. The
protocol stays disabled until the article is obtained.

## Published Methods read (2026-12-22)

The published article PDF (`user_traps_seq_s41592-023-01841-y.pdf`, Wu et al., Nat. Methods 2023) is now on disk; its Methods (text lines 3006–3230) were read: **Generation and validation of Ab-oligo conjugates**, **Tube-based cytokine secretion capture assay (SCA)**, **TRAPS-seq for end-point cytokine secretion measurement**, **On-array secretion tracing**, **Preparation of sequencing libraries for TRAPS-seq** and **Single-cell RNA and protein data processing**. The user copy of MOESM1 is byte-identical to the publisher SI already read.

🟢 Published route: detection antibodies are coupled to streptavidin (Lightning-Link Streptavidin kit) and loaded with 5′ biotin-TEG poly(A)-tailed barcode oligos (Supplementary Table 2) at 8:1 biotin:streptavidin; free oligo is removed on streptavidin microbeads. Cells carry Miltenyi cytokine capture antibodies (CapAb); capture runs at 37 °C for 45 min. End-point TRAPS-seq hashtags samples with β2M (or CD45) Ab-oligos, stains with a filtered Ab-oligo cocktail (surface markers and cytokines) and loads the Chromium controller. Secretion tracing repeats CapAb labelling and capture twice on a nanowell array, detecting round 1 with barcode-1 and round 2 with barcode-2 Ab-oligos. Libraries: 10x 3′ v3.1; silane cleanup; 35 µL preamplified with the kit primers plus the surface-protein and hashtag additive primers (12 cycles); double SPRIselect separates protein tags from cDNA; cDNA → standard gene-expression library; two 5 µL tag aliquots → surface/cytokine and hashtag libraries with KAPA HiFi and the Table 2 P7/read 2 primers ("the P5/read 1 primer is similar to what was used in the cDNA library"). cDNA and hashtag libraries were pooled on HiSeq; surface-protein and cytokine libraries on MiSeq v3 "using customized sequencing primers listed in Supplementary Table 2".

🔴 **Published omission.** Supplementary Table 2 (rendered printed pp. 27–28 checked) lists no sequencing primer: the table closes on p. 27 and p. 28 is blank. The custom MiSeq primers that read the protein-tag libraries therefore cannot be transcribed. The protein tag handle `CCTTGGCACCCGAGAATTCCA` and the second-round P7 primer suggest a small-RNA-type index/read primer, but that is a guess, not a source assignment. Recorded in `catalogue/published_discrepancies_extra.tsv`. The GEO cytokine record (GSM6042329 → SRR18735443, HiSeq X Ten, 28 + ~26 bases) also differs from the Methods' MiSeq assignment; a bounded read check of that run could identify the read-2/index layout of the tag library.

The published Methods agree with the GEO-derived library steps already in the private model. Status remains HELD: the graph still lacks the full v3.1 bead/RT/preamp/tag-PCR geometry, the secretion-capture core and the protein readout, and the protein-library sequencing primers are unprinted.
