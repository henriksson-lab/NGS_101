# TRIBE

McMahon et al.(2016), *TRIBE: Hijacking an RNA-Editing Enzyme to Identify Cell-Specific Targets of RNA-Binding Proteins*. DOI https://doi.org/10.1016/j.cell.2016.03.007 .

🟢 Associated accepted manuscript PMC5027142 provenance24, abstract/intro36–42, specificity limits126–132 and Methods140–150 inspected. Actual detailed Procedures and TableS1–S5/figures are gated. Final VOR procedure applicability remains unverified. Mandatory bundle scraper run returned no sequences; this does not establish absent primers. One capped pass, no absence audit.

## Molecular signal and source boundaries

TRIBE fuses an RBP with the catalytic domain of Drosophila ADAR, without its two native dsRNA-binding domains. RNA adenosine becomes inosine chemically; sequencing often reports an RNA-oriented G. It is not physical A-to-G substitution of the RNA nucleotide. The local selected-site constructor preserves RNA length and identity through A-to-I marking, and derives a selected complementary cDNA/reference-oriented report separately. It predicts no RBP specificity, exact contact position, edit efficiency or universal response to every adenosine. Source notes ADAR sequence/structure preferences and false-negative risk, so a nearby A alone is not a reaction guarantee.

Source S2 fusion expression is copper-induced24h before RNA/protein harvest. S2 RNAseq libraries use the historical IlluminaTruSeq kit; exact original extraction, kit edition/internal operations/strand/read geometry remain unassembled. The separate nascent-RNA procedure explicitly references earlier extraction and rRNA removal, followed by two rounds of oligo-dT polyA depletion. Those operations are represented only on a source-qualified nascent branch; they are not imposed on all S2 libraries. Detailed applicability and molecular workups remain explicit boundaries.

Fluorescently labeled neurons are dissected/triturated and manually sorted by glass micropipette, not a single-cell barcode/UMI operation. Their low-input RNAseq preparation delegates to Abruzzi 2015 (see the library handoff below); no modern scRNA recipe is substituted. Distinct RBP targets, neuronal populations and enzyme variants are branches/inputs, not inflated protocol entries. CLIP comparisons are separate experiments, not extra operations in the TRIBE library.

Source genomic DNA/control RNA sequencing and removal of endogenous edits distinguish SNPs/background from introduced RNA edits computationally; these controls are not physically pooled into RNA libraries. Reads report derived base calls, while original RNA and reaction remnants remain until actual source workup can be assembled. Source kits and predecessor procedures are opaque, including any physical removal fates. No finished schematic.

## Bounded unlinked-page adjudication (2026-10-30)

The required detailed-Procedures and predecessor source items remain uncovered. Associated manuscript Methods142–144 names historical TruSeq for S2 cells and a separate Abruzzi2015 preparation for sorted neurons; this does not establish the internal RNA-to-DNA producer or its molecular workups. The existing library endpoint is already typed as a DNA library, so an endpoint-only change would not resolve the source gate. No code or public builder is added in this pass.

🟢 Methods148–150 separately describes genomic DNA from S2 cells or yw flies for SNP reference, and non-TRIBE-expressing neuronal controls for endogenous-edit subtraction. Those preparations and computational comparisons must remain distinct from edited-RNA library production; no physical pooling or complete control-library recipe is inferred. Nascent-RNA extraction, rRNA depletion, and two oligo-dT depletion rounds retain their separate branch and cited predecessors.

The source pass reread only the associated accepted manuscript identity1–24, limits126–132 and Methods140–150. Final-VOR applicability remains unresolved. The Procedures URL has an existing manifest-recorded PMC download gate; no retry or new access failure was established. The mandatory scraper returned zero hits, which establishes no sequence absence. No broad source item is excluded or narrowed to match the opaque library boundary.

## Sorted-neuron library handoff

The accepted-manuscript Methods direct the sorted-neuron RNA-seq preparation to [Abruzzi et al. (2015), section 2.2](https://doi.org/10.1016/bs.mie.2014.10.025). In that low-input mRNA route, isolated mRNA supplies the template for synthesis of promoter-bearing double-stranded cDNA. A single round of T7 in vitro transcription generates amplified complementary RNA. The recovered cRNA is then the input to the TruSeq v2 workflow. This resolves the type of the delegated kit input for the sorted-neuron branch. The separate S2 RNA branch names standard TruSeq directly and does not inherit the neuronal preamplification. The exact study kit revision, geometry and any local exceptions remain open pending the final Methods and the applicable historical manual.

Abruzzi section 2.2 (pp. 374–376) specifies both dT-T7 and random-T7
primers. The private model now follows the mixed-primer reverse
transcription, the resulting duplex promoter region, cDNA recovery, T7
transcription, and cRNA recovery before the TruSeq library step. It
represents the primer families and their source-shared fixed region while
leaving the occupied sites and complete second-strand reaction unassigned.
The S2 branches retain their own preparation boundaries. [Abruzzi et al., author copy](https://www.researchgate.net/publication/272098485_RNA-seq_Profiling_of_Small_Numbers_of_Drosophila_Neurons)

## Wild-type S2 RNA and genomic DNA references

The private preview follows the completed wild-type S2 mRNA replicate 1
(GSM2065908). The HiSeq 2000 archive SRR3177674 stores one fixed
51-base read per spot. The independent S2 genomic DNA sample GSM2065948
also has a single fixed 51-base read in SRR3177714. The RNA control
supports background comparison. The DNA library supplies a genomic
baseline for sequence variation. In the edited sample, inosine can
produce a G call after orienting reads to the RNA reference. Native
adapter geometry and sample-index acquisition remain unresolved.
[Experimental Procedures](https://pmc.ncbi.nlm.nih.gov/articles/PMC5027142/) · [RNA archive](https://www.ncbi.nlm.nih.gov/sra/SRR3177674) · [DNA archive](https://www.ncbi.nlm.nih.gov/sra/SRR3177714)

## Published version and remaining holds (2026-12-21)

The published Cell versions are now on disk from the publisher CDN: the article (`mmc7`), the
complete Supplemental Experimental Procedures (`mmc1`) and Tables S1–S5 (`mmc2`–`mmc6`). They replace
the gated NIHMS767511 author-manuscript supplements.

🟢 Published Experimental Procedures: S2 RNA-seq libraries were "constructed using the standard Illumina
Truseq Kit protocol". Sorted-neuron libraries follow Abruzzi et al. (2015): oligo(dT) bead mRNA, RT with
T7-promoter dT and random primers, one round of MEGAscript IVT, then TruSeq RNA. Nascent RNA is extracted
as in Khodor et al. (2011), rRNA-depleted as in Pennington et al. (2013), then subjected to two rounds of
oligo(dT) poly(A) depletion. The published SI prints oligos only for the separate HITS-CLIP assay.
Tables S1–S5 are data tables (targets, GO terms, read counts, sites).

Still held: Khodor 2011 ([10.1101/gad.178962.111](https://doi.org/10.1101/gad.178962.111)) and
Pennington 2013 ([10.1073/pnas.1221712110](https://doi.org/10.1073/pnas.1221712110)) could not be
retrieved (no PMC Cloud copy; publisher PDFs returned HTTP 403). They are on the download list. The page
also still needs a modelled S2 mRNA TruSeq route (standard TruSeq RNA chemistry, drawn as inferred) with a
visible sequence-bearing reaction and a final library with known ends.

## Pennington 2013 read; Khodor 2011 still needed (2026-12-22)

🟢 The user-supplied published Pennington et al. 2013 PNAS article and SI PDF were read. Its Nascent-Seq Methods deplete ribosomal RNA from 6 µg nascent RNA with 950 pmol of biotinylated rRNA oligos bound to MagneSphere streptavidin beads (2× SSC, 10 mM EDTA; 68 °C, then 25 °C, then 2 h on ice) and keep the supernatant plus one wash. The oligo sequences are in SI Table S3, a separate file; the supplied SI PDF prints only its caption, so the probes are not drawn. Pennington delegates nascent RNA isolation to Khodor et al. 2011 (its ref. 30).

🟢 GEO GSE78065 (SRX1592031 library construction protocol) states that the S2 nascent RNA libraries were prepared according to Khodor et al. (2011), and the S2 mRNA libraries with Illumina TruSeq kits per the manufacturer's protocol. Khodor 2011 is therefore needed for both extraction and library construction of the nascent branch (NonA/Hrp48-TRIBE nascent RNA, Fig. 5). 🔴 It remains unread, so the protocol stays disabled; the Pennington Table S3 file is also requested. The S2 mRNA route drawing is still to do.
