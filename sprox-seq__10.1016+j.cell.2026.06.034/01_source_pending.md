# Sprox-seq — human tonsil library routes

Wang, Xia et al., *Spatial proximity sequencing maps developmental dynamics in the germinal center*, [published article](https://doi.org/10.1016/j.cell.2026.06.034).

## Separate sequencing libraries

The submitter records for untreated tonsil sample D1 identify two library preparations. The [D1 RNA record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9156297) assigns the spatial gene-expression library to the 10x Genomics Visium Spatial Gene Expression Slides & Reagent workflow and reports NextSeq 2000. The [D1 PLA record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9156305) identifies a distinct spatial proximity-ligation library and reports NextSeq 550. The metadata point to Vistain et al. (2022) as a similar library method and to the Sprox-seq supplement for the local implementation.

The [published Vistain et al. predecessor](https://taylab.uchicago.edu/uploads/9/1/8/0/91804060/Van_nature_2022.pdf) documents preamplification followed by adapter and index PCR for plate-based single-cell Prox-seq. That workflow provides context. Sprox-seq’s actual PLA precursor, primer set and PCR steps remain open pending the local supplement.

The published Sprox-seq full Methods and supplement could not be opened in this pass. The exact Visium guide revision and library alterations remain open. No reads were sampled.

## Published-source retrieval follow-up — 2026-12-04

The indexed Cell article confirms the published Sprox-seq method and its human
tonsil application. The Cell and ScienceDirect routes did not expose the full
STAR Methods or the linked chemistry supplement in this pass. The source
manifest records HTTP 403 for the exact published ScienceDirect article.
The version of record's full Methods and the attachment containing the
ordered probe, connector and amplification oligos remain the specific
retrieval targets. [Cell version of record](https://www.cell.com/cell/fulltext/S0092-8674(26)00754-3)
[ScienceDirect record](https://www.sciencedirect.com/science/article/pii/S0092867426007543)

The authors' October 2025 preprint PDF was readable through their lab site.
Its STAR Methods identify a USER-cleavable probe design, local modifications
to Visium processing, physical recovery of PLA products separately from
mRNA-derived cDNA, and a distinct PLA indexing PCR. Its own Tables S2 and S4
are the preprint's probe and primer locators. The selected GEO records confirm
separate libraries and the broad method labels but do not validate this
preprint's local steps or oligo orders against the published protocol. The
author GitHub repository describes downstream analysis and supplies no
procedural substitute. No workflow or sequences were assigned from these
sources. [Author-hosted preprint v1](https://taylab.uchicago.edu/uploads/9/1/8/0/91804060/2025.10.27.684659v1.full.pdf)
[Author analysis repository](https://github.com/jjxia955/Spatial-Prox-seq)

## Publisher proof recovered

The author-hosted Cell proof confirms that the post-amplification bead
cleanup separates mRNA-derived cDNA on the beads from proximity-library
material in the supernatant. The RNA branch follows the Visium library
route and uses a NextSeq 2000 P3 kit. The reported RNA run has 28 cycles
for Read 1, 10 for i7, 10 for i5, and 90 for Read 2. The separate proximity
run uses a NextSeq 550 and custom sequencing primers. The exact Visium
guide revision and separate oligo tables still need review. [Cell publisher proof](https://taylab.uchicago.edu/uploads/9/1/8/0/91804060/Spatial%20proximity%20sequencing%20maps%20developmental%20dynamics%20in%20the%20germinal%20center.pdf)

The official tonsil D1 RNA run stores fixed 28- and 90-base mates on NextSeq 2000. The published run plan specifies both ten-cycle indexes, which do not have stored fields in this record. The graph links the reported 0.6× separation and the Rev F reference finish to their distinct sources. [Matched SRA run SRR34894003](https://www.ncbi.nlm.nih.gov/sra/SRR34894003) [Publisher proof DOI](https://doi.org/10.1016/j.cell.2026.06.034)

## Published version and Visium hold review (2026-12-20)

Europe PMC lists the published article as **PMC13825199** (author manuscript NIHMS2223203 of Cell
189:6153–6169.e5). A `pmccloud:PMC13825199` row now fetches its JATS text. Its supplementary
tables are behind the PMC download gate and are not on disk.

- 🟢 STAR Methods, "Sprox-seq on 10x Visium platform": after cDNA amplification a 0.6× SPRIselect
  cut keeps mRNA-derived cDNA on the beads and leaves proximity products in the supernatant.
  "For cDNA library preparation, standard Visium instructions were followed." The U-Fwd primer
  is added during second-strand synthesis and cDNA amplification, which is upstream of this page.
- 🟢 Next generation sequencing: the RNA library, with 1% PhiX, runs on NextSeq 2000 P3 at
  28/10/10/90 cycles.
- 🟡 Visium library construction is standard vendor chemistry, so the user rule of 2026-12-20
  applies. The adaptor (PN-2000094: `GATCGGAAGAGCACACGTCTGAACTCCAGTCAC` with a short strand
  carrying a 3′ T), the Dual Index TT Set A primer patterns (`P5–i5(10)–ACACTCTTTCCCTACACGACGCTC`
  and `P7–i7(10)–GTGACTGGAGTTCAGACGTGT`) and the final library pattern come from CG000239 Rev F,
  Appendix pp. 70–71. They are drawn as inferred and built from `lib/illumina.py` constants.
  The guide revision and index wells used by the study are not reported.

The `visium_revision` hold is covered as modelled. The page now shows the RNA route, then the
graph-driven sequencing readout. The proximity library is still not modelled. Its oligos are in
Tables S3 and S9, which are behind the PMC download gate.
