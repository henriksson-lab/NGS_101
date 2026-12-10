# CARLIN — separate genomic, bulk-RNA and single-cell recovery

Bowling et al. (2020), *An Engineered CRISPR-Cas9 Mouse Line for Simultaneous Readout of Lineage Histories and Gene Expression Profiles in Single Cells*, [10.1016/j.cell.2020.04.048](https://doi.org/10.1016/j.cell.2020.04.048).

## Actual source/version scope

One original was read: **accepted author manuscript PMC7529102**, array design/assembly (193–203), **CARLIN Amplification and Bulk Sequencing Protocols** (232–236), and **Single-Cell RNA Sequencing Protocols** (238–244). The manifest marks it an author manuscript/TDM source. A standard attempt at final publisher HTML returned HTTP 403. The actual supplementary originals, including primer/construct Table S1, are behind PMC download gates. The standard bundle scraper finds many primers in a fetched **superseded preprint supplement**; those are excluded and do not fill the missing final-era inventory. Source versions remain distinct; final article/supplement applicability is unresolved, not a publication-error claim.

This capped pass models conditional accepted-manuscript operational routes, not a complete final published chemistry. Recorder construction/editing is described as context before the modeled prepared-DNA/RNA/cDNA inputs. Five displayed variants remain distinct: single-cell v2, single-cell v3, bulk genomic DNA, bulk RNA in vitro and bulk RNA in vivo. They are one method's source variants, not extra protocol-count rows or pooled experiments.

## Recorder and identifier context

🟢 The source CARLIN recorder has ten sense-oriented CRISPR/Cas9 target sites, with source 20-base targets, 3-base PAMs and 4-base linkers. Six guide designs were preserved from the previously tested GESTALT v6/v7 set and four redesigned for mouse compatibility. The recorder is placed in a GFP 3′ UTR before bGH polyA under CAG control. Exact full array and edited alleles are not reconstructed from these dimensions; no fixed edited length or particular indel is predicted.

🟢 The source distinguishes constitutive and inducible guide multiplexes and Dox-inducible Cas9 recording. Most experiments use the constitutive guide system. Induction and repair create inherited lineage alleles before preparation; library PCR does not create those historical edits. A structured lineage barcode is distinct from the Chromium cell barcode/UMI, bulk recovery UMI and sample/library index. Alleles can be shared by descendants and collide between independent lineages.

## Bulk genomic DNA

🟢 Up to 250 ng gDNA enters source UMI tagging with **NGS_UIM_D_F** (source spelling), containing the source CARLIN_fwd2/adaptor region and a 10-base random UMI. It is a **single extension**, ramping annealing/extension five times without another denaturation step, not five independent PCR UMI assignments. After AMPure purification the entire preparation undergoes 35-cycle NGS2_F/NGS1_R PCR, then 10-cycle P5/NGS2R_I# indexing. Exact extension/polymerase/primer/end and final workup details remain unassembled. Cleanup ratios described for the RNA branch are not silently copied to gDNA.

## Bulk RNA variants

🟢 A gene-specific RT_Bulk_CARLIN primer introduces a 10-base UMI during SuperScript III RT from up to 1 µg total RNA.

🟢 In vitro: 1× AMPure cDNA cleanup, 35-cycle NGS2_F/NGS1_Bulk_R PCR with Platinum Taq, 0.8× AMPure cleanup, 10-cycle indexing, then final 0.8× AMPure purification.

🟢 In vivo: purified cDNA enters 15-cycle NGS1_F/NGS1_Bulk_R Q5 PCR, followed by 0.8× AMPure cleanup. **Half** enters 15-cycle NGS2_F/NGS1_Bulk_R Q5 PCR, followed by 0.8× cleanup, 9-cycle indexing and final 0.8× cleanup. The first cDNA-cleanup ratio is not assigned from the specifically in-vitro clause. The untransferred half is unresolved, not presumed discarded.

🟢 The source bulk section reports MiSeq 250/6/250 cycles with 10% PhiX. Exact final molecular read/index/primer binding geometry remains unassembled; the six-base index read is not a UMI.

## Single-cell routes

🟢 Source Chromium 3′ v2 (Figure 5) and v3 (Figure 6) generate amplified cDNA. The graph starts at that source Step 2.3 preparation; both cited historical guides now have verified identities. Independent aliquots feed whole-transcriptome library continuation and targeted CARLIN enrichment. This is allocation of whole-cDNA mixtures, not selective purification before PCR. Transcriptome acquisition is NextSeq 500 28/8/91 cycles.

🟢 Targeted recovery takes 3–5 ng amplified cDNA into 15-cycle **10X-CARLIN_1-bio/P5-PR1 PCR**, followed by 0.8× SPRIselect. The physical biotin-bearing primer is represented as such, but its attachment position is unassigned pending actual Table S1. Incorporation into its source-derived priming strand does not imply copied biotin in every complementary/new strand.

🟢 Dynabeads kilobaseBINDER captures biotin-tagged products for 3 h at room temperature, followed by actual magnet/wash separation. **Half** the bound beads enter 15-cycle 10X-CARLIN_2/P5-PR1 PCR. Remove Dynabeads by magnet, retain library-containing supernatant and perform 0.8× SPRIselect cleanup. **One tenth** of that product enters eight-cycle SI-primer/Chromium-i7 indexing. Remaining bound beads and unused PCR products have explicit unresolved fates. Source template/primer/capture heterogeneity and carryover are not replaced with perfect purity assertions.

🟡 The private previews show a representative duplex from the nested-PCR
product class in the retained supernatant, after cleanup and in the indexing
aliquot. The duplex ends, modification positions and primer contacts remain
unresolved. [Accepted manuscript, Single-Cell RNA Sequencing Protocols](https://pmc.ncbi.nlm.nih.gov/articles/PMC7529102/)

🟢 The source uses polymerase supplied with the **10X v3 kit for all 10X PCRs**, including v2-derived capture material. Targeted acquisition is MiSeq 28/8/350 cycles, with 10% PhiX. Exact cell/UMI subdivisions, sample-index members and source-specific priming geometry are unassembled; current kit specifications do not fill them.

## Component ancestry and open sources

The accepted-manuscript design Methods explicitly starts from GESTALT guide designs and preserves six; the gDNA UMI-extension paragraph cites McKenna et al. (2016). These justify narrowly qualified component-ancestry proposals—guide-design subset and single-extension tagging strategy—not identical arrays, oligos, enzymes, adapters or complete recipes. No source-selected constructor is imported from GESTALT, scGESTALT or generic Chromium code.

Deferred: final published main, actual Table S1/construct/modified oligos, other blocked final-era supplements, source-version applicability, full physical array/strand/modification/end/capture/read geometry, remaining Chromium v2 molecular boundaries and other linked chemistry sources, and independent review. Availability failures do not establish absent disclosure. All previews remain private.

## Bounded publication follow-up (2026-10-30)

The associated accepted manuscript's Methods233–243 supports distinct genomic-DNA, bulk-RNA and single-cell CARLIN recovery procedures, but explicitly refers all primer sequences to TableS1. That actual required original is NIHMS1594358-supplement-8.xlsx, not supplement-7.docx. The required `actual_source_table` item remains uncovered; retyping a generic molecular endpoint as a library cannot substitute for reviewing that original or assembling its actual primer/product scope. The final published main also remains unreviewed. No whole accepted/final equivalence is asserted and no superseded preprint table is adopted.

The source-specific distinctions remain important: genomic DNA uses five anneal/extend ramps without repeated denaturation; bulk in-vitro and in-vivo RNA PCR routes differ; single-cell recovery uses half the bead preparation for nested PCR and one tenth of the resulting product for indexing (Methods243). Biotin belongs to the actual source-modified primer-derived population, not automatically every copied strand. The cited short links resolve to Chromium CG00052 Rev F for v2 and CG000183 Rev A for v3. Source10%PhiX is a physical DNA contribution if a later complete loading trace is modeled, not merely a computational run label.

This pass reread one existing associated-manuscript original, Methods233–243, and ran the mandatory cached-bundle scraper. Final-era TableS1 and the published main were not newly acquired or opened; historical failures are not current access claims. No module/build changes. Full input/primer/read geometry and exact source obligations remain explicit; notes status is a source-scope hold, not an absence finding.

## Bounded Chromium v3 transcriptome library review

The accepted Methods assigns Figure 6 whole-transcriptome libraries to Chromium 3′ v3. This downstream model starts with already amplified mouse cDNA. The vendor-authored [CG000183 Rev A v3 guide](https://raw.githubusercontent.com/Teichlab/scg_lib_structs/master/data/10X-Genomics/CG000183_ChromiumSingleCell3__v3_UG_Rev-A.pdf), §§3.1–3.2, describes combined fragmentation, end repair and A-tailing, followed by double-sided SPRIselect size selection. The private v3 transcriptome graph renders those steps with a representative paired cDNA fragment bearing one 3′ dA overhang at each end. The guide then places adapter ligation and sample-index PCR on the retained fraction.

Guide §4 supports the v3 read roles for the manuscript’s 28/8/91-cycle NextSeq 500 transcriptome acquisition. Read 1 contains the 16-nt cell barcode followed by the 12-nt UMI. The 8-cycle i7 read captures the sample index and Read 2 measures cDNA. The study's v3 shortlink did not resolve during this pass. The guide supports the v3 kit-family model, with the study’s exact revision, index members, oligo and full product sequences still open. The separate v2 transcriptome handoff remains open.

The v3 reference follows CG000183 Rev A §§3.3–3.6 from the adapter reaction
through post-ligation cleanup, sample-index PCR and post-PCR size
selection. The appendix on p. 55 identifies forward primer PN-2000095
and reverse primer PN-220103 with an eight-base sample-index window.
These are kit reference orders. The actual study index member and
occupied primer contacts remain open.
[10x CG000183 Rev A guide, §§3.3–3.6 and p. 55](https://raw.githubusercontent.com/Teichlab/scg_lib_structs/master/data/10X-Genomics/CG000183_ChromiumSingleCell3__v3_UG_Rev-A.pdf)

### Study-cited Gene Expression guides

The exact redirects from the associated Methods identify CG00052 Rev F
and CG000183 Rev A. The v2 guide specifies a 16-base cell barcode and
10-base UMI, and the v3 guide specifies 16 and 12 bases. The study's
28/8/91-cycle acquisition is a separate observation.

For v3, the oligonucleotide appendix provides the P5-side sample-index
PCR primer and the downstream Read 1 continuation. The private
transcriptome preview carries that guide-derived interval and the barcode
features from the indexed-product class through cleanup. The study's
selected i7 and occupied primer contacts remain unassigned.

[10x CG00052 Rev F](https://assets.ctfassets.net/an68im79xiti/RT8DYoZzhDJRBMrJCmVxl/6a0ed8015d89bf9602128a4c9f8962c8/CG00052_SingleCell3_ReagentKitv2UserGuide_RevF.pdf)
and [10x CG000183 Rev A](https://assets.ctfassets.net/an68im79xiti/51xGuiJhVKOeIIceW88gsQ/1db2c9b5c9283d183ff4599fb489a720/CG000183_ChromiumSingleCell3__v3_UG_Rev-A.pdf).

## Mouse bone-marrow single-cell amplicon readout

GSE146972 identifies GSM4413319 as a targeted RNA-derived library
from mouse bone-marrow LSK cells. Its paired MiSeq run SRX7916488 /
SRR11312002 stores fields of 28 and 350 bases, each fixed, without a
separate reported index field. The associated manuscript assigns
28 cycles to Read 1, 350 to Read 2 and 8 to i7 in its targeted
single-cell acquisition. Read 1 carries the cell and molecular
identifiers. Read 2 reports the lineage allele, and i7 carries the
sample index. The selected sample’s Chromium revision and native
index primer occupancy remain open.
[Associated manuscript, Single-cell sequencing and Filtering Reads](https://pmc.ncbi.nlm.nih.gov/articles/PMC7529102/)
[Official GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4413319)
[Official SRA run](https://www.ncbi.nlm.nih.gov/sra/SRR11312002)
