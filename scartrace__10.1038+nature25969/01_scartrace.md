# ScarTrace

Defining published original: **Whole-organism clone tracing using single-cell sequencing**, DOI[10.1038/nature25969](https://doi.org/10.1038/nature25969).

Private,incomplete capped source pass (2026-10-29);no missing-information claim accepted. Structural graph validity is separate from source completeness.

## Sources inspected

- `vanOudenaarden_Key_2018_Alemany_Whole-organism-clone-tracing-using-single-cell-sequencing.pdf`: Published institutional mirror identity/title/DOI;Methods1385–1402 andFig1d:RT/secondstrand beforeproteinaseK/nestedGFP PCR,wellpool/oilseparation/split,SORT-seq andadapterPCR,PE75NextSeq. Fig1d labelsIVT transcriptomebranch.
- `nature25969_41586_2018_BFnature25969_MOESM6_ESM.xlsx`: PublishedSupplementaryTable1 firstCELSeq2-BC-001 row andtablecolumnidentity;fullRToligo,8Nsegment,8ntcellbarcode,25T+VNanchor.
- `nature25969_41586_2018_BFnature25969_MOESM7_ESM.xlsx`: PublishedSupplementaryTable2 first384sheetrow;sourceT7-eGFPprimercomponent,GTCACCGGwellbarcode andAGGACGACGGCAACTACAAGGFParm. Wholeprimerjunctionunassembled,notinventedfromadjacentcolumns.

## Chemistry and scope

🟢 Published Methods: DAPI-negative live single cells are sorted into384wellplates containing mineral oil,uniquely barcoded RT primers,dNTPs,spike-ins and RNase inhibitor. Plates are spun/storedminus80°C;cells lyse65°C5min. RT42°C and second-strand synthesis16°C precede proteinaseK access to genomicDNA and nestedGFP PCR. The secondPCR introduces separate scarwellbarcodes. Original gDNA-only branch omits step1 (RT/secondstrand).

🟢 All wells are physically pooled,aqueous material is separated from oil,and the recovered mixture is allocated to scar and transcriptome libraries. This is an aliquot split,not DNA/RNA purification. Transcriptomes follow SORT-seq;Fig1d explicitly labelsIVT on pooledcDNA. Exact linked SORT-seq operational continuation remains unreviewed. Scar adapterPCR introduces IlluminaTruSeqadapters;source reports paired-end75bp NextSeq. No new cleanups invented between these stated operations.

🟢 PublishedTable1 first RTprimer is `GCCGGTAATACGACTCACTATAGGCCTTGGCACCCGAGAATTCCANNNNNNNNCGTCTAATTTTTTTTTTTTTTTTTTTTTTTTTTVN`;the explicit Barcode column is `CGTCTAAT`. Main transcriptomeanalysis identifiesRead1cellbarcode/UMI andRead2biological information. The8Nsegment is assigned UMI semantics with that source context;the25T+VNanchor is not another identifier. Table2 first scarbarcode `GTCACCGG` is separate from RNAbarcode and inherited GFPscar;its fixed GFP arm is `AGGACGACGGCAACTACAAG`. The adjacent Table2 pieces are one source primer reagent with an explicitly incomplete component inventory. They are not separately added oligos,and are not silently joined into a validated wholeprimer.

🟢 Histone-GFP recorder scars can occur in multiple transgene copies per cell. The local lineage feature describes inherited allele information,not a unique currentcell identifier,randommolecule UMI or a predicted indel string. Recorder creation remains upstream of actual NGS recovery. Computational clone filtering does not physically remove molecules in the graph.

Ancestry: published Methods expressly directs the transcriptome branch to SORT-seq (reference18) and gives a detailed Single-cellScarTrace ProtocolExchange original (reference33,10.1038/protex.2018.017). This is branch-specific operational inheritance,not identity with LINNAEUS/scGESTALT. Both directly linked recipes remain deferred under the three-original cap.

## Deferred

- Direct detailed Single-cell ScarTrace original https://doi.org/10.1038/protex.2018.017
- Cited SORT-seq source reference18 and exact transcriptome continuation
- Full nestedPCR/adapterPCR oligos,Table2 component junctions and product/read geometry
- Remaining supplements and independent source review

## Validation

Protocol-local source transcription and branch/order checks;sourceguard and scoped molecular audit recorded in source review. No full base-resolved products or chemistry completion claimed.


## Bounded publication review — 2026-10-30

The current graph is an illustrative example of one symbolic well, not a reconstructed experimental sample or verified 384-cell pool. Published Figure 1d schematizes 80% transcriptome and 20% scar branches; the inspected main Methods do not specify transfer amounts. This is a split of the pooled aqueous mixture, not purification of DNA from RNA. The selected source RT primer and scar-primer component inventory remain distinct; adjacent scar-primer columns are not silently assembled. Source mineral-oil/dNTP/spike-in/RNase-inhibitor supplies are molecular allocations, and the thermal/storage programme is a condition, rather than both being enzyme catalysts. RT now has an explicit catalyst allocation without importing an unreviewed SORT-seq enzyme identity or dose. The literal reviewed inventory leaves SORT-seq library manufacture unaccounted. Original required item `unassembled` remains unchanged and uncovered: the detailed ScarTrace Protocol Exchange original and SORT-seq predecessor, full nested/adaptor PCR, and molecular/read assembly still require follow-up. Both joint and gDNA-only graphs remain private.

This capped pass accepts no missing-information claim and adds no new originals. Source identity and inspected original locations are recorded in the source-review checklist.

## Transcriptome library handoff — 2026-12-04

ScarTrace Figure 1d and Methods direct the transcriptome aliquot of the pooled aqueous material to SORT-seq. The [original SORT-seq Methods](https://www.hubrecht.eu/app/uploads/2017/11/VanOudenaarden_Key_2016-Muraro_A-single-cell-transcriptome-atlas-of-the-human-pancreas.pdf#page=13) specify that pooled double-stranded cDNA is the template for linear amplification by in vitro transcription. The amplified RNA is the intermediate for subsequent library construction. SORT-seq delegates preparation to CEL-Seq2 and identifies TruSeq Small RNA primers for the Illumina library.

The [CEL-Seq2 detailed protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC4848782/) (Additional file 4, “RNA fragmentation,” “aRNA cleanup” and “Library preparation”) supplies fragmentation, bead recovery, adapter-bearing random-hexamer RT and amplification with Illumina RP1 and RPIX. Those operations are now shown after IVT in the zebrafish transcriptome branch. ScarTrace's own RT oligo supplies its eight-base UMI and cell barcode. Exact study reagent settings, index member and full primer contacts remain open.

## Separate readouts for archived zebrafish forebrain R1

The published Methods report paired-end 75-base NextSeq sequencing.
The transcriptome library uses Read 1 for the cell barcode and RNA UMI,
and Read 2 for transcript-derived sequence. Its independent scar library
uses Read 1 for the cell barcode and forward primer sequence, and Read 2
for the scar and reverse primer sequence. The scar supports lineage
analysis. Both cell barcodes indicate well identity.

The archived forebrain transcriptome (GSM2776950) and scar (GSM2776949)
libraries were sequenced on NextSeq 500. The transcriptome runs
SRR6020307 and SRR6020308 store mean mate lengths of 75.40/75.50 and
75.75/75.51 bases. The scar runs SRR6020305 and SRR6020306 store mean
mate lengths of 75.98/75.83 and 75.99/75.89 bases. Both records have
nonzero mate length variation. The archive statistics and published
acquisition description are distinct. No raw reads were inspected.
[GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE102990)

## Detailed original, reference manual, repository and GEO record — 2026-12-21

- 🟢 The detailed [Single-cell ScarTrace Protocol Exchange original](https://doi.org/10.1038/protex.2018.017) (v1, 12 June 2018; protocols.io ID 121998) is now on disk. It fixes the order and reagents: CEL-seq2 primer, spike-ins, dNTPs and SUPERase-In in 5 µl oil; lysis 65 °C; SuperScript II RT 42 °C for 1 h then 70 °C; second strand with E. coli ligase, DNA polymerase I and RNase H at 16 °C for 2 h; proteinase K 55 °C then 80 °C; **PCR I with eGFP-F1 and eGFP-R1** (NEBNext, 8 to 10 cycles, 58 °C); **PCR II with eGFP-F2_BC_5 and eGFP-R2_3** (8 to 10 cycles, 64 °C); pooling and a 1x AMPure cleanup; an 80/20 transcriptome/scar split; EXO-SAP, AMPure, library PCR with RP1 and a uniquely indexed RPIX (10 to 14 cycles, NEBNext) and two AMPure cleanups for the scar library; SORT-seq plus TURBO DNase for the transcriptome.
- 🟢 It names the four nested-PCR primers but **prints no sequence for eGFP-F1, eGFP-R1 or eGFP-R2_3**. Supplementary Table 2 prints only the eGFP-F2_BC family (T7 promoter and RA5, six N, an 8-nt barcode column and the GFP arm `AGGACGACGGCAACTACAAG`).
- 🟢 The reference manual (MOESM4 section 3.2) and MOESM5 section 1 give the 21-nt R2 arm: scar Read 2 starts with `GTCGGGCAGCAGCACGGGGCC` (the manual's `GGCCCCGTGCTGCTGCCCGAC` at the end of reverse-mapped reads is its reverse complement). The GFP reference marks the 3′ ends of F1 (after GACTT), F2 (after TACAAG), R2 and R1 (after GACAA) with arrows, without primer lengths or 5′ tails.
- 🟢 The repository (anna-alemany/scScarTrace) holds only analysis scripts.
- Discrepancy to record: the GEO scar record says the first 8 bases of Read 1 are the cell barcode, and its transcriptome record gives a 6-nt UMI then the barcode at bases 7 to 14. Supplementary Table 1 prints eight N before the 8-nt barcode, and Table 2 lists six N before the barcode column. Which sequence precedes the barcode in the scar amplicon is therefore not settled, and the six-versus-eight UMI length differs between the two sources.

**Disposition.** The hold stays. A schematic would need the PCR I primers and the complete eGFP-R2_3 oligo and the barcode order in eGFP-F2_BC; none is printed in any reviewed source, and placeholders for exact primers are not acceptable on a finished page. The protocol remains disabled until the authors' primer list (or a source that prints it) is obtained. No code was changed.
