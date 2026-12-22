# scGRO-seq — research notes

## Sources read

- 🟢 Mahat et al. 2024, DOI `10.1038/s41586-024-07517-7`, PMC article, Methods and Supplementary Table 7 (`41586_2024_7517_MOESM1_ESM.pdf`).
- 🟢 Round 2026-10-17-breadth-first-16 re-read the published Methods in `s41586-024-07517-7_PMC11222150.xml.txt`: propargyl nucleotides and adaptor design lines 185–195; cell line/culture/sample preparation lines 197–215; nuclear run-on line 217; single-cell sorting line 219; CuAAC lines 221–227; RT and pre-amplification lines 229–233; DASH lines 235–237; final PCR and NGS lines 241–243; read trimming and demultiplexing line 247. Supplementary Information MOESM1 lines 131–150 (Table 7) and 167–240 (Tables 8 and 9).

## Construct path

🟢 Engaged polymerases extend nascent RNA during a nuclear run-on with 3′-O-propargyl NTPs, which both terminate extension and leave a clickable alkyne. 🟢 An azide-bearing oligo is joined by click chemistry and supplies the recovery handle plus molecular/cellular identifiers. Reverse transcription reads across the triazole junction before indexed Illumina amplification.

## Published azide adaptors

🟢 Supplementary Table 7 prints three alternative 5′-AzScBc designs. Here `J` denotes a well-specific cell-barcode base and `N` a random UMI base. The reported 43/86-nt lengths include the modified azide-dT at the 5′ end; the paper does not enumerate all 96 actual `J` sequences per design.

- Design 1, 10-nt cell barcode and 6-nt UMI: `5′-[azideT]JJJJJJJJJJNNNNNNGATCGTCGGACTGTAGAACTCTGAAC-3′`.
- Design 2, 12-nt cell barcode and 4-nt UMI: `5′-[azideT]NNNNJJJJJJJJJJJJGATCGTCGGACTGTAGAACTCTGCGGCCGTGCTCGTTTTCGAGCACGGCCGCAGAGTTCTACAGTCCGA-3′`. This 86-nt oligo folds into an EagI-site hairpin; its 3′ end primes reverse transcription, and EagI cuts the site before PCR.
- Design 3, 10-nt cell barcode and 5-nt UMI: `5′-[azideT]ACAGGNNNNNJJJJJJJJJJAGATCGGAAGAGCGTCGTGTAG[SpC3]-3′`. The terminal C3 spacer blocks unwanted extension. The 5′ `ACAGG` supports DASH depletion of empty-adaptor amplicons.

## Reaction conditions read in this pass

🟢 Nuclei are isolated by douncing in Triton X-100 buffer or cells are permeabilized in Tween-20/NP-40 buffer, then stored. The run-on uses 2× buffer with 400 mM KCl, 0.05% Sarkosyl and 50 µM of each 3′-(O-propargyl)-ATP/CTP/GTP/UTP (Jena NU-945 to NU-948) for 5 min at 37 °C, after which the nuclei are washed three times. 🟢 Single cells or nuclei are FACS-sorted into 96-well plates holding 2.5 µl of 8 M urea, one barcoded 5′-AzScBc oligo per well. 🟢 CuAAC runs at 30 nM adaptor, 800 mM sodium ascorbate, 15% PEG 8000, 1 mM CuSO4, 5 mM BTTAA and 2.66 M urea in 7.5 µl for 2 h at 50 °C, is quenched with 5 mM EDTA, pooled, freed of PEG with TRIzol and of the copper reagents through a 3 kDa Amicon filter, then fragmented with 10 mM ZnCl2 for 5 min at 65 °C. 🟢 RT uses RNase H− M-MuLV reverse transcriptase (Thermo EP0751) with 16% PEG 8000, 1 µM RT primer (omitted for the hairpin design) and 1 µM TSO for 2 h at 50 °C.

🟢 The cDNA is then size-selected on 10% denaturing PAGE away from the unclicked 5′-AzScBc DNA and the empty cDNA formed between adaptor and TSO — a physical separation that precedes DASH; the graph now draws it, and DASH remains a cleavage that blocks amplification rather than a physical removal. 🟢 Pre-amplification and the final PCR both use NEBNext Ultra II Q5 2× master mix (NEB M0544) with 0.5 µM unique dual-index primers.

🟡 Supplementary Tables 8 and 9 print the same six-cycle 98 °C / 60 °C / 72 °C program although the Methods call the final one a "two-step" program; the model therefore states six cycles only for the pre-amplification and makes no claim about the final cycle count. This is shown on the page.

🟢 For the two 43-nt designs, a separate RT primer is added; the 86-nt hairpin is itself the RT primer. The Methods specify a template-switching oligo, dual-index PCR primers, and a 64/43/8/8-cycle NovaSeq run, but do not print those ordering sequences. After the two-hour click reaction, the authors fragment the clicked RNA with ZnCl2, reverse-transcribe through the junction, size-select the cDNA on 10% denaturing PAGE, pre-amplify six cycles, cleave empty-adaptor amplicons with Cas9/guide RNA (DASH), then perform final indexed PCR (article Methods, lines 222–245). The undesired amplicons arise from RT of unclicked azide adaptor with TSO; copies outside the selected band are excluded physically, while the co-recovered empty copies are cleaved and remain in the final PCR input. The Methods print Read 1 trim motif `CCCCTGTCTCTTATACACAT` and Read 2 trim motif `AGATCGGAAGAGCGTCGTGT`, and extract cell barcodes and UMIs from the start of Read 1 (line 247).

🟡 The schematic uses design 3 as a representative 10/5 barcode/UMI construct; its final Illumina junction is inferred. 🔴 The exact 96-member cell-barcode inventories and the TSO, RT, PCR, and DASH guide ordering sequences remain unresolved from the source material reviewed here. The original DASH paper and its linked Table S1 explain Cas9 depletion but list guides for unrelated targets, so those guide sequences cannot be imported. The cited Miller–Kool 2004 azide-synthesis paper is purchase-gated; the defining article itself reports the iodinated-to-azide substitution conditions.


## Native graph migration — 2026-10-18 batch11

Source scope (2 originals, capped): PublishedPMC11222150 adapterdesign189–195, nuclei/runon/sort/CuAAC/RT/PCR/DASH/sequencingMethods207–243; publishedMOESM1 SupplementaryTable7 physicaladapterdesigns andTables8–9 PCRprograms approximately131–270.

Local graph replaces genericclicked_nascent_rna/Illumina branch. Selecteddesign3 hasphysical5′azideT,ACAGG,N5UMI,J10cellbarcode,sourceDNAarm andphysical3′SpC3; copies omitchemicaltriazole/spacer. Source2×runonbuffer is separated fromfinal25µM eachNTP/0.025%Sarkosyl. Actualrunonpellet/washes, CuAACmixedoriginals, physicalpool/reagentcleanup/Znfragmentation, switchedSS RT/PAGE, sixcycleprePCR/cleanup, DASH andsourceTable9finalPCR are ordered. OriginalgenomicDNA/otherRNA/proteinclasses retain independentpossiblefates throughactualrecoveries. DASHcleavage fragments explicitlyenterfinalmixedPCR; nonamplification isnotphysicaldiscard. Source64/43/8/8 mask retained.

Deferred scope: FullnativeRTprimer/TSO/indexprimer orderingstrands, triazole firstcycle/nativeendpoint geometry remain unassignedwithininspected scope. Design1/86nthairpindesign2 arealternativeexperiments; no selfpriming/hairpin defaults inheritedinto design3. ActualCas9cutcoordinates/partition andfinalPCRMethods two-step terminology versusTable9sixcycleprogram remain qualified.

Verification: 1 modifiedoriginaladapter test;13steps/15unresolved0contradictory. Allfourpages build; sourceguard17checked/0failed/9unassigned; pairing0; review schema checked. No sourceabsence/status upgrade follows.

## Pre-amplification strand follow-up

The original graphic in Supplementary Fig. 3b (MOESM1 PDF, page 13) shows both internal PCR products in the sense orientation. The visible TSO-derived footprint is `CGGAGATGTGTATAAGAGACAG`, followed by the junction `GGG`. The desired branch contains a nascent-RNA-derived insert before `TACAGG`; the empty branch joins `GGG` directly to `TACAGG`. Both continue through the UMI, cell barcode and adaptor arm. The model draws the reverse-complement window on each single-stranded cDNA input and both strands on each pre-amplified product. [Published article and supplementary information](https://doi.org/10.1038/s41586-024-07517-7)

The ends of both drawn products continue beyond the figure's window. The reviewed Methods, Supplementary Tables 7–9 and Fig. 3b establish the interior, the reagent class and the thermal programs. Both native primer 3′ landing spans and the complete ordered RT, template-switch and PCR oligos remain open. The reported FASTQ trim motifs provide an independent orientation check for the windows.

## DASH assembly and mixed PCR handoff

The defining Methods describe preparing the Cas9–gRNA complex separately
before adding it to the cleaned pre-amplification mixture. The schematic
shows that binding step and carries the prepared mixture into the cleavage
reaction. Both classes enter as part of the same cleaned PCR preparation.
The final PCR takes the surviving library and the cleaved empty-adapter
fragments together. Guide ordering, target occupancy and the native PCR
primer contacts remain unresolved.

## Design 3 read directions and sequencing records

The 43-nt design 3 sense strand in Supplementary Fig. 3b puts the
template-switch side at the left and the cell-barcode side at the right.
Read 1 traverses the cell barcode and UMI toward the RNA-derived insert.
In a short molecule, its published trim motif `CCCCTGTCTCTTATACACAT` is the
prefix of the reverse complement of the TSO footprint followed by `GGG`.
Read 2 traverses the insert from the template-switch side toward the copied
barcode adaptor arm, whose sequence starts with the published Read 2 trim
motif `AGATCGGAAGAGCGTCGTGT`. The two motifs locate read-through sequence
on opposite arms. The exact first-cycle entry points, complete primer
orders and physical library termini remain unresolved. Figure 3b ends its
regional sketch with ellipses on both sides.

The defining Methods report a NovaSeq SP100 recipe with Read 1 at 64 cycles,
Read 2 at 43 and two eight-cycle index reads. Both pre-amplification and
the post-DASH PCR use unique dual-index primers. The Methods identify the
polymerase mix and Supplementary Tables 8 and 9 give the programs. The
study-selected dual-index pair, primer orders and any changes of indexed
stocks between PCR rounds remain open. No purification between the
DASH reaction and the final PCR is reported. The retained library view depicts
the productive duplex from that mixture.

The [source deposit GSE242176](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE242176)
includes multiple workflows and run configurations. One paired scGRO-seq
NovaSeq 6000 record is mESC Exp261_c15 (GSM7750442 / SRX21592894 /
[SRR25872243](https://www.ebi.ac.uk/ena/browser/view/SRR25872243)). Its original SRA
metadata name `scGROseq_Exp261_c15_R1.fastq.gz` and `scGROseq_Exp261_c15_R2.fastq.gz`
as the submitted mate files. Both have 792,232 records. The mean lengths are
40.06 and 41.43 bases, with standard deviations 12.75 and 3.43 bases.
The inventory lists no separate index-read file. These aggregate statistics
establish variable stored lengths. The acquisition cycles, clipping history
and exact adaptor design for this run remain open.
[Original SRA experiment package](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR25872243&rettype=full&retmode=xml)
The early mESC Exp93b_c04 (GSM7750382 / SRX21592850 /
[SRR25872287](https://www.ebi.ac.uk/ena/browser/view/SRR25872287)) is a single-end
NextSeq 500 run in the archive, although the GEO sample reproduces the
generic paired-end preprocessing paragraph. The records do not establish that
every experiment used design 3, or that deposited sequence lengths equal
the reported instrument recipe.

Read sampling remains gated by the cited 5′-azide oligo preparation source
Miller and Kool (2004), whose publisher PDF returned HTTP 403. The original
Click-Code-Seq reference illustrates triazole formation in a separate DNA
assay. Its supplement was checked in prior passes. The scGRO-seq Methods
specify the actual click conditions locally.

## Design-3 adaptor precursor follow-up

The scGRO-seq Methods describe replacing the 5′ iodide on the synthesized
DNA adaptor with azide. Supplementary Table 7 gives the design-3 adaptor
with its 3′ C3 block, barcode window, UMI and constant arm. The graph
now tracks the 5′ iodo-dT precursor into the active azido adaptor. In the
clicked RNA–DNA conjugate the azide has reacted to form the triazole. Free
azido adaptor remains a separate possible carried species. The C3 block
remains on the original adaptor. [Mahat et al., Methods, Single-cell
barcoded DNA adaptors and CuAAC](https://doi.org/10.1038/s41586-024-07517-7)

The original Miller and Kool Supporting Information is archived with its
publisher checksum. Table S1 characterizes model 5′ azido oligonucleotides.
Table S2 gives a separate sulfur-functionalization procedure. The full
article remains the missing delegated original for the 5′ azidation
step, under manual request #200. The recovered supplement supplies no
study-specific indexed primer or final library terminus. The readout
continues to show the verified internal segment and the reported read
directions. Both native library ends and both entry sites remain open.
No raw reads were sampled. [Miller and Kool Supporting Information](https://ndownloader.figshare.com/files/5183449) ·
[Full ACS article](https://pubs.acs.org/doi/10.1021/jo035765e)

## Miller and Kool azidation original and inferred library ends — 2026-12-20

🟢 The Miller and Kool (2004) version of record is now on disk (manual
request #200). It is the delegated original for one step only: converting
the 5′ iodide to an azide. Its Experimental Section, "5′-Iodide to Azide",
treats the still-protected, CPG-bound 5′-iodo oligonucleotide with
saturated NaN3 in anhydrous DMF. The solution is passed between syringes,
sealed and shaken for 1 h at 60 °C, then washed with DMF and CH2Cl2. The
paper's other procedures deprotect and cleave in concentrated NH4OH for
17 h at 60 °C. Trimer conversion is complete in 1 h, and heptamer yields
are 56–83%. The scGRO-seq Methods restate the 60 °C, 1 h sodium-azide step
without a deviation. The paper prints no adaptor, primer, index or library
sequence, so it has no bearing on the library ends. The graph's azide
condition now names the solid-support DMF procedure. [Miller and Kool 2004](https://doi.org/10.1021/jo035765e)

🟡 The final library is now drawn with **inferred** outer ends:

- Barcode side: the published 22-nt design-3 arm
  `{{= chem.ARM }}` is the 3′ part of the TruSeq Read 1 site. Read 1
  reports the cell barcode and UMI first, so a Read 1 primer must land
  there. The drawing completes the site with `{{= chem.TRUSEQ_R1_OUTER }}`,
  then an 8-nt i5 and P5.
- Template-switch side: the published TSO footprint
  `{{= chem.TSO_FOOTPRINT }}` matches the 3′ 22 nt of the Nextera Read 2
  site. Supplementary Fig. 3b prints it with leading ellipses, so the TSO
  continues 5′. The drawing adds `{{= chem.NEXTERA_R2_OUTER }}`, then an
  8-nt i7 and P7.

The sequencing primers (TruSeq Read 1 and Index 2, Nextera Read 2 and
Index 1) now land on this construct by computation. The Methods name
"unique dual index" PCR primers in both PCR rounds but print neither them,
the TSO nor the RT primer. Which oligo supplies each outer base, the
selected indexes and any change of primer set between the two PCR rounds
therefore remain open.

Bounded read check, now that the cited procedural originals are read:
{{= chem.READ_THROUGH_SAMPLE }}, kept outside the repository. The deposit
is pre-processed. Adapters are mostly clipped and the barcode/UMI pair
appears in the read name. Twelve Read 1 records keep read-through past the
ME complement into `CCGAGCCCACGAGAC` (Nextera S7 complement), some followed
by index-like bases. This observed sequence supports the Nextera Read 2
entry bases 5′ of the footprint. It does not say whether the TSO or the i7
primer supplies them. Read 2 (43 cycles) cannot extend past the 22-nt arm,
so the TruSeq Read 1 completion is not observed in reads.
