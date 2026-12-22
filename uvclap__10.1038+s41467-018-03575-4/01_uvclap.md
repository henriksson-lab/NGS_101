# uvCLAP: source-qualified private model

Maticzka, Ilik, Aktas, Backofen and Akhtar (2018), **uvCLAP is a fast and non-radioactive method to identify in vivo targets of RNA-binding proteins**, Nature Communications9,1142. [Defining method article](https://doi.org/10.1038/s41467-018-03575-4).

Positive preparation: stringent tagged-protein tandem affinity purification replaces antibody-specific isolation/membrane selection; adapter-tagged RNA is copied with barcoded RT primers, relevant cDNAs are pooled before gel fractionation, circularized, restriction-linearized and jointly amplified. This combination differs from merely changing a CLIP target or computational normalization. Earlier2017roX2 experiments cited in this article used uvCLAP; they do not create a second counted method or permission to import an unreviewed recipe.

Two originals inspected: final published PMC5861125 Results45–53/Methods171 and183–201; publishedSI/MOESM1 FigS1 originalPDFp2 and Table7originalp12, both rendered. MainXML/PDF describe the same original; source-text primer hits were followed to main187. Scraper reports5candidate hits/3files, including the same published main in two formats and Table7's concatenated tags. It is not evidence that other oligos are unpublished. Other figures, tables, peer-review material, linked studies and vendor protocols remain unreviewed. No directly linked original was chased in this pass.

The selected human preparation is HEK293 F1 hDHX9 replicate A. The exact GEO sample names anti-FLAG M2 bead capture, FLAG-peptide elution and MyOne C1 streptavidin capture. The main Methods print a UV-C exposure of 0.15 mJ/cm². The biotin mark used for the second capture is on the protein. [Matched GSM2258636 preparation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2258636)

🟢 NDB/TURBODNase/RNaseI37°C3min followed by immediate cooling trims RNA. T4PNK in MESpH6.0/NaCl/MgCl₂/Tween/RNasin treats cyclic-phosphate ends37°C20min. FigS1 explicitly names pre-adenylated3′linkers; main names T4RNAligase1. The regional view shows a ligation-competent RNA 3′ hydroxyl, the linker’s activated 5′ end and the resulting junction. The linker sequence and full product population remain unresolved. Excess-adapter washing precedes proteinaseKrelease and ZymoDNA CleanandConcentrator purification. Complete free/partly processed RNA and reagent classes remain unresolved in the mixture; a wash is not a perfect background classifier.

🟢 SSIII/barcodedRT produces cDNA. Relevant condition/replicate/control cDNAs physically pool before6percent/6MureaPAA size fractionation. CircLigase circularization and restriction linearization precede joint PCR. Exact circle/RT/linker/cut-site geometry, enzyme identity for restriction, PCRcycles/catalyst, fraction/run assignments and complete final library remain unassembled. Paired-end sequencing is the declared default; no exact cycle count is inferred from genomic analysis. Background peak rejection and UMI deduplication are computational, not chemical destruction of template DNA.

The selected Read 1 condition tag is `TGATA` in the archive’s first ten bases, as a 3 + 5 + 2 window; all 200,000 sampled Read 1 records of SRR3997085 carry it at cycles 4–8. The two separated random blocks are one logical UMI. 🟡 The replicate tag on the Read 1-oriented (linker-sense) strand is drawn as `DYRRY`: Read 2 of the replicate A runs starts `RYYRH`, the reverse complement of DYRRY, and Read 1 read-through shows D-Y-R-R-Y immediately before the adapter. The GSM2258636 label `RYYR` therefore matches the core as it appears at the start of Read 2, whereas GEO’s general text says Read 2 starts with the reverse complement of the 3′ barcode. The page states this orientation instead of treating it as a published error. A separate six-position ScriptSeq PCR index identifies size fractions.

Whole publishedPCRpatterns,5′→3′:

- Forward: `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT`.
- Indexed reverse: `CAAGCAGAAGACGGCATACGAGATNNNNNNGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT`.

The model imports canonical Illumina bodies and marks the six-positionPCRsampleindex placeholder as a fixed sample identifier whose actual value is unassigned, not a UMI. Main187's line-wrap spaces were removed for comparison, not interpreted as extra bases. Source-verifiedPCRpatterns alone do not establish RT/circle/PCR landing geometry. The selected condition and replicate tags are associated with the exact archived sample. Complete native primer contacts and separate index acquisition remain open.

The graph preserves actual captured/unbound/matrix/gel fractions and source joint pooling. No two-reader absence claim is made: the linker, RT primer and cut-oligo orders are open questions, not confirmed absent disclosures.

## Joint PCR precursor and product

🟡 The PCR input shows a representative strand from the source restriction-
linearized cDNA. Native primer footprints remain open. The product shows the
ScriptSeq primer-derived ends and six-position PCR sample index, with the
intervening cDNA and native primer overlaps left symbolic.

GSM2258636 directly delegates the post-gel cDNA preparation to König et al. (2011). Its §12 uses CircLigase II and a cut oligo to support BamHI opening. The uvCLAP article describes restriction linearization and locally replaces the amplification primers with ScriptSeq orders. The exact adaptation of the cut oligo, enzyme and opening location remains open. [Cited König iCLIP method, §§12–13](https://pmc.ncbi.nlm.nih.gov/articles/PMC3169244/)
[uvCLAP article](https://doi.org/10.1038/s41467-018-03575-4)
[Related roX2 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5710142/)

### Representative inline tags and paired reads

The PCR product now shows the two parts of the five-base UMI
flanking a five-base condition tag. The other end includes the
five-base replicate tag, whose within-family variation also
contributes to molecular identity. This arrangement follows
the article's barcode design and mate-specific trimming description.
The matched HiSeq 2000 runs SRR3997085–87 each store two fixed 75-base reads. Methods line 201 gives 5/10-base clipping of the first/second mate; the GEO Data processing field gives 10/5. The applied trimming, instrument cycles, index acquisition and occupied read sites remain open. [Matched SRA experiment](https://www.ncbi.nlm.nih.gov/sra/SRX1997890)
[Published barcode and read-processing Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5861125/)

## cDNA circle closure

The published human Methods and Supplementary Figure 1 place CircLigase after the denaturing cDNA gel and before restriction linearization. The private model follows one circle-competent cDNA class whose ends are compatible with the CircLigase requirement for a 5′ monophosphate and 3′ hydroxyl. Their covalent closure remains part of the reaction mixture. How the study installed those ends, the exact sequences at the closure and the human restriction opening remain unresolved. [Published uvCLAP Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5861125/) · [Period CircLigase manual, p. 2](https://biosearchtech.a.bigcontent.io/v1/static/manual_NXGENZ-002_circligase-ssdna-ligase#page=2)

### Pooled cDNA gel recovery

The published human uvCLAP procedure places the mixed RT products
on a denaturing gel with 6% polyacrylamide and 6 M urea. The model
now distinguishes selection of the pooled cDNA fractions from
recovery into the CircLigase reaction. The native fragment ranges,
gel extraction conditions and circle junction remain unassigned.
[Published human uvCLAP Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5861125/)

## Linker, RT primer and BamHI opening (review of 2026-12-20)

Sources checked for the native oligos: the published article (PMC5861125 Methods lines 171, 185–201), MOESM1 (Fig. S1, Table 7) and MOESM2; GSM2258636 extract protocol; König et al. 2011 iCLIP §§12–14 (the method GEO cites for the post-gel steps; its oligo table is not in the text extraction and its L3/Rclip bodies differ from the uvCLAP reads); Ilik et al. 2017 *Genes Dev.* Methods "uvCLAP" and supplemental figures (PMC5710142, the defining article's ref. 13); Aktaş et al. 2017 *Nature* Supplementary Table 2 (the publication of GSE85155); and the superseded bioRxiv 158410 v1 PDF and supplementary tables. Mandatory scraper runs found only the ScriptSeq primers and the Table 7 tag list. None of these prints the 3′ linker, RT primer or cut oligo. The Aktaş 2017 online Methods are behind a subscription page and were not read; GEO and the defining article do not delegate the procedure to that paper.

🟢 Ilik et al. 2017 (same laboratory, MLE uvCLAP) states two 3′ linkers L3A and L3B for biological replicates, barcoded RT primers, Circ LigaseII and BamH1 linearization before PCR. König et al. 2011 §12 uses CircLigase II, an annealed cut_oligo and FastDigest BamHI, and §13 AccuPrime Supermix 1 for PCR.

🟡 Read evidence (`tools/sample_ena_reads.py`; first 200,000 pairs of SRR3997085, first 100,000 Read 1 records of SRR3997086/87, untrimmed ENA FASTQ). Read 1 read-through: insert, a D-Y-R-R-Y tag, then `AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC` and a run-specific six-base block (`GGTAGC`, `CTAGCT`, `TAATCG` in runs 85/86/87; 827/831, 7300/7306 and 1214/1215 of the reads that reach it). Read 2 read-through: insert, `NN TATCA NNN`, then `AGATCGGAAGAGCGTCGTG` and the P5-side adapter. A minority of pairs read the contiguous body `AGATCGGAAGAGCGTCGTGGATCCAGACGTGTGCTCTTCC` (Read 2; its reverse complement in Read 1), which contains the BamHI site.

🟡 Inference shown on the page: RT primer `5′-p NN TATCA NNN AGATCGGAAGAGCGTCGTG GATCC AGACGTGTGCTCTTCCGATCT-3′` and linker `5′-App DYRRY AGATCGGAAGAGCACACGTCT…-3′`. This follows the König Rclip/L3 layout with TruSeq-compatible arms. The 21-base linker–RT contact is the only linker interval the reads can establish, because the printed reverse PCR primer covers the same bases. The RT primer 3′ terminus, the linker 3′ end and blocking group, and the cut-oligo sequence remain open. The PCR enzyme is drawn as the cited iCLIP AccuPrime Supermix 1 and marked inferred.

The final library in Read 1 orientation is ScriptSeq P5 primer – NNN TGATA NN – insert – DYRRY – Read 2 adapter – six-base size-fraction index – P7. TruSeq Read 1 and Read 2 primers are drawn as standard vendor chemistry (inferred). The runs are already split by size fraction; no index read is deposited.

Published discrepancy: Methods line 201 clips 5/10 bases from first/second mates; GSM2258636 Data processing gives 10/5. Both are shown on the page and declared as a `SourceDiscrepancy`.
