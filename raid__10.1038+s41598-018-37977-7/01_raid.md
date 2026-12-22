# Combined quantification of intracellular (phospho-)proteins and transcriptomics from fixed single cells

Defining DOI: https://doi.org/10.1038/s41598-018-37977-7

## Published source scope

🟢 Gerlach etal., Scientific Reports9(2019), DOI10.1038/s41598-018-37977-7, published PMC6365588 final article. Read RNA-barcode production/conjugation, fixation/immunostaining and library Methods62–90; computational identification96; workflowResults122. Published SI MOESM1: FigS2/caption and Detailed RAID Library Preparation Protocol for Keratinocytes, explicitly dated2018-05-15, pp8–10 through first-strand cleanup; downstream second-strand/IVT headings were inspected only for scope. Original renderedp8 checked for primer fields/colour highlighting. Mandatory scraper run; compensation primer/ARC marker verified in the article.

This is an RNA-reporter antibody method, not a DNA-tagged antibody recipe. It uses capped polyadenylated synthetic RNA with an explicit15nt reporter UMI and10nt antibody-identity region. The reporter UMI is inherited from a diversified template population; separate IVT copies need not have different reporter-UMI sequences. No unique-per-transcript quantitative efficiency is predicted.

## Reporter production and covalent conjugation

🟢 Source mMessage-mMachineT7 production creates capped reporter RNA, followed by RNA-column purification. FigS2 assigns a28nt polyA tail. Full DNA-template/transcription boundaries, cap atom structure and exact linker geometry are unassembled. The graph begins with this pre-produced reporter, retaining explicit RNA/cap semantics. The12nt identification marker is printed as `ATCAGTCAACAG` in DNA-template/readout spelling; the RNA molecular scene derives `AUCAGUCAACAG` and does not assert ribothymidine residues. Local ligation geometry is explicitly unreviewed/unassembled, not claimed unreported by the original.

🟢 T4RNA-ligase labeling incorporates source pCp-Azide at the RNA3′end overnight16°C. RNA purification removes excess reagent. DBCO-PEG12-TCO is added20fold molar excess overnight at roomtemperature, followed by another RNA purification. The resulting RNA-TCO couples to antibodies previously functionalized with NHS-SS-Tetrazine,1h roomtemperature in borate-buffered salinepH8.4. Upstream antibody functionalization is a named unassembled source input; it is not manufactured by a shared default recipe. pCp/linker chemistry is retained as typed end-label state rather than guessed atom/base-level geometry; the drawing is a partial reporter-body view, not an assertion that the added end label is a nucleotide-free block.

## Fixed-cell handling and first strands

🟢 Keratinocytes are reversibly fixed with2.5mMDSP plus2.5mMSPDP45min, quenched with Tris/salt, blocked/permeabilized with PFBB/tRNA/RNase-inhibitor/0.1%TritonX100, and stained overnight with ARCs. Six gentle10ml washes physically remove unretained material; neither quenching nor staining is treated as purification.

🟢 FACS collects cells into separate primer/mineral-oil-preloaded384well plates. DTT reverse-crosslinking25°C45min then65°C5min releases cellular RNA and the RNA-side ARC label. The selected reducibleSS-containing connection is broken; reporter RNA and5′cap are not deleted. Reduced protein/fixative/linker species remain in the well.

🟢 MaximaHminus produces first strands from endogenous and reporterRNA without covalently fusing those RNA populations. Barcode Compensation Primer `GGGAGACCGACGAAACTGTTAACG` is added with heat/steppedcooling before pooling. Full binding/protection geometry is unassembled. Source first-strand wells are pooled, mineral-oil upper phase removed, lower aqueous phase transferred, then ExonucleaseI37°C20min. DNA-digestion products persist until the source AMPure/PEGNaCl/ethanol physical cleanup. Possible RNA and reagent carryover remain unquantified.

## Source primer/run compatibility remains open

The published SIp8 prints an N8 random window followed by highlighted8nt cell barcode `CGTCTAAT`; its full cell-code list is referred to as “supplementalfileF5”. The published main reports63cyclesRead1,14cyclesRead2 and6cyclesIlluminaindex, with transcripts/ARC inRead1 and cellbarcode/UMI inRead2. Without full sequencing-primer coordinates, N8+cell8 cannot simply be reconciled to14cycles. The model does not silently substitute a familiar CEL-seq2 N6 primer, assign an exact RT-UMI width or declare a completed run plan. ReporterUMI15 is a separate explicit identifier and is unaffected. Pipeline read-name swapping is computational, not a reversal or transformation of physical DNA.

The SI IVT recipe also prints “TTP” in its T7-nucleotide table. That label is left uninterpreted; no thymidine-containing RNA or corrected nucleotide recipe is constructed. Full fileF5 identity, second-strand/IVT chemistry, compensated secondRT, two PCR stages, index/read geometry and source-linked SORT-seq/CEL-seq2 originals remain deferred. No absence finding or whole-recipe inheritance is authorized. The source explicitly attributes the frontend to modified SORT-seq/CEL-seq2 and related antibody-conjugation strategies; these are scoped lineage candidates, not exact version equivalence.

## Bounded publication follow-up (2026-10-30)

The published detailed protocol supplies downstream steps that the current first-strand graph does not yet implement: second-strand synthesis (SI383–435), IVT (438–460), compensated/random-octamer RT (501–535),12-cycle preamplification (538–568),6-cycle indexing PCR and final cleanup/Qubit/Bioanalyzer (600–666). The actual RNA→DNA-producing finish is available for modeling; the broad required `unassembled_source` item remains uncovered, not excluded. Full occupied polymers, pCp/linker structure and historical cell-primer/read compatibility remain unassembled. The source's IVT “TTP” label is unresolved, and N8 plus cell-code8 versus14-cycleRead2 is not silently replaced by a familiar CEL-seq2 architecture.

This bounded pass makes only one molecular-inventory correction: source ATP used during pCp-Azide RNA labeling is a molecular structural contribution distinct from the ligase catalyst. Packaging/separate-stock count and dose remain unassigned; this does not invent a new fresh addition or complete the donor/junction chemistry. Two existing published originals only; no acquisition or broader source expansion. Notes status remains a model-scope hold.

## Amplified RNA handoff review, 3 December 2026

The graph now consumes the recovered first strands in the published second-strand enzyme mixture. Bead cleanup and the 6 µl collection supply IVT. Exonuclease I and rSAP treatment and the following bead cleanup precede the 5 µl allocation to library reverse transcription. The remaining amplified RNA can be stored as directed in the supplement. The diagram leaves the printed TTP label uninterpreted and does not assign exact polymers or footprints.

## Primer contacts on the ARC reporter

The bounded recheck covered the published RNA-barcode template and library Methods (JATS 62–66 and 86–96), Supplementary Figure S2 and the detailed prep's primer list and library RT sections (pp. 8 and 11), plus the cited RAID analysis repository's README. The mandatory scraper reran on the local bundle. The printed RT example contains the cell barcode `CGTCTAAT`, followed by 24 thymidines and the terminal V. The terminal C before the reporter's 28-base poly(A) tail supports a local contact with the G member of the primer pool. The private page shows that derived C–G contact and the 24 paired tail positions. [Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC6365588/), [Detailed preparation and example primer](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41598-018-37977-7/MediaObjects/41598_2018_37977_MOESM1_ESM.pdf#page=8)

The printed Barcode Compensation Primer occurs in the reporter coding design near its 5′ end. Its local reverse-complement footprint is shown on the derived first-strand DNA and the later antisense IVT RNA. These are conditional contacts on the reporter-derived class. The model leaves occupied sites across the transcriptome and exact full-length products unresolved. The central transcription guard normalizes the V placeholder to N, so a separate local test compares the whole original primer including V.

The cited analysis README confirms the 15-base reporter UMI and 10-base antibody barcode near the reporter marker. The cell-primer repertoire referred to as F5 and the physical 14-cycle Read 2 coverage remain unresolved. GSE115981 remains a read source to consider after completing the cited preparation-source review. No reads were sampled. [RAID analysis repository](https://github.com/jessievb/RAID), [GEO study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115981)

The published detailed prep specifies a mixed library RT stock containing
the Barcode Compensation Primer and the forward-handle random octamer.
The private graph consumes both oligo classes from that stock and passes
the resulting RT mixture into the reported 12-cycle preamplification.
The forward and reverse PCR primers are shown as source inputs. Their
occupied sites across the mixed precursor population remain unresolved.

## Indexing PCR and the sequencing handoff

The published detailed preparation lists the forward library primer and a
reverse primer with a variable six-base index on p. 8. Its pp. 11–12 place
Exonuclease I and AMPure cleanup between the preamplification and six-cycle
indexing PCR. The graph takes the recovered 15 µL preamplified stock into
the indexing reaction with its forward primer from the 9 µL mix and its
separately added indexed reverse primer. A conditional duplex reproduces
both checked contacts on the selected preamplification product. The indexed
example retains the known adapter arms and a variable index, with the
intervening sequence and actual stock members open.
[Detailed preparation](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41598-018-37977-7/MediaObjects/41598_2018_37977_MOESM1_ESM.pdf#page=12)

The workflow follows the indexed mixture through the second Exonuclease I
treatment, bead cleanup, and the final Qubit/Bioanalyzer allocation. The
NextSeq 500 plan records 63 Read 1 bases, 14 Read 2 bases and six index
bases from the defining Methods. Occupied sites on the native library,
Read 2 coverage of the cell barcode and random window, historical cell
primer repertoire, and cited SORT-seq/CEL-seq2 applicability remain open.
No reads were sampled.
[Defining library Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6365588/)

The published supplement concludes library preparation with Qubit and Bioanalyzer assessments. The graph allocates analytical material separately for each instrument and keeps the production library on the sequencing branch. Assay volumes and full read-primer geometry remain open.

## Selected ordered RT primer

The published Supplementary Table 1 **Plate Specs** sheet identifies the Detailed Protocol p. 8 example as Plate 1 well A01, **CelSeq-dTV1**. The full vendor order matches the printed example, including the eight-base variable window and terminal V. The historical F5 filename and the selected cell-to-well mapping remain open. [Published Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC6365588.1/41598_2018_37977_MOESM4_ESM.xlsx)


The Plate Specs worksheet contains 384 unique whole orders in four 96-well stock plates. All rows share the 50-base handle, eight-base random window, 24-base dT tract and printed terminal V. Each has a distinct eight-base cell barcode. The workbook gives stock-well identities. Mapping those wells to selected biological samples and identifying the historical F5 filename remain open. [Published Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC6365588.1/41598_2018_37977_MOESM4_ESM.xlsx)

## Read layout, cited predecessor and printed conflicts (2026-12-20)

The published Supplementary Table 1 Plate Specs worksheet is the cell
primer list. The SI p. 8 calls it “supplemental file F5”; the published
supplement mapping assigns it to MOESM4, so the filename difference does
not leave a separate source unread.

Library RT primes the antisense amplified RNA with the forward-handle
octamer. The representative library is therefore P5 and the Read 1 arm,
the random octamer copy, the transcript or reporter, an A24 copy of the
RT poly(dT), the reverse complements of the cell barcode and random
window, and the Read 2 arm with the six-base index and P7 (🟡 derived
from the printed primers). TruSeq Read 1, Read 2 and i7 index sequencing
primers are drawn from Illumina reference sequences as standard vendor
chemistry. Read 2 starts in the random window and continues into the cell
barcode.

🟢 The published Methods report 63, 14 and 6 bases for Read 1, Read 2 and
the index. 🟢 Every published RT primer carries an eight-base random window
and an eight-base cell barcode, 16 positions. 🟢 The cited ID-seq
predecessor (ref. 13, PMC6008431 Methods, “CEL-seq2 mRNA quantification”)
printed an eight-base window with a six-base sample barcode and 14
nucleotides in Read 2. 🟡 The RAID value therefore appears to carry over the
predecessor length. Six-base prefixes of the 384 RAID barcodes give only
380 distinct values. The ENA run report for SRR7357194 gives 79 bases per
paired spot on aggregate, equal to 63 + 16. The page keeps the printed 14
bases and shows the conflict. Per-read deposit lengths were not examined
and no reads were sampled.

🟢 The SI IVT Reaction Mix for the MEGAscript T7 kit lists “TTP”. T7 in
vitro transcription makes RNA and needs UTP, so the page draws amplified
RNA with uracil and shows the printed label as a discrepancy.

Ref. 13's Methods contain no second-strand or IVT procedure; they defer
to CEL-seq2. The RAID SI Detailed Protocol gives those steps, with
reagents, for this study, so no step is inherited from ID-seq, SORT-seq
or CEL-seq2. Those citations are lineage, not procedural sources for
the modelled route.
