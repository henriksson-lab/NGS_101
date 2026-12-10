# m1A-ID-seq

Li et al.(2016), *Transcriptome-wide mapping reveals reversible and dynamic N1-methyladenosine methylome*. DOI https://doi.org/10.1038/nchembio.2040 .

## Sources and boundary

🟢 Publisher main title/abstract and Fig1caption establish antibody enrichment, native m1A RT stalling and demethylation comparison. The full main Methods were not obtained: the standard source tool records the defining DOI as manual/no open fulltext. This is not an inspected main protocol.

🟢 Published SI MOESM157, title/authors and Table1 p2 inspected; Fig2–5 pp4–7 source109–169 inspected. Table1 contains qRT-PCR validation primers, not established sequencing-library adapters. Mandatory scraper run; several hits concatenate neighboring table rows, so they are not used as a library sequence. The workbook opening is a peak-coordinate/results table; the workbook is otherwise unreviewed.

The rendered original SI p1 (not merely its extraction) prints footer DOI `10.1038/nbt.2040`, while matching title/authors and the publisher's supplement URL associate the file with `10.1038/nchembio.2040`. This bibliographic footer anomaly does not establish a chemical disagreement or justify switching sources. No public finished schematic is asserted.

## Positive molecular scope

🟢 SI Fig3 explicitly optimizes demethylation of immunoprecipitated m1A-containing RNA: pH6.5 and protein/RNA2:1; BSA is omitted because commercial BSA contains RNA contamination. The selected SI passage does not by itself identify the exact demethylase stock/cofactor/temperature schedule. The abstract identifies ALKBH3 biology; that does not establish that the library demethylation reagent is ALKBH3. The model leaves its identity unassembled.

🟢 SI Fig5 compares AMV and SuperScriptIII, selects AMV for signal/background and reports0.2mMdNTP/10mMMg optimized conditions. The local graph starts at the source IP-RNA boundary, then represents the source demethylation comparison and AMV copying. Intervening recovery and downstream library assembly/run geometry remain unresolved because main Methods are blocked. It does not import the contemporaneous m1A-seq NEBNext recipe.

🟡 `SelectedRNA.demethylated(positions)` is a selected-site chemical relation: supplied m1A residues become A while RNA coordinates remain. It neither predicts enzyme selectivity/conversion fraction nor removes other modifications. `selected_stop(index)` copies the supplied downstream suffix into complementary firstDNA orientation; it does not predict universal stalling, a full molecular RT/PCR product, or physical RNA cleavage.

## Distinctness, lineage and open work

This source-supported demethylation/AMV comparison differs from Dominissini2016's published SI alkaline m1A→m6A comparison. These two independent originals therefore have a chemical boundary beyond their names. Native m1A can cause multiple RT outcomes; no universal mismatch is assigned. Later m1A-MAP is not imported as a library recipe. Complete main Methods, exact protein/cofactor recipe, adapters/end processing/primer identities and acquisition remain blocked/unreviewed, not confirmed absent. No two-reader source/linked-material absence audit.

## Bounded publication hold, 30 October 2026

SIestablishes IP-RNA demethylationcomparison, pH6.5/protein:RNA2:1 andnoaddedBSA, AMV0.2mMdNTP/10mMMg optimizedbackground. Exact demethylase/cofactor/fullreactionorder andactualNGSlibraryproducer are notestablished byselectedSI. Table1is qRTPCRvalidation, not NGSadapterinventory. Keep blocked_mainrequired/uncovered; do notinventRT/PCR/libraryfinish fromcontemporaneousm1Aseq/MAP. Existing printedSIfooter nbt.2040 versus title/authors/publisherattachmentnchembio.2040 qualification retained; not a chemistry conflict.

Required item **blocked_main** remains unchanged and uncovered: Real required definingMethods unavailable/unreviewed; selectedSIcomparisons do not supplyactualNGSlibraryworkflow. No source-obligationexclusion or absenceclaim. The source investigation stopped at the capped original scope; no source/body expansion, acquisition, gate exclusion or public promotion occurred. Current model/renderer code was left unchanged.

## Sequenced 28S example and deposited library metadata (2026-12-03)

Supplementary Figures 4–5 identify the human 28S m1A1322 site in the assay and its AMV reverse-transcription comparison. The preview shows RefSeq NR_003287.4 positions 1313–1331, with separate native and demethylated inputs. It illustrates the selected cDNA stop before native m1A and a selected copy across demethylated A. These are local sequence outcomes for the reference interval. Other RNA modifications, fragment ends and actual primer identity are left unassigned. [Human 28S reference](https://www.ncbi.nlm.nih.gov/nuccore/NR_003287.4).

The authors’ original GEO records identify wild-type IP replicate 1 and demethylated replicate 1 as separate preparations, both using NEB library preparation modules and AMV RT with low dNTP. They report two artificial 5′ bases removed computationally and paired mapped reads on HiSeq 2500. ENA identifies WT-IP run SRR2636907 as paired. These records establish the library family and sample identity. They leave the exact NEB module, adapters, demethylase stock, and sequencing-primer geometry unassigned. The publisher PDF route returned the abstract page, so the defining main Methods remain open. [WT IP record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1906563). [WT demethylated record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1906565). [WT IP run](https://www.ebi.ac.uk/ena/browser/view/SRR2636907).

## Supplementary workbook and local hybrid geometry

The published MOESM158 workbook was checked across all four sheets.
Its wild-type HEK293T, ALKBH3-knockout, hydrogen peroxide and serum
starvation sheets list peak coordinates and enrichment statistics.
The workbook does not establish a library demethylase stock, primer
or adapter identity, or acquisition schedule. The primary article's
full Methods remain unavailable through the publisher route. The
authors' later protocol chapter describes the method family and
remains a separate original for follow-up.
[Published workbook](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnchembio.2040/MediaObjects/41589_2016_BFnchembio2040_MOESM158_ESM.xlsx)
[Later protocol chapter](https://doi.org/10.1007/978-1-4939-6807-7_16)

The selected 28S example now aligns both inferred first-strand
products to the same RNA reference interval. The native cDNA ends
before m1A1322. The demethylated comparison pairs DNA T with RNA A
at position 1322 and extends across the upstream reference window.
Both drawings leave the actual RT primer, fragment ends and frequency
of each copying outcome open. No study reads were sampled.


The 28S reverse-transcription views illustrate selected outcomes at A1322 from Supplementary Figures 4–5. The native and demethylated sequencing graphs begin at the RNA inputs identified by GSM1906563 and GSM1906565 and carry each preparation into paired HiSeq 2500 acquisition. The exact relationship between the 28S assay products and the deposited library intermediates remains open, along with the exact NEB module and library assembly.

## The AMV stop comparison at the readout

The selected untreated HEK293T IP archive stores two 101-base reads.
Its sample record names AMV and 0.2 mM dNTPs. Published Supplementary
Figure 5b gives 10 mM Mg²⁺ for the selected condition. The panel at
the readout shows a selected stop at the separately identified 28S
site from Supplementary Figures 4–5. It models loss of the copied
interval beyond the stop. Exact production library oligo sequences
and read-primer contacts remain open, so the 28S reference does not
supply known sequence to the production route.
