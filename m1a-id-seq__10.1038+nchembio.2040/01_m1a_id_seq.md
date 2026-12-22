# m1A-ID-seq

Li et al.(2016), *Transcriptome-wide mapping reveals reversible and dynamic N1-methyladenosine methylome*. DOI https://doi.org/10.1038/nchembio.2040 .

## Sources and boundary

🟢 The published version of record (user download 2026-12-22) and its Online Methods are now read; see **Published Online Methods and the modelled library (2026-12-22)** below, which supersedes the earlier statements in this note that the main Methods were unavailable.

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

## Published Online Methods and the modelled library (2026-12-22)

Sources read this round: the published article PDF (`user_nchembio.2040.pdf`, Nat. Chem. Biol. 12, May 2016), Online Methods **Antibodies**, **m1A-ID-seq**, **Pre-processing and alignment of reads**; the user copy of MOESM157 (byte-identical to the publisher SI already read); and the authors' protocol chapter (Li, Peng and Yi, *Methods Mol. Biol.* 1562, chapter 16, doi:10.1007/978-1-4939-6807-7_16) §§2.7 and 3.7 with Notes 4, 20 and 21.

🟢 Published route (Online Methods, m1A-ID-seq): poly(A)+ RNA is fragmented to ~150 nt with NEB magnesium fragmentation buffer and ethanol-precipitated; denatured RNA is incubated with anti-m1A antibody (MBL D345-3) in IPP buffer overnight at 4 °C, captured on Protein A/G UltraLink resin, washed (IPP, low-salt, high-salt, TEN) and eluted competitively with 3 mg/mL N1-methyladenosine, then phenol–chloroform extracted and ethanol precipitated. For the (+) demethylase sample, ~10 ng IP RNA is treated with purified **AlkB** (protein:RNA 2:1) in MES pH 6.5 with Fe(II), 2-ketoglutarate, ascorbate and RNase inhibitor, 2 h at 37 °C, quenched with EDTA and re-purified. Input, IP and (+) demethylase RNA are reverse transcribed with **AMV and random primers** (0.2 mM each dNTP, 10 mM MgCl₂, 42 °C 1 h) and made into libraries with the **NEBNext Ultra RNA Library Prep Kit for Illumina (E7530, unstranded)**. Random primers are used for both first- and second-strand synthesis, so the exact RT-stop positions are lost; the m1A signal is IP enrichment plus loss after demethylation. Sequencing: HiSeq 2500, paired-end 2 × 100.

(The text twin renders the µ prefix as m in several amounts, e.g. "50 mg poly(A)+ RNA" and "283 mM" Fe(II); this is an extraction artefact, and the model carries no amounts from those lines.)

🟢 The chapter §3.7 gives the same route with the kit split into its parts: random hexamers + AMV, NEBNext mRNA Second Strand Synthesis Module, AMPure XP cleanup, end repair and adaptor ligation with the NEBNext Ultra DNA Library Prep Kit, AMPure cleanup, PCR with the same kit, AMPure cleanup, HiSeq 2500 2 × 100. Note 4 states other suppliers' kits may be used. This is a later detailed protocol of the same chemistry, not a conflict with the published E7530 statement.

🟡 Standard vendor chemistry (2026-12-20 rule): the NEBNext loop adaptor with its dU, USER opening, NEBNext Universal PCR Primer and Index Primer, and the TruSeq read sites are drawn inferred from the NEB E7335 component orders. Neither source reports the index member, so the i7 window is a placeholder and the index read is marked unassigned. The GEO sample records add that two artificial 5′ bases added during library construction were trimmed computationally; the model does not assign their origin.

The page now shows the untreated wild-type HEK293T IP library (GSM1906563) from fragmented poly(A)+ RNA through IP, AMV RT, second strand, end prep, adaptor ligation, USER, PCR and paired-end readout, with the demethylated library (GSM1906565) and the 28S AMV comparison as closed views. The SI footer DOI misprint (nbt.2040) is declared as a source discrepancy on the page.
