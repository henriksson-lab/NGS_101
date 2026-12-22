# Bind-n-Seq: high-throughput analysis of in vitro protein–DNA interactions using massively parallel sequencing

DefiningDOI: 10.1093/nar/gkp802. Capped source-local pass;no finished public schematic or acceptedabsence.

Sources actually inspected/accesschecked:

- https://pmc-oa-opendata.s3.amazonaws.com/PMC2794170.1/PMC2794170.1.xml — `nar_gkp802_PMC2794170.xml.txt`: Published main Methods25–59,Results63–77 and originalFigure1PDFp3 rendered;proteinpreparation scope,93mer design,resin/gel/QC/GAI-II operations
- https://pmc-oa-opendata.s3.amazonaws.com/PMC2794170.1/gkp802_1.pdf — `nar_gkp802_supp_gkp802_1.pdf.txt`: Published SI TablesS1A/B barcode inventories/condition table scope;other figures not systematically read
- Unavailable: https://pmc-oa-opendata.s3.amazonaws.com/PMC2794170.1/gkp802_index.html — supplementary file (PMC Cloud); no article content (442 characters of text)
- Unavailable: https://pmc.ncbi.nlm.nih.gov/articles/instance/2794170/bin/gkp802_index.html — PMC supplementary file; host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after host cool-down after reCAPTCHA challenge page (5.7 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (5.7 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested) (6.0 h left; not requested)

🟢 Published original: PMC2794170 Methods and Figure1 distinguish DNA target synthesis, protein binding, physical enrichment, normalization and sequencing. The synthetic93mer contains a2ntAA leader,3nt condition barcode,N21 binding region and Illumina primer flanks. Whole primer/flank bodies remain unassembled;no modern canonical library is substituted. N21 is the assayed binding substrate,**not a UMI**. The barcode identifies an experimental condition,not individual molecules. Figure1 originalPDFp3 was rendered and inspected;it is a design diagram,not a base-by-base primer table.

🟢 Source templates become double-stranded by primer extension (25µL:0.88µM template,88µM reverse primer,TaqProComplete;95°C2min/63°C1min/72°C4min). Protein and target then equilibrate2h23°C in the stated herringDNA/Zn/DTT/BSA/KCl environment. New DNA copies and original template/primer/reagent classes are retained;protein binding is noncovalent and no affinity or perfect occupancy is predicted.

🟢 Baseline amylose route:50µL prewashed packed amylose resin captures source MBP-fusion protein/DNA30min23°C;three10min washes →50µL10mM maltose10min →resin pelleting/supernatant transfer →repeat pelleting/transfer. Maltose releases MBP-associated complexes from amylose;the eluate is not silently assigned naked DNA or perfect removal of resin/protein.

🟢 Separate gel route:5%TBEpolyacrylamide120V30min with independentFAMcontrol complex marker →excise protein–DNA band →overnight23°C400µL ammoniumacetate/Mgacetate/0.1%SDS elution →transfer liquid →ethanol precipitation−80°C20min →pellet/wash/dry/resuspend50µL. The FAM marker is not a label on every library molecule. Unbound gel fractions are outside this baseline enrichment;no matched unbound Spec-seq library is invented.

🟢 Main calls its **real-time quantitative DNA PCR** “RT-PCR”;this is not RNA reverse transcription. A1µL diagnostic aliquot receives Pr4-f/Pr3-r/SYBR and the source40-cycle/melt/standard-curve program. The diagnostic tube remains aQC branch. The production remainder feeds a separately explicit normalization/amplification interface,whose exact production cycles/workup remain unassembled. Approximate equal-concentration experiment outputs are pooled for IlluminaGenomeAnalyzerGAI(run1) orGAII(run2),version1sequencing reagents. Exact cycle counts and primer landing remain unreviewed.

🟢 The optional extra-selection run uses a distinct source PCR/enrichment round;it is not made compulsory in baseline graph. Likewise longwash andsalt/protein conditions are source variants,not additional protocol entries. PublishedSI provides3ntbarcode families;local source-exampleAAC is not assigned a new sample or universal condition.

🟡 The local `SourceTarget.encoded_region()` describes only known internal windows,not a full93mer strand. Its barcode role is structured and exact primer chemistry remains unknown/unreviewed in construction. No source absence accepted. Family/name similarity does not establish recipe inheritance from RNA Bind-n-Seq,Spec-seq or modernSELEX.

Deferred actual source targets/questions:

- Full93mer/Pr4-f/Pr3-r primer sequences and exact geometry;Figure1 rendered original inspected as design diagram,not oligo table
- Exact source production amplification/normalization workup and run-specific readcycles/primer landing;analytical real-timePCR not silently substituted
- Source optional longwash,extra selection round/gelconditions,protein manufacturing predecessors and other supplementary figure scopes deferred

Mandatory standard source retrieval/primer scraper ran;hits are pointers,not evidence,andonly stated original scopes support the model. No two-pass absenceaudit performed.

## Bounded publication review, 30 October 2026

Published main Methods25–59 was re-read in the closed one-original pass, with mandatory bundle oligo scraping repeated. Binding/amylose capture are now typed noncovalent binding operations. Physical maltose release, gel handling/elution and pooling no longer declare generic molecule-changing chemistry. Actual TaqProComplete primer-extension supply and SYBR/primer analytical-PCR supply are explicit material contributions; inner stock/primer/template geometry remains unassembled, not inferred from a contemporary kit. Maltose is a molecular contribution rather than a condition-only label.

Source “RT-PCR” is real-time DNA PCR, not RNA reverse transcription. The source1µl diagnostic aliquot remains QC; its tube is not reused as the production library. The separate production-normalization interface remains explicitly unassembled, with no optional extra-selection PCR cycle count substituted into baseline production. A curator-written literal source inventory replaces graph-node enumeration, without claiming full93mer, Pr4-f/Pr3-r or acquired primer/read geometry.

The original required `unassembled` item is retained and uncovered. The current single-input pool representation and untyped final DNA/library boundary still need source-qualified collection/stock/product assembly; those are model obligations rather than evidence that the article omitted a recipe. Actual3nt condition barcodes and N21 binding targets are not UMIs. No source or molecular requirement is excluded, narrowed or covered by an opaque product, and no missing-information claim is accepted.

The analytical aliquot enters a dedicated real-time DNA PCR with the
source-named primer pair and SYBR master mix. Its output stays in QC.
The retained production preparation continues separately through the
unresolved production amplification and normalization step. The final
pool has a separate input for DNA from the other barcoded experiments.
Exact primer pairing and production cycling remain open.

## Binding substrate after extension

The published *Preparation of the Bind-n-Seq DNA substrate* Methods
describe one reverse-primer extension on the synthetic 93-mer.
The model shows the paired AA leader, three-base condition barcode
and 21-base randomized binding region in the product that enters
protein binding. Complete flanks, the reverse-primer order, and the
later production normalization and read geometry remain open.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC2794170/)

## Normalized pool into sequencing

The original Sequencing and Experimental design sections identify the
combined normalized outputs as the sequencing pool. The graph now types
both the normalized DNA and pooled output as library material and carries
a representative leader, condition barcode and binding region into the
sequencing endpoint. The original specifies GA I and GA II runs with
version 1 reagents. The 93-mer flanks, production-PCR conditions and
native sequencing primer contacts remain unresolved. The 2012
polyamide application specifies a separate normalization and amplification
procedure and was not used to fill the original protocol's gaps.
[Defining article](https://pmc.ncbi.nlm.nih.gov/articles/PMC2794170/)
[2012 polyamide application, Experimental Section](https://pmc.ncbi.nlm.nih.gov/articles/PMC3483022/)

### Resin eluate and original readout materials

The resin enrichment Methods specify two successive pelleting and
transfer operations after maltose elution. The liquid from the first
operation is now the physical input to the second. Both resin pellets
are separate from the retained supernatant that supplies the qPCR aliquot
and production normalization.

The Bioinformatics section gives the author's original BnS download page
as the source of the read-parsing script and raw output. The cited host
did not return the archive in this pass. No reads were sampled. The
study's complete 93-mer flanks, Pr4-f and Pr3-r orders, and run length
remain open.
[Published article, Resin-based enrichment and Bioinformatics](https://pmc.ncbi.nlm.nih.gov/articles/PMC2794170/) ·
[Original lab archive locator](http://korflab.ucdavis.edu/BnS)

### Published sequencing interval

Results, Experimental design and Figure 1 identify the 5′ AA leader and
condition barcode as read filters and Primer B as a separate filter on the
3′ side of the variable region. The Discussion reports a 35-base sequenced
region. The private readout records those boundaries and preserves the
distinction between the reported interval and independent cycle counts for
the GA I and GA II runs. It assigns neither the remaining bases nor a
complete primer from the interval length. The original lab's linked
read-parsing script was not recovered from its HTTPS locator in this pass.
No sequencing reads were sampled.
[Defining article](https://pmc.ncbi.nlm.nih.gov/articles/PMC2794170/)

Figure 1 and the Binding reactions Methods define the input as a
single-stranded 93-mer and its extension product as a duplex.
The private schematic shows the same AA leader, published example
condition barcode and randomized interval before and after extension.
The paired interval remains visible through the physical workup.
The Primer A and B orders and their individual lengths remain open.

## Reading the selected ATG example

The published Figure 1 and Results place the AA quality-check leader
before the three-base assigned condition barcode and the 21 randomized
motif positions. The read checks also use downstream primer-binding
region B. The figure on the preview shows the verified order and leaves the
B bases and read endpoint open. The 35-base region described in the
Discussion does not establish run-specific cycle masks or occupied
sequencing-primer sites.

The selected template strand is copied into the duplex that enters the
assay. The first-copy graph also retains possible unextended starting
strands as an independent unresolved outcome. The paper's legacy
Korf Lab data and pipeline URL was undeliverable through the checked browser
route. [Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC2794170/)

## Wave-4 triage (2026-12-21)

The two PMC "gkp802_index.html" entries are wrappers of the single
supplementary PDF (`gkp802_1.pdf`), which is read; they are recorded as not
relevant. No flank or primer bases appear anywhere in the bundle (scraper:
one non-oligo hit). 🟡 The 93-nt design fits the legacy Illumina single-read
genomic layout exactly: a 33-nt sequencing-primer site
(`ACACTCTTTCCCTACACGACGCTCTTCCGATCT`), AA, the 3-nt barcode, N21 and the 34-nt
complement of genomic PCR primer 2.1 (33 + 2 + 3 + 21 + 34 = 93), and the
Methods call Pr4-f/Pr3-r "Illumina primers". That is an inference only. The
author archive that would confirm the constant regions
(http://korflab.ucdavis.edu/BnS) did not respond, the Internet Archive was
offline, and the later KorfLab/Mermade repository has no constant sequences.
The page stays disabled.
