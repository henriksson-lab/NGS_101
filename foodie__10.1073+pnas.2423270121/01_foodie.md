# FOODIE

[He et al., Genome-wide single-cell and single-molecule footprinting of transcription factors with deaminase](https://doi.org/10.1073/pnas.2423270121), PNAS2024, PMC11670102.

🟢 Published main184–188/282–300 and publishedSI TableS2 actualPDFp6 (printed38) inspected. Mandatory whole-bundle scraper pointers verified against original table. Two originals; automatic preprintv3 was not opened or used. Protein production is upstream of the selected graph. The graph models fresh-cell bulk library preparation; the single-cell adapter component is represented separately, without assigning its identities to the bulk commercial stock.

## Source preparation and chemical meaning

🟢 Start30,000freshK562/GM12878cells, no selected heat-shock/fixation alternative. Source450g5min, coldPBSwash/500g5min4°C. Cold permeabilization10mMTris7.4/10mMNaCl/3mMMg/.1%IGEPAL/.1%Tween/.1%digitonin;550g5min4°C, aspirate supernatant. Tagment with25µl2×TD,1µlVazymeS111,24µlPBS/.1%digitonin,37°C30min800rpm. The2×TDstock is20mMTAPS8.5/10mMMg/20%DMF. Add100µlice-coldRSB,550g5min4°C and retain nuclear pellet. The bulk tagmentation preparation contributes adapters and catalyst. The paper names S111 and leaves the adapter loading history and whole oligo assignments open.

🟢 PreparedDddB is the selected footprinting catalyst. Source uses its prepared enzyme/DRB reaction at37°C10min for fresh bulk material, followed by ZymoDNAclean/concentration. Chemical cytosine-to-uracil conversion and protected/incompletely converted template classes remain distinct from thymine subsequently reported by DNA copying/sequencing. Conversion does not establish perfect protection specificity or quantitative TF occupancy. Fixed-cell and DddA comparison branches are not mixed into the selected route.

🟢 Amplify with source1×Q5Ustock plusBst3.0/.08Uµl and1.25µMNextera forward/reverse primers:65°C5min/80°C12min/98°C2min, then98°C15s/60°C30s/72°C1min. At fivecycles, take an actual aliquot for20cycleqPCR, preserving the remaining reaction. The source generally uses10–12TOTALproductioncycles, not10–12additionalcycles. Co-retained primers, catalysts and nucleotides in the remaining reaction are not fresh additions. The qPCR fraction is QC; exact assay mixture/volume remains unassembled. Select above200bp with ZymoSelect-a-Size. Ordinarybulk libraries use2×150PE; the separate cooperativity library uses2×250PE. Whole bulk primers, index choices and read landing remain unassembled.

## Separate single-cell adapter component

🟢 PublishedTableS2 actualp6/printed38 gives P5universal tail `{{= chem.P5_TAIL }}` plus the canonical{{= len(nextera.ME) }}nt mosaic end; P7Tn5-1 tail `{{= chem.P7_TAIL }}`, barcode `{{= chem.TN5_BC1 }}` ({{= len(chem.TN5_BC1) }}nt), then the same mosaic end. The opposing oligo is source5Phos plus `{{= revcomp(nextera.ME) }}`. Whole source orderings are retained and local antiparallel pairing is computed withScene. Tail and barcode are cytosine-depleted; the canonical mosaic end retains cytosines. No protection mechanism for every cytosine, full integration product or resistance to all deamination is inferred from the label “cytosine-depleted”. Barcode meaning is structured as a first-round cell identifier, not a UMI.

🟢 The high-throughput branch uses96tagwells then a physical pool before deamination and a second sorting/index-PCR round; ten nuclei per second well does not equal one nucleus per well. TableS2 also lists many P5/P7PCR primers and custom sequencing primers. Main300 prints10mM P5/P7primer values and a25µl PCR; these literal descriptions are not silently normalized or transferred into the selected bulk graph. Full high-throughput combinatorial assignments, index layouts and source concentration interpretation remain outside this partial implementation. Bulk and single-cell variants are one method entry, not extra protocol counts.

The private preview also shows the Table S2 P7-Tn5-1 duplex entering
the loading reaction for one high-throughput barcode well. It depicts
that adapter contribution only. The bulk Vazyme adapter and the
high-throughput occupied integration and PCR contacts remain open.

Computed local duplex for the separate single-cell TableS2 component (not the bulk kit):

```
{{scene: chem.single_cell_adapter('p7_1')}}
```

## Limits

🟡 Whole occupied chromatin substrates, adapter integration/end processing, copy/readout geometry, deamination distributions and all unreacted classes remain unassembled. Naked-DNA controls and computational mapping/deduplication do not physically purify the production library. Historical kit documents and predecessor methods are ordinary unread sources; no source-absence audit was accepted. Source comparison/control branches were inspected as boundaries, not inherited recipes.

Chang and Ren’s linked commentary reviews the assay’s genomic-footprinting
interpretation and applications (pp. 1–2 and Fig. 1). The commentary is
context for interpreting reads. It supplies no amendment or procedural
source for the bulk library or sequencing run.
[Published commentary](https://pmc.ncbi.nlm.nih.gov/articles/PMC11804588/)

## Bulk PCR material before and after the qPCR split

The bulk PCR starts from cleaned adapter-bearing DNA. The graph shows the original DNA and preamplified copies as separate classes in the retained aliquot used for the second PCR stage. The paper names Nextera primers for this branch. Their exact bulk sequences and occupied sites remain unresolved, and the custom single-cell oligos belong to a separate branch. [Published Library Amplification Methods](https://doi.org/10.1073/pnas.2423270121)

## TruePrep comparison

The bulk readout uses paired genomic reads and extracts cytosine conversion
calls after alignment. Footprints are regions with lower conversion than
their flanks. Chang and Ren's linked commentary confirms the uracil-to-thymine
readout and discusses the limits of assigning a specific protein from the
footprint alone. It provides no procedural instructions for the bulk library.
The separate Table S2 single-cell adapter remains a reference and does not
supply known sequence to the bulk production steps.
[Defining PNAS article](https://doi.org/10.1073/pnas.2423270121) ·
[Chang and Ren commentary, pp. 1–3](https://pmc.ncbi.nlm.nih.gov/articles/PMC11804588/)

The published “DNA Deamination Activity Assays” Methods direct readers to the TruePrep DNA Library Prep Kit V2 manual for a separate purified-DNA preparation and specify a replacement polymerase mix. The [Vazyme manufacturer manual v6.2](https://cellagentech.com/content/product_files/Vazyme/TD501_TD502_TD503_TruePrep_DNA_Library_Prep_Kit_V2.pdf), “Library Structure” and §2.2, supplies the adapter-facing regions and names the N5/N7 index-primer families. The private bulk diagram adds a conditional view that checks both 3′ footprints on an end-completed TruePrep reference duplex. The actual bulk S111 oligos, primer choices and end-completion state remain open. The TruePrep programme and the custom single-cell oligos do not establish those assignments. No public reads were sampled.

## Ordinary bulk sequencing

The published Library Amplification Methods (PMC11670102 JATS line 294)
specify two 150-base reads for the ordinary bulk library. The 250-base
read pairs are assigned to a separate genome-wide cooperativity library.
The private bulk model records the 150-base paired-end acquisition.
The bulk primer sites and separate index acquisition remain unassigned.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11670102/)

The published bulk “Nuclei preparation” Methods distinguish the initial cell
pellet, the pellet recovered after the cold PBS wash, and the nuclei pellet
recovered after detergent permeabilization. The private bulk graph now shows
these successive fraction boundaries and represents permeabilization as its
own operation. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11670102/)

## Bulk transposase and adapter provenance

The published bulk Methods identify Vazyme S111 as the enzyme source.
A contemporary primary description of S111-01 in NanoStrand-seq
(“Preparation of transposon complex”) adds separately prepared adapters
to that enzyme. This narrows the product-family provenance without
assigning a loading recipe to FOODIE. The bulk schematic now shows the
S111 catalyst and the unresolved adapter contribution entering an
inferred assembled preparation before tagmentation. The study's
ordered adapter strands, loading provider, conditions and PCR contacts
remain open.
[FOODIE Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11670102/) ·
[NanoStrand-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11231365/)

## Size-selection column before sequencing allocation

The published bulk Library amplification Methods specify Select-a-Size
DNA Clean & Concentrator to select above 200 bp.
[Zymo D4080 manual, Single Size Selection, pp. 3–4](https://files.zymoresearch.com/protocols/_d4080_select-a-size_dna_clean_concentrator.pdf)
describes column retention, washing and elution. The conditional kit
view carries the selected bulk library through those operations and
then allocates the eluate for sequencing. Exact recovery, kit revision
and source primer contacts remain open.

## Bulk readout, archived sample and interpretation

The study download index lists K562_fresh_R1.fastq.gz and
K562_fresh_R2.fastq.gz as a fresh K562 bulk pair. It lists the GM12878
fresh, fixed and cooperativity experiments separately. The defining
Methods report paired 150-base acquisition for the ordinary bulk route.
The study index identifies the archived pair and leaves run cycles and
index acquisition unassigned.

The analysis aligns trimmed genomic mates and removes duplicates
before summarizing cytosine conversion. It uses a separate naked-DNA
control to normalize sequence-context effects. A footprint supports
local protection from conversion. Chang and Ren discuss the ambiguity
when different proteins recognize similar DNA motifs. Their commentary
provides interpretation context for this readout.
[Study download index](https://foodie.sunneyxielab.org/downloads) ·
[Published commentary](https://doi.org/10.1073/pnas.2425203122)

Native stock and adapter geometry and the applicable historical
library-method sources remain open. No FASTQ reads were sampled.
