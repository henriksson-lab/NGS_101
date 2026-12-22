# FOODIE

[He et al., Genome-wide single-cell and single-molecule footprinting of transcription factors with deaminase](https://doi.org/10.1073/pnas.2423270121), PNAS2024, PMC11670102.

🟢 Published main184–188/282–300 and publishedSI TableS2 actualPDFp6 (printed38) inspected. Mandatory whole-bundle scraper pointers verified against original table. Two originals; automatic preprintv3 was not opened or used. Protein production is upstream of the selected graph. The graph models fresh-cell bulk library preparation; the single-cell adapter component is represented separately, without assigning its identities to the bulk commercial stock.

## Source preparation and chemical meaning

🟢 Start30,000freshK562/GM12878cells, no selected heat-shock/fixation alternative. Source450g5min, coldPBSwash/500g5min4°C. Cold permeabilization10mMTris7.4/10mMNaCl/3mMMg/.1%IGEPAL/.1%Tween/.1%digitonin;550g5min4°C, aspirate supernatant. Tagment with25µl2×TD,1µlVazymeS111,24µlPBS/.1%digitonin,37°C30min800rpm. The2×TDstock is20mMTAPS8.5/10mMMg/20%DMF. Add100µlice-coldRSB,550g5min4°C and retain nuclear pellet. The bulk tagmentation preparation contributes adapters and catalyst. The paper names S111 and leaves the adapter loading history and whole oligo assignments open.

🟢 PreparedDddB is the selected footprinting catalyst. Source uses its prepared enzyme/DRB reaction at37°C10min for fresh bulk material, followed by ZymoDNAclean/concentration. Chemical cytosine-to-uracil conversion and protected/incompletely converted template classes remain distinct from thymine subsequently reported by DNA copying/sequencing. Conversion does not establish perfect protection specificity or quantitative TF occupancy. Fixed-cell and DddA comparison branches are not mixed into the selected route.

🟢 Amplify with source1×Q5Ustock plusBst3.0/.08Uµl and1.25µMNextera forward/reverse primers:65°C5min/80°C12min/98°C2min, then98°C15s/60°C30s/72°C1min. At fivecycles, take an actual aliquot for20cycleqPCR, preserving the remaining reaction. The source generally uses10–12TOTALproductioncycles, not10–12additionalcycles. Co-retained primers, catalysts and nucleotides in the remaining reaction are not fresh additions. The qPCR fraction is QC; exact assay mixture/volume remains unassembled. Select above200bp with ZymoSelect-a-Size. Ordinarybulk libraries use2×150PE; the separate cooperativity library uses2×250PE. 🟡 The bulk primers are drawn as inferred Nextera N5/N7 index primers (see "Bulk route as inferred Nextera chemistry" below); index members are not reported.

## Separate single-cell adapter component

🟢 PublishedTableS2 actualp6/printed38 gives P5universal tail `{{= chem.P5_TAIL }}` plus the canonical{{= len(nextera.ME) }}nt mosaic end; P7Tn5-1 tail `{{= chem.P7_TAIL }}`, barcode `{{= chem.TN5_BC1 }}` ({{= len(chem.TN5_BC1) }}nt), then the same mosaic end. The opposing oligo is source5Phos plus `{{= revcomp(nextera.ME) }}`. Whole source orderings are retained and local antiparallel pairing is computed withScene. Tail and barcode are cytosine-depleted; the canonical mosaic end retains cytosines. No protection mechanism for every cytosine, full integration product or resistance to all deamination is inferred from the label “cytosine-depleted”. Barcode meaning is structured as a first-round cell identifier, not a UMI.

🟢 The high-throughput branch uses96tagwells then a physical pool before deamination and a second sorting/index-PCR round; ten nuclei per second well does not equal one nucleus per well. TableS2 also lists many P5/P7PCR primers and custom sequencing primers. Main300 prints10mM P5/P7primer values and a25µl PCR; these literal descriptions are not silently normalized or transferred into the selected bulk graph. 🟢 The high-throughput route is now modelled from Table S2 (see "High-throughput single-cell route" below). The printed 10 mM primer value is recorded as a published discrepancy. Bulk and single-cell variants are one method entry, not extra protocol counts.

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


## Drawing round 2026-12-22: both routes modelled

### Bulk route as inferred Nextera chemistry

🟡 The bulk Methods (JATS line 294) name "Nextera PCR primers (forward and reverse)" and
Vazyme S111 Tn5 (line 292); they do not print the adapters loaded on S111. Nextera N5/N7
index primers prime from the S5 (`{{= nextera.S5 }}`) and S7 (`{{= nextera.S7 }}`) arms,
so the loaded adapters must carry those arms on the 19-nt mosaic end. The page draws the
transferred S5/S7 adapters, the canonical Tn5 gapped product, Bst 3.0 gap filling, and
the N5/N7 index primers (P5/P7, 8-nt indexes as placeholders) as inferred standard
Nextera chemistry under the 2026-12-20 standard-vendor-chemistry rule; TruePrep V2
(Library Structure, §2.2) is the Vazyme Nextera-compatible reference. Reads 1 and 2 use
the standard Nextera sequencing primers (inferred). Whether DddB converts cytosines
inside the mosaic-end duplex (which may still be Tn5-bound during deamination) is not
assigned: adapter bases are drawn as ordered. The low-throughput single-cell variant
(sorted single nuclei, barcoded PCR primers, 22 cycles; line 298) follows the bulk
chemistry with unprinted barcoded primers and is not drawn separately.

### High-throughput single-cell route

🟢 SI Appendix Table S2 (printed p. 38–46) prints every oligo of this route:

- Tn5 adapters: P5-universal-Tn5 `{{= chem.P5_TAIL + nextera.ME }}`; 96 P7-Tn5-n
  `{{= chem.P7_TAIL }}` + 11-nt barcode + ME (n = 1: `{{= chem.TN5_BC1 }}`);
  Tn5-EDS-revcompl `/5Phos/{{= nextera.ME_RC }}`.
- P5-PCR primers: P5 + 10-nt index + P5 handle (first row `{{= chem.SC_P5_PCR_1 }}`).
- P7-PCR primers: P7 + 10-nt index + `{{= chem.P7_SPACER }}` + P7 handle (first row
  `{{= chem.SC_P7_PCR_1 }}`).
- Custom sequencing primers: Read1 `{{= chem.SC_READ1 }}`, Read2 `{{= chem.SC_READ2 }}`,
  Index1 `{{= chem.SC_INDEX1 }}`, Index2 `{{= chem.SC_INDEX2 }}`.

Route (main line 300): Tn5 assembled with the 96 barcoded adapters (0.35 µM monomer),
6,000 nuclei tagmented per well 30 min 37 °C, 2.2 µL 0.25 M EDTA, wells pooled, DddB
deamination as for bulk, DAPI, ten nuclei sorted per well into 2 µL lysis buffer
containing the P5 and P7 primers, 65 °C 15 min lysis, 23 µL Phanta UC PCR mix,
72 °C 3 min (gap fill), 98 °C 30 s, 17 cycles; plate wells pooled, 1× AMPure twice,
NovaSeq 6000 with the custom primers. Read 2 reads the Tn5 well barcode and mosaic end
before genomic DNA; i7 and i5 identify the sorting well. Read cycle numbers are not
reported. The handles and Tn5 barcodes contain no C; the P7 spacer (added by PCR after
deamination) and the mosaic end do.

### Published discrepancy

The single-cell lysis buffer is printed with "10 mM P5-primer, and 10 mM P7-primer"
(line 300), about 10,000 times the bulk working primer concentration of 1.25 µM (line
294). The model names the primers without a concentration; the intended value is
probably µM but is not stated elsewhere.
