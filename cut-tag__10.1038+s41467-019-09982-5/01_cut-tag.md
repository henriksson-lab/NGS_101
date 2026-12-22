# CUT&Tag: original 2019 bulk method

CUT&Tag recruits adapter-loaded Protein A–Tn5 to chromatin through antibodies, coupling target-proximal cleavage with adapter transfer. This page represents the original **bulk** method. Its universal-i5/barcoded-i7 PCR differs from the paper's separate single-cell method with 72 i5 and 72 i7 indices.

## Sources and version boundaries

- 🟢 [Kaya-Okur et al., Nature Communications (2019)](https://doi.org/10.1038/s41467-019-09982-5), Methods: transposome preparation, bulk CUT&Tag and sequencing. The original article specifies NEBNext HiFi PCR and AMPure DNA extraction before PCR.
- 🟢 Cited [Picelli et al., Genome Research (2014)](https://doi.org/10.1101/gr.177881.114), Methods, “Transposome assembly in solution”: the complete three loaded oligos below. Its supplemental inventory and reaction-condition table describe Picelli's own variants; those conditions are not CUT&Tag selections.
- 🟢 Historical author protocol [wnufdew, Version 1](https://doi.org/10.17504/protocols.io.wnufdew), March 6, 2019, integer ID 18868. The article links this version. Its PCR footnote permits Nextera primers **or** indexed primers from Buenrostro2015.
- 🟢 [z6hf9b6, Version 2](https://doi.org/10.17504/protocols.io.z6hf9b6), April 21, 2019, ID 22441, is a separate revision. The current default export is Version 3, February 25, 2020, bcuhiwt6, ID 33385. A redirect to that export does not make it the original cited method.
- 🟢 [Buenrostro et al., Nature (2015)](https://doi.org/10.1038/nature14590), original MOESM36 workbook: 92 indexed i5 and 96 indexed i7 PCR oligos. The two leading NoMX rows are short C1 PCR arms, not complete P5/P7 library primers.

## Exact loaded adapter pool

Picelli's source strands are written 5′→3′ with modifications retained:

ME-A: `{{= cut_tag.ME_A }}`

ME-B: `{{= cut_tag.ME_B }}`

ME reverse: `/5Phos/{{= cut_tag.ME_REVERSE }}`

Each long strand anneals through its mosaic end to the same phosphorylated reverse strand. The source specifies an equimolar preannealed A/B pool. That alone does not establish the adapter pairing of every loaded dimer or the frequency of each resulting fragment class.

## Molecular path and represented uncertainty

The graph declares antibodies, the source adapter pool and pA–Tn5 locally. Washing precedes magnesium activation. It then represents a conditional A/B fragment and explicitly shows inferred A/A and B/B possibilities. Their physical fates remain unresolved; the model does not turn the absence of two different handles into an absolute claim that single-primer amplification is impossible.

The published bulk route extracts DNA before gap filling and PCR. In the article's bulk Methods, 21 µL DNA, 2 µL of universal i5 plus uniquely barcoded i7 primer and 25 µL NEBNext HiFi 2× master mix are cycled 72 °C 5 min (gap filling), 98 °C 30 s, 14 cycles of 98 °C 10 s / 63 °C 30 s, then 72 °C 1 min; the PCR product is cleaned with 1.1× AMPure XP, two 80% ethanol washes and 30 µL Tris elution. The graph represents that post-PCR clean-up and its discarded supernatant; which molecules it removes is not characterized. **The published article and cited Version 1 describe different extraction routes:** the article's bulk Methods use AMPure; Version 1's DNA-extraction section uses phenol/chloroform and ethanol precipitation. The page follows the article. These are documented source/version differences; the sources do not establish which route every individual experiment used.

The depicted library uses the cited Buenrostro primer family as a
conditional example. One i5 member is shared across the bulk sample
pool, and the i7 member changes with the sample. The study-selected
primer members and stock orders remain unassigned. The article reports
paired-end Illumina sequencing and gives 25 × 25 bases as a pooling
example.

The article also discusses pA–Tn5-associated *E. coli* DNA used for calibration. That source branch is outside the current molecular graph; no mechanism or fate for that carryover is inferred here.

## Source audit still in progress

Accessible Picelli originals have replaced the earlier retrieval gap. Historical protocols.io versions have been recovered separately. The review retains the precise scopes of both readers and pending linked-source checks. Unassigned primer choices and sample mapping are model questions, not accepted claims that publication-wide information is absent.

## PCR adds the two terminal arms

The March 2019 [bench-top protocol v1](https://doi.org/10.17504/protocols.io.wnufdew)
lists a universal i5 and 16 distinct i7 barcodes. Step 40 permits Nextera
or the primers from the [Buenrostro workbook](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature14590/MediaObjects/41586_2015_BFnature14590_MOESM36_ESM.xlsx).
The workbook's full `v2_Ad1` and `v2_Ad2` orders support these
conditional 5′→3′ families:

- Shared i5 member: P5 `AATGATACGGCGACCACCGAGATCTACAC` + one fixed eight-base
  window + `TCGTCGGCAGCGTCAGATGTGTAT`.
- Sample-specific i7 member: P7 `CAAGCAGAAGACGGCATACGAGAT` + an eight-base
  sample index + `GTCTCGTGGGCTCGGAGATGTG`.

The 3′ parts of these primers pair to the gap-filled fragment. The i5
primer anchors to the strand opposite the A handle, and the i7 primer
anchors to the strand opposite the B handle. The first copies introduce
one outer arm each. Reciprocal copies make the P5/P7-ended duplex that
passes through post-PCR AMPure cleanup into the pool.

The compatible Read 1 and Read 2 footprints span the full A and B
adapters and terminate at their genomic junctions. The reads start on
opposite sides of the insert. The study's exact loaded sequencing
oligos, bulk index mask and sample-to-index assignments remain open.

## Physical transposition product and gap filling

The original bulk Methods describe extraction of tagmented fragments and
gap filling at 72 °C before denaturation. Picelli et al. describe the
nine-base stagger of Tn5 transfer and provide the loaded ME-A and ME-B
orders. The selected A/B view now shows the two transferred strands and
the nine-base region opposite each gap. It carries that same end class
through extraction. Genomic sequence, gap-fill efficiency, and the
occupancy of non-transferred mosaic-end strands remain open.

Both PCR primers and the master mix are already present during the
initial gap-fill incubation in the published bulk protocol. The
amplification step uses that same reaction. The diagram shows the contacts
of the source-allowed Buenrostro family on the filled template.

### Bulk recovery and the single-cell route

The [defining Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6488672/) place the EDTA, SDS and Proteinase K treatment before AMPure recovery in the bulk route. The diagram shows that recovery as a separate step. In the single-cell route, the authors use an EDTA/DAPI stop before ICELL8 dispensing. Selected wells receive combinations from 72 i5 and 72 i7 indices, undergo on-chip PCR, and are collected and purified in a pool before a 25 × 8 × 8 × 25 run. Reference 33 is the Buenrostro workbook listed above. Its index orders identify available families, and the study-specific well assignments remain unassigned in this model.

### Cell capture and antibody handoff

The bench-top Methods put washed cells onto activated ConA beads before the primary incubation in digitonin and EDTA. The diagram now carries the retained cells through the primary and secondary incubations and shows the separate removed liquid fractions before pA–Tn5 recruitment. Prepared ConA beads remain an input. Their upstream activation is delegated to the cited CUT&RUN procedure. These steps depict the bench-top route. The published 96-well route uses a different capture order. [Published CUT&Tag Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6488672/)

🟢 Bulk Methods report Agilent 4200 TapeStation sizing of the cleaned libraries before mixing barcoded libraries for paired-end Illumina sequencing. The bulk QC allocation volume and exact study run geometry remain open. The 25 × 8 × 8 × 25 read plan belongs to the separate single-cell Methods.

The bulk CUT&Tag model follows the TapeStation aliquot through the actual size-distribution measurement. The retained library bypasses this analytical branch. The article leaves aliquot volume and study-specific pooling amounts open. [Kaya-Okur et al., DNA sequencing and data processing](https://pmc.ncbi.nlm.nih.gov/articles/PMC6488672/)

### Matched bulk CUT&Tag read layout

The original GSE124557 author metadata links the bulk K562 H3K27me3
sample GSM3536511 to SRX5193373 and identifies HiSeq 2500 sequencing.
For SRR8383504 the ENA run descriptor gives a nominal 100-base spot with
mate starts at bases 1 and 26. The SRA experiment record instead reports
5,113,735 populated reads per mate, with a mean of 25 bases and standard
deviation zero for each. The corresponding ENA total of 255,686,750
deposited bases over 5,113,735 spots agrees with these two 25-base
deposited spans. This describes the archived bulk example. It does not
assign a physical instrument cycle mask, acquired indexes or native
sequencing primers. No read sequences were sampled.

[GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124557)
· [ENA run descriptor](https://www.ebi.ac.uk/ena/browser/api/xml/SRR8383504)
· [SRA experiment with per-read statistics](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX5193373&rettype=full&retmode=xml)

### 2026-12-20 visible-text round

🟢 Published Methods (PMC6488672, library amplification): "2 µL of a universal i5 and a uniquely barcoded i7 primer33, using a different barcode for each sample", with 25 µL NEBNext HiFi 2× PCR Master Mix. The cited Buenrostro 2015 workbook (MOESM36) prints the v2_Ad1 (i5) and v2_Ad2 (i7) families in full; the article does not name which v2_Ad1 member served as the universal i5 or which v2_Ad2 barcode each sample received, so the index windows stay as eight-N family variables with the fixed P5/P7 and annealing arms drawn as printed. Visible labels now state this precisely; the master-mix volume moved to a condition input on the gap-fill/PCR mixing step. The GEO series GSE124557 sample records do not list per-sample barcodes.
