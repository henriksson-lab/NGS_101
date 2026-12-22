# GRO-seq — research notes

Core, Waterfall and Lis, *Science* (2008),
[10.1126/science.1162228](https://doi.org/10.1126/science.1162228).

## Originals read

- 🟢 Original article, PMC2833333, particularly main text lines 28–32: BrUTP run-on,
  triple antibody selection and two biological replicates sequenced as 33-base reads.
- 🟢 The **original 2008 Supporting Online Material has been recovered** from a public
  mirror of the original PDF. Its cover names the defining title, authors, publication
  date, DOI and Science DC1 URL. Source file: `594009_9144e1ea58ad4573871ec024827290f3.pdf`.
- 🟢 Original SOM overview pp.9–10, Methods pp.17–19 (text 629–714), read processing
  (715–746), Figure S1 caption and original full figure on PDF p.27, and S15/S16 captions.
- 🟢 Later detailed protocol PMC5880289: actual oligo list and poly(A)-priming/circularization
  method were read as a **different implementation**. Its NTI223/200/201/202 oligos are
  not assigned to the original 2008 library.

2026-10-17 bounded re-reading (round 2026-10-17-breadth-first-11): SOM overview lines
381–410 and Methods lines 629–714 re-read against the local graph; article JATS lines
28–32 re-checked for the read layout; the scraper over the whole bundle returned four
hits, all in the later PMC5880289 implementation (NTI223/200/201/202) and none in the
2008 originals. This scraper result is an aid to source review.

Mandatory oligo scraping preceded source reading. The original supplement's former
“unavailable” record describes a gated PMC route, not the availability of every original
copy. That history is retained in the source ledger; it no longer blocks reading this SOM.

## Original 2008 reaction order

1. 🟢 Isolate IMR90 nuclei by cold swelling, Igepal lysis and washing.
2. 🟢 Already-engaged polymerases extend nascent RNA with ATP, GTP, BrUTP and limiting
   CTP in Sarkosyl-containing buffer. The original includes α-32P-CTP as a purification
   tracer. BrU and the tracer are chemical labels, not molecular identifiers.
3. 🟢 DNase I digestion is followed by SDS/proteinase K treatment, acid phenol/chloroform
   extraction and ethanol precipitation of RNA.
4. 🟢 Base-hydrolyse RNA, neutralize it, pass it twice through P-30 columns, then perform
   a **second DNase I digestion** and EDTA stop.
5. 🟢 First anti-deoxyBrU capture: binding/washes, collection of four eluates, extraction
   and precipitation recover the BrU-containing RNA fraction.
6. 🟢 End repair is sequential: TAP removes remaining caps; low-pH PNK removes the
   hydrolysis-derived 3′ phosphate; raised-pH PNK with ATP adds 5′ phosphate. Extract
   and precipitate the repaired RNA.
7. 🟢 Ligate the **5′ adapter first**, using T4 RNA ligase-1 and PEG, then perform the
   second antibody capture/elution/extraction.
8. 🟢 Ligate the **3′ adapter second**, then perform the third antibody capture/recovery.
9. 🟢 SuperScript III reverse transcription uses the historical kit RT primer in two
   separate 10-µL reactions. RNase cocktail plus RNase H then digest RNA before PCR.
10. 🟢 Phusion amplification uses 15 cycles and the Illumina-specified PCR primers.
    Native 8% TBE PAGE selects cDNA greater than 90 nucleotides; elution, extraction
    and precipitation recover the sequencing library (SOM Methods lines 703–709).

🟢 SOM overview lines 403–410: the finished library averages **about 100 bases**
(“~190 base – 90 base adapters”), each of the two libraries had a pre-amplification
complexity of 1 × 10⁹ molecules estimated by re-amplifying a known aliquot, and 50
molecules were conventionally cloned and sequenced as quality control before the
Illumina 1G Genome Analyzer run. The source estimates a combined adapter contribution of about 90 bases.
This approximate size measurement does not locate the difference from the
70- and 73-base kit products described below.

🟢 SOM Methods lines 654–657: the run-on reaction buffer supplies 500 µM ATP, GTP and
BrUTP with 2 µM CTP plus 0.33 µM α-32P-CTP, mixed with an equal volume of nuclei and run
5 min at 30 °C. The overview's “CTP is adjusted to 1 µM” (line 387) is the same value
after the equal-volume mix, not a conflicting figure.

The local graph owns this route and all three captures. Removed binding/wash, extraction,
column and size-selection fractions are represented separately. Digestion products are
not automatically called discarded material at the enzyme step. The repeat capture helper
implements only this protocol's own repeated source recipe.

## Historical adapter boundary

The SOM names the Illumina Small RNA Isolation Kit and reports 5′ ligation
followed by 3′ ligation (Methods pp. 18–19, Figure S1). The original study
deposit, GSE13518 sample records GSM340901 and GSM340902, independently
describes the same order and the standard Illumina adapters. This check
used deposit metadata.

The 2007 [Illumina guide 11251913 Rev. A](https://www.umassmed.edu/contentassets/7fa7f68e898e48bea56b6d58d839db50/11251913_smallrna_sample_prep.pdf)
identifies SRA adapter stocks 1000595 and 1000596 (pp. 4–5) and likewise
specifies 5′ ligation before 3′ ligation (pp. 9–12). An
[independent 2008-era experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC3680220/)
prints the RNA 5′ adapter body in “Illumina miRNA sequencing,” with the
same ligation order, SRA RT primer, GX1/GX2 PCR primers, and Genome Analyzer
readout. The report dates its library sequencing to May and December 2008.

🟡 This combination supports the 5′ adapter sequence
{{= chem.ADAPTER_5_RNA.top }}
as an inferred study assignment. The schematic carries it through first
ligation, the recaptured RNA and the derived cDNA. At the second ligation,
the recaptured RNA retains its repaired 3′ hydroxyl and the historical 3′
adapter stock is shown separately. Its exact sequence and modifications
remain open. No public reads were sampled.

The Science SOM reports Phusion amplification of the IMR90 cDNA
after RNA digestion. Illumina 11251913 Rev. A lists GX1 and GX2
for this kit family, and the 2008-era miRNA study prints their orders.
In the conditional Small RNA v1 reference, the 21-base GX2 footprint
pairs with the first-strand copy of the 5′ RNA adapter. GX1 and the RT
primer have the same order. GX1 binds the GX2 daughter. The candidate
RT primer leaves the final 3′ adapter U and inverted dT outside the copy.

| Stock shared by Small RNA v1 and v1.5 | Order, 5′ to 3′ |
|---|---|
| RT primer and GX1 | `CAAGCAGAAGACGGCATACGA` |
| GX2 | `AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA` |
| Sequencing primer | `CGACAGGTTCAGAGTTCTACAGTCCGACGATC` |

The conditional v1 PCR product contains **70 adapter-derived bases**. GX2
supplies 44 bases, including 21 bases shared with the 5′ RNA adapter.
Copying adds the remaining five bases of the 5′ adapter and the 21-base
RT-primer interval. In v1.5 the preadenylated DNA 3′ adaptor contributes
three more bases, ATC, between the RNA-derived insert and the shared
RT-primer interval. The calculated v1.5 product has **73 adapter-derived
bases**. Both reactions produce the same PCR termini and the same Read 1
entry immediately before the 5′ end of the RNA-derived insert.
[Illumina v1 and v1.5 oligo orders](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)

🟡 The open PCR and readout show the shared terminal sequences as inferred
for the original library. The source names the historical Illumina Small
RNA kit for both adapters and RT, uses Illumina-specified PCR primers and
sequences from the RNA fragment's 5′ end. Those observations support the
shared kit-family model. The reported **about 90 adapter-derived bases**
exceeds both calculated kit totals. The diagram draws the
v1 junction (inferred, see below); the v1.5 model is shown separately.

The inventors’ published patent repeats the native Methods in paragraphs
[0240]–[0247] and the approximate size estimate in [0222]. Figure 1
confirms the RNA 5′ read entry. The 2009 Illumina product catalogue lists
the same SRA adapters, RT primer and GX1/GX2 in the full and oligo-only
packages. The source description does not specify a catalogue code.
[Published patent US20100062946A1](https://patents.google.com/patent/US20100062946A1/en) ·
[Illumina 2009 catalogue, PDF pp. 11–12](https://www.illumina.com/content/dam/illumina-marketing/documents/products/guides/2009_product_guide_gene_expression_analysis.pdf)

The later PMC5880289 method uses poly(A) tailing, oligo(dT)-containing NTI223, circularization
and abasic-spacer cleavage. Those operations and oligos are not a reconstruction of the
2008 ligation route. The earlier repository's generic “RNA adapter → RT → PCR” graph and
44-base insert/eight-base “UMI” label were modelling shortcuts; their removal is a repository
correction, not a publication error.

## Sequencing and computation

🟢 The original Illumina 1G experiment produced **33-base reads** from the 5′ end of
fragmented BrU-containing RNA. The read 5′ coordinate was used for polymerase-position
analysis. The displayed Read 1 landing sequence is inferred from the historical
kit family and is shared by its v1 and v1.5 protocols.

🟢 Iterative computational trimming from the read 3′ end down to a minimum of 29 bases
increased unique alignments. rRNA alignments were removed computationally. These are
post-sequencing analysis operations and do not physically trim or discard library molecules.

## Remaining original-source scope

The source checklist remains in progress. Strobl and Eick (1992,
SOM reference 39) was reviewed separately for the nuclei-isolation
context. Core specifies the two PNK treatments in the SOM End Repair
Methods and cites Cameron and Uhlenbeck (1977, reference 21) for the
3′-phosphatase activity. The original biochemical paper remains
subscription-gated. Exact historical kit revision and component
applicability remain open. ENA SRP000629 lists five 33-base single-end
Genome Analyzer runs across SRX003135 and SRX003136. No reads were sampled.
[Cameron and Uhlenbeck publisher PDF](https://pubs.acs.org/doi/pdf/10.1021/bi00642a027)

[Illumina’s Small RNA v1 and v1.5 component reference](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)
independently lists the same 5′ RNA adapter body used in the model.
It lists a different 3′ adapter for each kit revision, so the common
5′ sequence leaves the study-specific 3′ stock unassigned.

The period 5′-first workflow supports a conditional Small RNA v1
reference for the second ligation. Illumina's component table specifies
`5′-P-{{= chem.V1_ADAPTER_3.top }}-idT-3′`, matching the RNA body and
block printed in the independent 2008-era implementation. The diagram
shows the recaptured RNA's repaired 3′ hydroxyl, the candidate adapter's
5′ phosphate, and the sealed local product with its distal inverted dT.
🟡 Since 2026-12-20 this Small RNA v1 adapter is drawn in the main route
rather than only as a reference. The SOM (Adapter ligations, text lines
691–695) adds "either the 5′- or 3′- adapter oligo (Small RNA Isolation Kit,
Illumina)" with T4 RNA ligase 1 in both reactions, 5′ adapter first. That
matches the 2007 v1 guide 11251913 Rev. A (pp. 9–12). It does not match the
preadenylated DNA 3′ adapter of v1.5. In v1 the RT primer/GX1 site covers
the first 21 adapter bases, so the cDNA and final library have no
adapter-derived bases between the insert and the GX1-derived end. The v1.5
alternative (ATC at that junction) stays in the closed comparison. The
study does not name its kit revision, so the 3′ adapter, the junction and
the PCR geometry are marked inferred.

The second ligation now marks the recaptured RNA’s repaired 3′ hydroxyl
and the Illumina adapter’s 5′ ligating terminus. The defining Supporting
Online Material (p. 18, “End Repair” and “Adapter ligations”) uses T4 RNA
ligase 1 for both attachments and an anti-BrU recapture after each.
The period guide identifies the 3′ adapter class. The exact study
stock and terminal modifications remain open, with the Small RNA v1
sequence shown only as a conditional reference.

The original Supporting Online Material, Base hydrolysis of RNA
(text lines 667–673), neutralizes the NaOH reaction with Tris-Cl before
P-30 recovery, then stops the second DNase I digestion with EDTA before
BrU capture. The schematic now shows the two stops separately from the
preceding molecular transformations. RNA end classes carry through
both stops. Exact fragment and digestion-product distributions remain open.

The source distinguishes PAGE excision, DNA elution and recovery,
analytical allocation for complexity and clone checks, and submission
of the retained production stock to the Illumina 1G Genome Analyzer.
The recovered region remains visible through these transfers.
