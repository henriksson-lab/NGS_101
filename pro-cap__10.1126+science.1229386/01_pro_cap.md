# PRO-cap — original 2013 cap-selection branch

[The defining Kwak 2013 paper](https://doi.org/10.1126/science.1229386) derives PRO-cap from precision nuclear run-on. All four biotin-NTPs are supplied together; the informative coordinate is the capped nascent-RNA 5′ end.

## Original source and molecular order

🟢 The [author-hosted PDF](https://www.cecerelab.com/_files/ugd/594009_926d2d49ebf94caa8e6cf707c2f4846a.pdf) is the complete original Science 2013 supplement, containing both PRO-seq and PRO-cap. Its printed title/date/DOI identify it independently of the gated PMC download route.

The page follows the original PRO-cap branch:

1. Four-biotin-NTP run-on, RNA extraction/desalting and first streptavidin enrichment, **without** PRO-seq fragmentation.
2. Standard Illumina 3′ RNA-adapter ligation and second streptavidin enrichment. The SOM first-ligation passage uses T4 RNA ligase I (NEB), 6 h at 20 °C; for PRO-cap it changes only the adapter (SOM lines 121–124).
3. Antarctic phosphatase before TAP; PNK is expressly omitted. Each enzyme reaction is followed by ethanol precipitation.
4. Ligate the standard Illumina 5′ RNA adapter and enrich again on streptavidin. The adapter 3′ hydroxyl joins the monophosphate at the decapped RNA 5′ end. The SOM does not name the 5′-ligation enzyme.
5. RT with 25 pmol standard Illumina RT primer; a portion of the RT product sets the PCR cycle number by trial amplification; Phusion PCR for 12–18 cycles in which excess RT primer serves as one PCR primer; PAGE library purification (SOM lines 139–148). The second PCR primer is named only for PRO-seq (GX1 or RPI-index); the PRO-cap choice is unassigned.

Round 2026-10-17-breadth-first-15 model corrections: the graph previously declared a separate PCR forward oligo and generic ligases. It now reuses the RT primer in PCR, names T4 RNA ligase I for the 3′ ligation, and labels the 5′-ligation enzyme as not named. These were repository modelling gaps, not publication errors.

The adjacent reverse PRO-seq adapters are assigned to the other branch. They are not silently used as PRO-cap reagents.

## Uncapped material and index boundary

🟡 AP/TAP chemistry permits an uncapped, biotin-labelled 5′-OH outcome. The graph shows separate capped and uncapped RNA classes after AP and tracks the possible uncapped 5′-OH class through the 5′ adapter and RT preparations. TAP exposes the 5′ monophosphate on the cap-origin class. Streptavidin recognizes the run-on biotin label, and the recovery of the uncapped class remains unresolved.

The original 3′ adapter, exact RT/PCR oligos and sample-index configuration remain unassigned in the molecular model. A shared helper's previous eight-base index was unsupported and has been removed. The local graph declares RT, PCR and purification without importing a generic cDNA-finishing recipe. These are repository modelling corrections, not publication errors.

## Original PRO-cap sample and 5′ adapter

🟢 [GEO GSM1032759](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1032759), the Drosophila S2 PRO-cap library in GSE42117, names Illumina Small RNA Preparation v1.5 in its Description. The sample’s shared Extraction protocol mentions both v1.5 and TruSeq Small RNA. Illumina publishes the same 5′ RNA adapter for [Small RNA v1/v1.5](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm) and [TruSeq Small RNA](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm). The original supplement calls for the standard Illumina 5′ adapter, so the reaction shows the common sequence: `{{= pro_cap.ADAPTER_5.top }}`.

The GSM1032759 shared extraction text lists base hydrolysis, and its Data processing field lists reverse complementation. The original supplement explicitly omits PRO-cap fragmentation (lines 112–115) and describes PRO-cap analysis on non-reverse-complemented reads (lines 364–366). The schematic follows those PRO-cap-specific statements. The reason for the differences in the GEO record remains unresolved.

## Later and dated vendor comparators

🟢 [Mahat 2016](https://doi.org/10.1038/nprot.2016.086), Table 1, prints a concrete later PRO-cap implementation:

- RA3: `{{= pro_cap.RA3_2016 }}-/Inverted dT/`; the table separately states its 5′ phosphate.
- RA5: `{{= pro_cap.RA5_2016 }}`.
- RTP: `{{= pro_cap.RTP_2016 }}`.
- RP1: `{{= pro_cap.RP1_2016 }}`.
- RPI-n: `{{= pro_cap.RPI_2016 }}`.

These declarations are version-scoped comparisons, not inputs to the original 2013 graph. The later protocol adds a 5′-phosphate-dependent exonuclease before phosphatase treatment. That step is not added to the original AP/TAP branch.

🟢 The dated Illumina *TruSeq Small RNA Sample Preparation Guide*, 15004197 Rev C, March 2011, names RA3/RA5/RTP/RP1/RPI and six-base indexes. It describes truncated RNA ligase 2 for its 3′ reaction and a separate 5′ ligation/RT/index-PCR route. A matching reagent name alone does not establish equal modifications, a chosen 2013 kit, or equivalence to the later author-modified RNA adapters.

## Readout and remaining audit scope

Original SOM analysis uses the 5′ ends of **non-reverse-complemented** reads for initiation mapping, unlike PRO-seq. The source names GenomeAnalyzer 2/HiSeq 2000; the exact original loaded run primers and acquired cycles are not declared here. PCR-site architecture is not a loaded-primer assignment.

The audit remains in progress. Remaining original SOM figure/table/script scope and named precursor/source links are recorded in the review. An unassigned historical reagent choice is not an invented unavailable manual, and no publication-wide missing-information claim is accepted.

## Candidate 3′ adapter contact

The original SOM first-ligation passage names a standard Illumina 3′
adapter and T4 RNA ligase I. The vendor table separately names the
Small RNA v1.5 3′ adapter and gives its oligo as
`/5rApp/{{= pro_cap.il.P7_RC }}/3ddC/`.
The conditional view shows the eligible nascent RNA 3′ hydroxyl, the
candidate adapter 5′ rApp, and the sealed local junction with its distal
3′ ddC retained. GSM1032759's shared extraction field permits both Small
RNA v1.5 and TruSeq, so the exact historical donor remains unresolved.
[Illumina document 1000000002694 v22](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)

The original Drosophila S2 branch now shows the shared reaction polarity
directly. The eligible RNA 3′ hydroxyl joins the 5′ end of the
single-stranded Illumina donor in the T4 RNA ligase I reaction. The
historical donor sequence and supplied phosphorylation or preadenylation
state remain open. The specific v1.5 donor and distal block appear in the
conditional reference.
[Original SOM, Materials and Methods](https://www.cecerelab.com/_files/ugd/594009_926d2d49ebf94caa8e6cf707c2f4846a.pdf#page=3)
[NEB T4 RNA Ligase 1](https://www.neb.com/products/m0204-t4-rna-ligase-1-ssrna-ligase)

The selected first-strand cDNA now includes the derived copy of the
shared Illumina 5′ RNA adapter and carries it into PCR. This represents
a copy that reaches the adapter, with the original RT-priming end
unassigned. The SOM names the standard Illumina RT primer for
PRO-cap and says its excess is reused in PCR. Exact PRO-cap primer
orders and their occupied contacts remain open.

The original SOM removes a portion of the RT product for trial
amplification. The trial guides the cycle count for the production
reaction, which uses the retained RT product. The graph splits these
physical portions before production PCR. Aliquot volume and the trial
reaction recipe remain unresolved.
[Original SOM, Materials and Methods](https://www.cecerelab.com/_files/ugd/594009_926d2d49ebf94caa8e6cf707c2f4846a.pdf#page=3)

The vendor v1.5 RT primer has a computed contact on the candidate v1.5 3′ adapter. That conditional copy reaches the known 5′ adapter. The actual historical RT primer and donor adapter remain open. [Illumina v1 and v1.5 oligonucleotide table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)
