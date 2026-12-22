# PRO-cap — original 2013 cap-selection branch

[The defining Kwak 2013 paper](https://doi.org/10.1126/science.1229386) derives PRO-cap from precision nuclear run-on. All four biotin-NTPs are supplied together; the informative coordinate is the capped nascent-RNA 5′ end.

## Original source and molecular order

🟢 The [author-hosted PDF](https://www.cecerelab.com/_files/ugd/594009_926d2d49ebf94caa8e6cf707c2f4846a.pdf) is the complete original Science 2013 supplement, containing both PRO-seq and PRO-cap. Its printed title/date/DOI identify it independently of the gated PMC download route.

The page follows the original PRO-cap branch:

1. Four-biotin-NTP run-on, RNA extraction/desalting and first streptavidin enrichment, **without** PRO-seq fragmentation.
2. Standard Illumina 3′ RNA-adapter ligation and second streptavidin enrichment. The SOM first-ligation passage uses T4 RNA ligase I (NEB), 6 h at 20 °C; for PRO-cap it changes only the adapter (SOM lines 121–124).
3. Antarctic phosphatase before TAP; PNK is expressly omitted. Each enzyme reaction is followed by ethanol precipitation.
4. Ligate the standard Illumina 5′ RNA adapter and enrich again on streptavidin. The adapter 3′ hydroxyl joins the monophosphate at the decapped RNA 5′ end. The SOM does not name the 5′-ligation enzyme.
5. RT with 25 pmol standard Illumina RT primer; a portion of the RT product sets the PCR cycle number by trial amplification; Phusion PCR for 12–18 cycles in which excess RT primer serves as one PCR primer; PAGE library purification (SOM lines 139–148). The original supplement leaves the PRO-cap second primer unnamed. The diagram shows the inferred v1.5 primer pair for GSM1032759.

Round 2026-10-17-breadth-first-15 model corrections: the graph previously declared a separate PCR forward oligo and generic ligases. It now reuses the RT primer in PCR, names T4 RNA ligase I for the 3′ ligation, and labels the 5′-ligation enzyme as not named. These were repository modelling gaps, not publication errors.

The adjacent reverse PRO-seq adapters are assigned to the other branch. They are not silently used as PRO-cap reagents.

## Co-retained uncapped material

🟡 AP/TAP chemistry permits an uncapped, biotin-labelled 5′-OH outcome. The graph shows separate capped and uncapped RNA classes after AP and tracks the possible uncapped 5′-OH class through the 5′ adapter and RT preparations. TAP exposes the 5′ monophosphate on the cap-origin class. Streptavidin recognizes the run-on biotin label, and the recovery of the uncapped class remains unresolved.

## Oligos for Drosophila S2 sample GSM1032759

🟢 The Description of [GEO GSM1032759](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1032759) names Illumina Small RNA Preparation v1.5. Its shared Extraction protocol lists both v1.5 and TruSeq. The original paper specifies standard Illumina adapters and RT primer. The following orders are from [Illumina document 1000000002694 v22](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm).

| Oligo | Sequence and modifications (5′→3′) |
| --- | --- |
| 5′ RNA adapter, shared with TruSeq | `{{= pro_cap.ADAPTER_5.top }}` |
| v1.5 3′ adapter | `/5rApp/{{= pro_cap.ADAPTER_3_REGION.top }}/3ddC/` |
| RT and PCR Primer 1 | `{{= pro_cap.RT_PRIMER.top() }}` |
| PCR Primer 2 | `{{= pro_cap.PCR_PRIMER_2.top() }}` |
| Small RNA sequencing primer | `{{= pro_cap.SEQ_PRIMERS[0].seq }}` |

🟡 The schematic applies these v1.5 orders to GSM1032759 based on the sample-specific Description. The RNA 3′ hydroxyl joins the preadenylated adapter, retaining the distal ddC. The RT primer binds within that adapter and extends through the insert and ligated 5′ RNA adapter. PCR Primer 2 binds to the copied 5′ adapter and extends through the insert to the other end. Excess RT primer binds the reciprocal site on that daughter. Both amplicon ends follow from these contacts. The original loaded sequencing primer, cycle count and any study-specific indexing are unverified.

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

## Trial amplification

The original supplement removes a portion of the RT product for trial
amplification. The trial guides the cycle count for the production
reaction, which uses the retained RT product. The graph splits these
physical portions before production PCR. 🟡 INFERRED (2026-12-20): because
the trial sets the cycle number for the final amplification, the graph draws it
with the final pair. The excess RT primer is carried in the aliquot, and the
inferred v1.5 PCR Primer 2 lands on the copied 5′ adapter with Phusion. Mahat
et al. 2016 (steps 93–105), the later comparator, likewise uses the production
primer pair for its trial. 🔴 The 2013 SOM does not print the aliquot volume or
the trial cycle numbers.
[Original SOM, Materials and Methods](https://www.cecerelab.com/_files/ugd/594009_926d2d49ebf94caa8e6cf707c2f4846a.pdf#page=3)
