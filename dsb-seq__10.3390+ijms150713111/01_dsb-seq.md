# DSB-Seq (2014)

[Published defining article](https://doi.org/10.3390/ijms150713111), *DNA Break Mapping Reveals Topoisomerase II Activity Genome-Wide* (2014).

🟢 One original: published PMC4139894 main3.4, common3.5, source3.1/3.2, Figure1b/5 and3.7. XML/PDF are representations of the same article. OriginalPDFp9 was visually checked for the literal200mL unit and wholePCR primer ordering. Mandatory bundle scraper run; mainExperimentalSection pointers verified. This is the article's distinct TdT/biotin/streptavidin/S1 DSB route, separately inspected rather than imported from the SSB nick-translation/DIG route or the later2018chapter.

## DSB-specific chemistry

🟢 Input: source500µg purified high molecular weight HCT116gDNA. Upstream common3.1/3.2 extraction remains outside the graph. TdT tailing uses3mlRochebuffer/24,000UTdT/0.5mMdCTP/0.02mMbiotin-16-dUTP,37°C30min. EDTA20mM stops reaction. A separate500µgDNA negative-label control substitutes TTP for biotin-16-dUTP; it is an actual independent preparation, not sequenced production DNA or a zero-background assumption.

🟢 Phenol/chloroform extraction, two2Mammoniumacetate/ethanol precipitations remove unincorporated label. The source then literally says dissolve in **200mL TE**. ActualoriginalPDFp9 confirms mL, not µL. We retain that printed value and leave intended volume unresolved; we do not silently substitute200µl or use an invented effective reaction concentration. This is a source-unit concern, not an OCR error or an established correction.

🟢 Sonicate with sourceBioruptor30×30smedium/30sice intervals to200–400bp. DynabeadskilobaseBINDER streptavidin captures biotinylated fragments. Wash4timesat50° and4timesRT in10mMTrispH7.5/1mMEDTA/2MNaCl. Disrupt complexes with10mMTris/1mMEDTA/1MNaCl/**2Mβ-mercaptoethanol75°C4h**; purify free DNA byQIAquick. S1nuclease30U in110µlrecommendedbuffer,37°C30min, removes biotinylated tails; QIAquick purification follows. Whole tail lengths, end distributions and incomplete/off-target products remain populations, not guaranteed exact break coordinates or quantitative tail removal.

## Locally declared common library preparation

🟢 Section3.5: EpicentreEND-Repair45minRT with33mMTrisacetate/66mMKacetate/10mMMgacetate/0.5mMDTT,0.25mMeachdNTP,1mMATP,1µlT4pol+PNKmix. Purify, then15UKlenowexo−/0.2mMdATP37°C30min creates a source3′A substrate end. Ligate0.1µlIlluminaadaptermix/1000UT4ligaseRT30min. The adapter is drawn as the standard Illumina genomic forked adapter (inferred, see below). QIAquick;2%E-Gel200–400bpband/MinElute elute12µl.18PCRcycles98°C30s/65°C30s/72°C30s. Whole primers: Fw `ACACTCTTTCCCTACACGACGC`; Rv `CAAGCAGAAGACGGCATACGAGC` (printed values; the model uses the complete Illumina genomic PCR primers, see the discrepancy below).2.5%agarose220–500bpband/Qiagengel cleanup, GenomeAnalyzer cluster generation/sequencing. Source3.7 aligned36bp reads does not establish the complete physical run mask.

## Source limits and discrepancies

🟡 Methods3.1 states20µMetoposide37°C20min; Figure5caption states20µM5min for displayedSSB/DSBprofiles. Both source locations/values are retained; intended per-figure exposure remains unresolved. A future public DSB schematic must show this comparison and the literal200mL concern. The graph starts at preparedHMWgDNA rather than inventing a specific precursor preparation resolving the exposure. Negative-label control recovery/quantification fromFigure2 is distinct from productionNGS; exact downstream control processing beyond shared selection remains opaque. Predecessor 24 was read in its published version on 2026-12-21 (see below). No complete source/reaction or accepted absence audit.

## End geometry and cited method follow-up

Sections 3.4 and 3.5 support distinct TdT tailing for the production and
negative-control branches and a later library dA-tailing step. The latter
shows a representative end-repaired duplex with unknown insert sequence and
two opposing 3′ dA overhangs. The mixed TdT tail sequence and length remain
unassigned, as do the exact historical adapter and primer landing sites.

The cited [Kouzine et al. 2013 original](https://pmc.ncbi.nlm.nih.gov/articles/PMC3684982/)
describes TdT-mediated biotin tailing and streptavidin selection in
“A genome-wide map of ssDNA” and Figure 3A. Its upstream blocking and mung
bean cleavage apply to that assay. The DSB method in section 3.4 labels its
own input directly. The published predecessor procedures were read (below);
no public reads were sampled.

## Blunt intermediate in the sequencing-library preparation

Published Section 3.5 identifies the product of the Epicentre END-Repair
reaction as blunt DNA. The graph now shows the selected phosphorylated
blunt duplex through the reported purification, before Klenow adds the
opposing 3′ dA overhangs. Both views use the same unknown genomic insert.
The adapter and PCR contacts are drawn from the standard Illumina genomic design (inferred).
[Published DSB-Seq Sections 3.4–3.5](https://pmc.ncbi.nlm.nih.gov/articles/PMC4139894/)

## Scope of the cited preparation and recovery control

Methods §3.4 cites Kouzine et al. (2013) as a predecessor to the DSB
labeling preparation. 🟢 The published Cell version of record with its
Extended Experimental Procedures (Elsevier supplement mmc2; mmc1 is
Table S1 only) was read on 2026-12-21. Its Experimental Procedures give
cordycepin blocking, mung bean cleavage, TdT tailing with dCTP and
biotin-16-dUTP, kilobaseBINDER capture, β-mercaptoethanol release at 75 °C
and S1 removal of the biotinylated tail, then state Illumina library
preparation and 36-bp reads. No adapter, PCR primer or sequencing-primer
sequence is printed there; the only oligos in the supplement are qPCR
primers for TFIIH transcripts. The DSB study omits the blocking and mung
bean steps and labels its own genomic DNA directly.
[Published Kouzine et al. 2013 with Extended Experimental Procedures](https://ars.els-cdn.com/content/image/1-s2.0-S0092867413005096-mmc2.pdf)

## Illumina library oligos and the printed PCR primers

🟡 §3.5 names an "Illumina adapter" oligo mix and "Illumina primers"
without modification. Under the 2026-12-20 standard-vendor-chemistry
rule, the model draws the Illumina Genomic DNA (obsolete, Genome
Analyzer era) forked adapter, PCR Primers 1.1 and 2.1 and the genomic
sequencing primer from Illumina Adapter Sequences #1000000002694 v22,
p. 99, marked inferred.

🔴/🟡 Published discrepancy. The printed Fw `ACACTCTTTCCCTACACGACGC`
is positions 26–47 of PCR Primer 1.1 and lacks the P5 flow-cell sequence;
the printed Rv `CAAGCAGAAGACGGCATACGAGC` is the 5′ 23 nt of Primer 2.1.
A product made with the printed Fw would lack the P5 end needed for the
cluster generation that §3.5 reports. The model uses the complete kit
primers (inferred) and shows both values on the page; whether the printed
sequences are abbreviations or the oligos actually ordered is not stated.
The discrepancy is declared in the graph and appears in
`catalogue/published_discrepancies.md`.

The unlabelled recovery control starts with separate DNA and ends at
the recovery measurement in Figure 3. Its graph is independent of the
production library. The source does not assign that aliquot to
sequencing. The instrument run recipe remains open. No raw reads were
sampled.
[Defining Methods and Figure 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC4139894/)
