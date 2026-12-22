# Circulome-Seq

## Sources read and boundaries

🟢 `g3.117.300141_PMC5633380.xml.txt`: PublisheddefiningoriginalMethods90–106/Fig1 and initialResults; selectednativecircleenrichment/tagmentation/PCR, noRCA.

🟢 `g3.117.300141_supp_3295FigureS1.pptx`: OriginalPPTXslideXML caption: exoV/gradient/combinedenrichmentcomparison and technical/biologicalreplicate coverage. Plots not numerically reanalyzed.

🟢 `g3.117.300141_supp_3295FigureS2.pptx`: OriginalPPTXslideXML caption: synthetic3kb/412bpcirclecontrol, explicit421bp filledinsert=412+9duplication. No synthetic-template recipe imported.

Cappedpass: at most10minutes/3originals; definingmain/chemistrysupplements before linkedoriginals. Ordinary deferredhistoricalgeometry is not an accessbarrier.

## Native circle enrichment

🟢 Circulome-Seq works on native extracted DNA and does not use RCA. The original offers ExoV, CsCl-ethidiumbromide topology separation, or both as branches. ExoV digestion enriches circles relative to linear DNA; surviving linear species and digested residues are not assumed absent. The selectedC.elegans example uses400U/µg over3days with70°C30min heat inactivation after rounds. The human5day/500–1000Uµg cases are source conditions, not separate methods. Heat inactivation does not physically remove enzymes or nucleotides. Exact transfer/cleanup before tagmentation is unreviewed and remains an opaque boundary.

🟢 The gradient route uses CsCl1.55g/ml,500237g2.5h and a separate plasmid-reference tube. Collection targets the approximate covalently closed circle band. The other fraction contains linear DNA **and nicked/relaxed circles**; it is not reclassified as pure linear waste or silently thrown away by the graph. CsCl/TE-saturated1-butanol removes ethidium, then TE dialysis2days4°C follows. Absolute topology specificity/purity and complete molecular partition are not guaranteed.

## Tagmentation, copying and acquisition

🟢 Source low-input NexteraXT uses0.5µltagmentase37°C30min; the singly-tagmented-circle enrichment branch attenuates to3min without shaking. The genomic-control1ng/1.5µl30min recipe is separate. Source PCR-cycle choice is based on gel monitoring, with10–12cycles reported sufficient. Exact kit primer/adaptor bodies, fills, cleanup and raw run schedule remain unreviewed. The model does not import canonical current Nextera arms merely because the brand matches.

🟢 MainFig1B and originalFigureS2 establish a conditional singly inserted circle product: Tn5's9nt offset is filled during copying, creating a9bp duplicate across the linear insert boundaries. The local insert-only relation rotates an explicitly supplied circle and appends the first9bases, yielding circlelength+9. This is a selected post-fill-in class, not proof that all native circles receive exactly one event or predict exact insertion positions, full adapters or ligation ends. Opposite read directions require orientation handling; identical top-strand boundary strings do not imply identical5′read strings. Native circles, gapped tagged intermediates and linear copied libraries remain distinct.

The actual source uses paired-end read mapping and the duplication signature. Computational circle classification/deduplication/enrichment does not physically remove other molecules. Separate untreated genomic controls and the synthetic3kb/412bp validation substrates are not silently merged into the experimental eccDNA construct. Exact source platform/read cycles/primers remain unassembled.

## Inspected supplements and remaining scope

The cappedpass inspected three originals: main and FigureS1/S2 originalPPTX captions, with no recursive source acquisition. FigureS1 compares methods/replicates; FigureS2 explicitly says421bp=412bp+9. OtherPPTX figures remain unreviewed. FileS1/S2ZIP member inventories identify positional/repeat summary tables; their data values were not chemically reviewed and the inventory is not an absence audit. Mandatory scraperzerohits reflects availabletext conversions, not proof that all original tables lack sequences.

The defining article cites genericTn5/Nextera and ExoV/topology predecessors; no component-level recipe inheritance is established solely by recorder similarity. Historical NexteraXT guide and exact ExoV-transfer/cleanup geometry remain direct deferred targets. Circle-Seq/CIDER source chemistries are not imported. No absence claim or public promotion.

## Actual retrieval history

- https://www.biorxiv.org/content/10.1101/128686v1.supplementary-material — supplementary page; HTTP 0
- https://www.biorxiv.org/content/10.1101/128686v1.full.pdf — biorxiv full text, v1; host cool-down after HTTP 429 (3.2 h left; not requested)

Availablepublishedsupplements were read where stated; failedPMC aliases and supersededpreprints are retrievalhistory, not requests to reacquire available/superseded originals. No unsupported source-absence conclusion.

## Local validation

Privategraph-onlyimplementation; no page builder or completionmarker. Focusedtests cover selected chemical identity/copying/fates. Fullhistoricalmolecular/end/readgeometry remains unassembled. Exact sequenceguard results and independent critical review will be recorded in the source-review JSON.


## Bounded publication follow-up (2026-10-30)

The selected0.5ul source loaded NexteraXT stock now yields copresent Tn5/adaptor/other components. It does not introduce an additional free Tn5 dose. Actual ExoV-regimen enzyme, ATP and DTT/ampicillin contributions are separate functions of source addition groups; per-round allocations and active/inactivated inventory remain unassembled, and heat remains distinct from cleanup. Gap filling and subsequent PCR consume one actual source PCR preparation: its polymerase, nucleotides and primer functions are retained from the first filling cycle into continuation, not supplied as a new PCR enzyme dose. Reported10–12cycle adequacy is not labelled10–12extra cycles after filling. Gel analytical material and final loading contributions remain separate with retained DNA stock. Native circles, gapped intermediates and copied linear products remain distinct; no RCA, modern XT oligo body, unreviewed transfer cleanup or full read geometry is introduced. Original historical XT/transfer obligations remain required/uncovered, and no public page is promoted.

## Nextera XT-compatible PCR template

The Methods name Nextera XT. The private model shows one filled A/B duplex compatible with the adapter and common primer-arm sequences in the Illumina reference. Both inward matches are computed. This reference leaves study stock variants, index members, and the full set of tagmented fragments open.

## Conditional indexed product and loading

The representative Nextera XT-compatible PCR product extends the
filled A/B duplex with flow-cell arms and unassigned sample index
windows. The Methods choose the preparative cycle count by assessing
PCR products amplified for different numbers of rounds on a gel. The
model routes the gel measurement to that choice and carries the selected
production library to loading. The paper leaves the physical relationship
between the tested samples and the sequencing preparation unassigned.
The original Figure 1 and read mapping Methods establish the
paired reads. The exact study primers, index members and cycles
remain open.
[Published Circulome-seq article](https://pmc.ncbi.nlm.nih.gov/articles/PMC5633380/)

## The duplicated interval at the paired read starts

In Figure 1B’s selected single-insertion class, the two covalently tagged
strands have staggered ends before polymerase copying. Fill-in leaves
the same 9-base target sequence at both ends of the top strand. The
preview carries both copies into the indexed molecule and computes the
opposing kit-reference read directions. The read starts match after
reverse complementation. The repeated target bases remain unknown.
[Published Figure 1B](https://pmc.ncbi.nlm.nih.gov/articles/PMC5633380/#fig1)

ENCFF399GKD and ENCFF393LJC point to each other as mates in ENCSR289XJB.
Both belong to technical replicate 1_1 and have submitted WTexo names.
Each file records 76 bases and the MiSeq platform. These metadata apply
to the exonuclease-treated class. The exact tagmentation branch, original
cycles, index assignments and native primer contacts remain open. See
the bounded FASTQ check below for the observed deposited lengths.
[Read 1 record](https://www.encodeproject.org/files/ENCFF399GKD/) ·
[Read 2 record](https://www.encodeproject.org/files/ENCFF393LJC/)

## The cited Nextera predecessor and the selected XT route

Caruccio’s published chapter §3.2, pp. 249–252, uses the earlier
GAII-compatible Nextera procedure with column recovery after tagmentation
and four PCR oligos. The period Nextera XT guide describes a neutralizing
buffer and dual-index amplification. Shoura’s study names XT and modifies
the low-input tagmentation. The study leaves its intervening handling and
exact historical stock unresolved. The preview keeps this comparison
folded and follows one representative duplex circle. Uncut DNA and other
tagmentation outcomes remain separately identified in the full workflow.
[Caruccio chapter, USPTO exhibit copy](https://ptacts.uspto.gov/ptacts/public-informations/petitions/1556755/download-documents?artifactId=q_Uu4zmRKpy__AGDCPIpktGqD6igHG2YvA4PwoOF0mxOoYReN5y9E4A) ·
[Nextera XT Rev. C guide](https://hahana.soest.hawaii.edu/cmoreserver/summercourse/2015/documents/Metagenomics_06-22/nextera_xt_sample_preparation_guide_15031942_c.pdf)

## WTexo FASTQ prefix check

ENCODE’s file metadata list 76 bases for each MiSeq mate. The first
4,096 synchronized FASTQ pairs in ENCFF399GKD and ENCFF393LJC contain
35–76 bases per mate. The archive processing that produced the variable
lengths remains unassigned. The first 1 MiB of each released gzip object
was sufficient to read this bounded subset.

An exact search for both 25-base Nextera read-through prefixes and the
19-base reverse-complement mosaic end found no matches in either mate.
The first nine bases matched after reverse complementation in 149 pairs.
Classification of those pairs by genomic mapping and assignment of the
study oligos remain open.
[Read 1 record](https://www.encodeproject.org/files/ENCFF399GKD/) ·
[Read 2 record](https://www.encodeproject.org/files/ENCFF393LJC/)

## Hold review for publication (2026-12-20)

Two source holds kept the exonuclease/attenuated graph unpublished. Both were re-read against the
published article (PMC5633380) and its supplements.

- **ExoV-to-library transfer.** The Methods sections "ExoV treatment" and "Library preparation and
  low-input Nextera protocol" (JATS lines 100–106), the Figure 1 legend and Figures S1–S5 describe
  the final 70 °C heat inactivation and then tagmentation. 🟡 They report no recovery or cleanup
  between the two. The graph carries the heat-treated mixture unchanged into tagmentation
  (`entry_boundary`) and states that the intervening handling is not reported. This is not a
  claim that no cleanup was done. Files S1 and S2 contain coverage summaries only.
- **Nextera XT stocks.** Nextera XT is standard vendor chemistry, so the user rule of 2026-12-20
  applies: no exact historical kit revision is required. The A/B adapters, S5/S7 arms, P5/P7 and
  the XT index-primer family (`P5–i5–S5`, `P7–i7–S7`) come from `lib/nextera.py` as 🟡 inferred
  sequences, with the study's kit named. The index members used in the study are not reported
  and remain placeholders.

Both items are covered as modelled in the graph. The page now shows the workflow before the
sequencing readout. Still open: the handling after tagmentation, the index members and the
original acquisition cycles.
