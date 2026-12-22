# Nextera XT DNA Library Prep

The native graph selects standard genomicDNA, XT/XT-v2 indexes and bead normalization in **Illumina15031942v07, April2023**, md5 `550d300401693502665826c92ad085f3`. This capped pass inspected three originals and ran the mandatory bundle primer scraper. The source guide positively distinguishes physical8base XT/XT-v2 indexes from the separate10base IDT DNA/RNA UD option. Neither assigns acquired index cycles here.

🟢 Source tagmentation uses1ngDNA, TD and ATM at55°C5min, hold10°C, followed immediately by5µlNT and5min room temperature. Native ATM-loaded partial adapters are an explicit structural input with unassigned strands and end geometry. Actual partial tagged strands enter NT treatment and the initial72°C3min extension. The source does not establish a9base gap in the inspected scope; extension completion geometry remains unassigned. A completed final duplex is not substituted as the PCR template.

🟢 Source NPM program continues95°C30s,12cycles95°C10s/55°C30s/72°C30s,72°C5min. The vendor sequence reference gives the P5/i5/S5 and P7/i7/S7 PCR primer families. The selected sample index pair remains open. Original template/co-carried populations and nonproductive tagmentation classes have unresolved recovery rather than being physically discarded for nonamplifiability.

🟢 StandardDNA PCR cleanup transfers50µl supernatant, adds30µlIPB, discards supernatant, performs two80%EtOH washes, elutes52.5µlRSB and transfers50µl. The selected normalization takes20µl cleaned library plus45µlLNA1/LNB1 mixture, binds30min, discards unbound supernatant, performs **two45µlLNW1 washes**, elutes with30µl0.1NNaOH5min, then transfers30µl alkaline supernatant to30µlLNS1. The source explicitly calls this endpoint **single-stranded DNA**. Native retained polarity and species-specific bead partition remain unassigned. Unused cleaned library is retained/unallocated rather than destroyed. Bioanalyzer analysis is quality control, not a physical selection step.

🟢 The separate troubleshooting original **770-2015-015**, workflow and PCR-cleanup/normalization sections, supports partial transferred adapters, cleanup depletion of short products and the single-strand normalized endpoint. The later **AdapterSequences1000000002694v22, September2025**, md5 `a02253fc76ff8890ee3630acfb1bb8ef`, prints Nextera adapter/primer reference sequences and XT families. The diagram uses those canonical strands as an inferred family reference. Exact 2023 ATM lot composition and the native extension geometry remain open.

🔴 Native ATM stock inventory, source-specific gap and fill-in geometry, chosen index members and an executed run remain open. IDT/manual-normalization and amplicon-specific bead alternatives are outside this selected route. No absence/status upgrade follows this capped pass.


## Indexed product and sequencing contacts

The v07 Nextera XT guide describes the standard eight-base XT and XT-v2
index kits and points to Illumina’s adapter sequence catalogue. Version
22 of that catalogue gives the Nextera transfer arms and the two
indexed-PCR primer families. The diagram shows one inferred heterotypic
product. The opposite 5′ ends acquire S5–ME and S7–ME during tagmentation.
The initial 72 °C hold precedes cycling, with the extent of fill-in left
open. Index PCR adds the outer P5/i5 and P7/i7 regions. The N701 order
contains `TCGCCTTA`. Its reverse complement appears on the P5-oriented
strand in the indexed-product view.

The open molecular route shows an indexed duplex before normalization.
The product guide calls the alkaline eluate single-stranded. The final
alignment compares its two possible strand orientations so the
candidate primer and index contacts are visible. Read 1 and Read 2
enter the same genomic insert from opposite ends. The separate v13
Index Adapters Pooling Guide covers single- and dual-index acquisition
for the XT-v2 kit. The example remains independent of any loaded run,
i5 read convention, selected pair or sample.

[Illumina Nextera XT Product Documentation v07](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_nextera/nextera-xt/15031942_07_nextera-xt-product-documentation.pdf) ·
[Illumina Adapter Sequences v22](https://support-docs.illumina.com/SHARE/AdapterSequences/1000000002694_22_ilmn-adapter-sequences.pdf) ·
[Illumina Index Adapters Pooling Guide v13, XT-v2 section](https://support-docs.illumina.com/SHARE/IndexAdaptersPooling/1000000041074_13_index-adapters-pooling.pdf#page=24)
