# emRiboSeq: capture a newly formed3′OH and sequence on Ion Torrent

Reijns et al. (2015), [Lagging-strand replication shapes the mutational landscape of the genome](https://doi.org/10.1038/nature14183).

## Capped sources

One reader,28October2026; article-associated accepted manuscript PMC4374164, complete library preparation/design and alignment Methods; original supplementary PDF tables1–3 (data sources, runs/strains). Full-bundle mandatory scraper run; printed trP1/A oligos and modifications verified in the article. Publisher extended-data PPT files have incomplete text conversions and remain unrendered; no chemistry absence is inferred. Later detailed emRiboSeq/EndoSeq protocols are deferred, not substituted for the original.

The original readout is **Ion Torrent PGM/Proton with OneTouch emulsionPCR**, not an Illumina library. The source explicitly reports no pre-sequencing amplification; PhusionFLASH is used for second-strand synthesis, not an invented library-PCR cycle series.

## Ordered original preparation

1. Sonicate yeast genomic DNA to about400bp, ethanol precipitate and1.2×AMPure select. NEBNext end-repair/dA-tail, AMPure purification; ligate trP1 adapter14–18h16°C. Subsequent bead capture uses NaCl/PEG conditions stated in the source.
2. TdT/ddATP blocks remaining free3′OH ends2h37°C, then AMPure purification. **Only subsequently** does recombinant RNaseH2 create new3′OH ends5′of embedded rNMPs; source Nb.BtsI cleavage is a validation alternative. Do not use alkaline cleavage or assume the rNMP itself becomes the captured terminal nucleotide.
3. Heat80°C20min,1.8×AMPure purify. Shrimp alkaline phosphatase removes5′phosphates at37°C, then65°C15min andAMPure. Heat95°C5min and snap-cool to expose single strands.
4. A-top's5′phosphate ligates to a newly available DNA3′OH using a six-random-base splint on A-bottom. A-top is3′dideoxy-blocked; A-bottom has5′biotin and3′C3 block. Ligate14–18h16°C.
5. StreptavidinM-280 captures biotinylated A-bottom-containing complexes. **0.15MNaOH releases the nonbiotinylated DNA strand** while biotinylated splint remains with beads. The biotin is on the splint, not covalently assigned to the retained captured DNA. Ethanol-precipitate the released single strand.
6. PrimerA/PhusionFLASH synthesizes the complement. Select200–300bp fragments using2%E-GelEX; BioanalyzerQC, OneTouch emulsionPCR, Ion Torrent PGM orProton sequencing.

## Source oligos,5′→3′

| Name | Printed sequence/modification |
|---|---|
| trP1-top | CCTCTCTATGGGCAGTCGGTGAT-phosphorothioate-T |
| trP1-bottom | Phosphate-ATCACCGACTGCCCATAGAGAGGC-dideoxy |
| A-top | Phosphate-CTGAGTCGGAGACACGCAGGGATGAGATGG-dideoxy |
| A-bottom | Biotin-CCATCTCATCCCTGCGTGTCTCCGACTCAGNNNNNN-C3phosphoramidite |
| PrimerA | CCATCTCATCCCTGCGTGTCTCCGAC |

Random6 on A-bottom is hybridization degeneracy, not a UMI. The printed trP1 pair has a blocked terminal base outside its maximal exact duplex; that base is retained as printed, not silently removed to force a full duplex. No sample-index sequence is supplied by resemblance to another Ion or Illumina protocol.

## Interpretation and deferreds

The source assigns a ribonucleotide site **one nucleotide upstream and on the opposite strand** to the aligned read5′end. That computational coordinate is distinct from the physical captured upstream fragment's3′OH. The captured fragment does not retain the downstream rNMP at its3′end. Because no pre-sequencing amplification was used, the source did not deduplicate genomic reads; this is not a UMI claim.

Exact complete original Ion library/strand assembly, emulsion-PCR and acquired run-primer/flow configuration remain unassembled in the partial model. Source-linked RNaseH2 purification and later detailed protocols, full extended-data graphics and a second independent reader are deferred. No missing-information assertion is accepted.

## Publication preparation review

The source-qualified public page now exposes actual NanoDrop/Bioanalyzer allocations and selected DNA stocks, the molecular ddATP contribution, and components of the same actual Phusion FLASH prepared master mix. Original captured-template3′dideoxy chemistry is retained through release and cleanup; it is not assigned to newly copied DNA. OneTouch supplies remain functional classes with unassembled whole primer polymers. The emPCR input uses the size-selected second-strand duplex, preserving the captured parent and its primer-A-initiated complement. The original paper identifies the OneTouch platform and the PGM or Proton endpoints. The exact OneTouch reagent revision and emPCR primer placement remain open. Accepted-manuscript scope and inferred strand assembly remain explicit.


## 2026-11-17 — visible RNaseH2 capture and strand-copying trace

🟢 Re-read the associated accepted manuscript PMC4374164 main61 and
Methods149–159, including the complete Ion adapter/primer order paragraph.
Mandatory primer scraper rerun. One original inspected in this capped pass;
final-version and linked-method equivalence remain unreviewed. The added source
scope is not represented as a complete published-version review.

The public page now connects eleven visible molecular steps: old-end preparation,
trP1 ligation, ddATP blocking, new RNaseH2 nick, SAP/denaturation, A-adapter ligation,
biotin-splint capture, NaOH strand release, primerA binding/second-strand synthesis,
size/QC allocation and Ion OneTouch emPCR/readout. The rNMP is on the downstream
nick product; the captured upstream deoxynucleotide terminus is3′OH. Original
end blocking occurs before nicking and is not applied to that newly created end.

🟡 A source-bound primerA view computes its26nt match at the outer end of the
30nt A-top. Extension copies four inner adapter bases before the captured genomic
interval and trP1. The source original A-top3′dideoxy block stays on the parent,
not on the new strand. The displayed duplex derives its complementary segments
from the captured strand so an arbitrary role-label width cannot shift the known
adapter pairing. Genomic bases remain unassigned, rather than invented to draw it.

The biotinylated random6 splint remains a separate noncovalent partner; it is not
incorporated as a UMI or sequencing index. NaOH releases the nonbiotinylated parent
and leaves the biotin-splint bead fraction separate. Exact initial occupied ligation,
random-splint genomic bases, RNaseH2-preparation details and historical Ion
bead/run primer polymers remain unassembled. No library PCR is invented before
second-strand synthesis/200–300bp selection. The upstream/opposite-strand read
coordinate is a computational interpretation, not a different molecular nick.

## RNase H2 preparation and local inactivation

The emRiboSeq library Methods delegate enzyme purification and
reaction conditions to Reijns et al. 2011, ref. 60. The original
Experimental Procedures, “Cloning, Protein Expression, and
Purification”, describe a recombinant human RNASEH2A/B/C trimer.
“Enzyme Activity Assays” identifies the Tris/KCl/MgCl₂ buffer with
BSA and Triton X-100. Its fluorescent model duplex and measurement
schedule apply to the characterization assay. The emRiboSeq Methods
specify the library DNA and their own enzyme dose, digestion time
and temperature. [Cited RNase H2 preparation](https://pmc.ncbi.nlm.nih.gov/articles/PMC3060506/)

The graph tracks the heterotrimer and the digestion conditions
separately. After the nick, the intact opposite strand remains part
of the illustrated population. An explicit thermal inactivation
step preserves the new upstream 3′ hydroxyl and downstream 5′
phosphate before AMPure recovery and later phosphatase treatment.
The final-version comparison, later protocol and exact OneTouch
primer bodies remain open.


The accepted Methods (PMC4374164, line 151) concentrate the sheared yeast
DNA by ethanol precipitation before size selection with 1.2 volumes of
AMPure XP. The workflow carries the recovered DNA from the first
operation into the second, then allocates material for NanoDrop and end
preparation. Recovery and the actual retained size distribution remain open.

### Original Ion sequencing chips

The published Supplementary Table 2 footnote identifies Ion PGM 318
and Ion Proton PI chips. Both platform classes include RNase H2
libraries. The schematic records both chips without assigning a
specific run to the representative molecular route. Run primers and
flow settings remain open.
[Published article and supplements](https://doi.org/10.1038/nature14183)

### trP1 genomic junction

🟢 The associated manuscript's “EmRiboSeq” and “Design of adapters” Methods
(PMC4374164 JATS text lines 151 and 159) specify dA-tailing before trP1
ligation and give the terminal 3′ T, its preceding phosphorothioate bond, and
the phosphorylated, 3′ dideoxy-blocked bottom oligo.

🟡 The representative product now joins the two strands at one selected
fragment end. The adapter T and genomic A form the junction base pair. The
blocked bottom C remains an unpaired terminal base and the phosphorothioate
remains immediately before T. The genomic bases and opposite fragment end
remain unresolved. The product view does not assign any OneTouch primer or
bead contact.
