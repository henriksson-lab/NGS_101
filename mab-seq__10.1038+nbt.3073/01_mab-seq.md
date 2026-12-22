# MAB-seq: protect unmodified CpG cytosines before bisulfite

Wu et al. (2014), [Single-base resolution analysis of active DNA demethylation using methylase-assisted bisulfite sequencing](https://doi.org/10.1038/nbt.3073).

## Capped sources

One reader,28October2026: article-associated accepted manuscript PMC4269366, Results “Experimental strategy” and Methods “Library generation for genome-scale MAB-seq/BS-seq”, conversion controls, locus-specific and caMAB branches; publisher Supplementary Information, Figure1/2/3 chemistry and controls and Table2 locus-primer inventory. Both source manifests and the mandatory oligo scraper were inspected. PMC article is an author manuscript, not a verified copy of the complete version-of-record Methods. This is a capped first pass, not a completed source or absence audit.

The schematic follows the **H3K4me1 ChIP MAB-seq** arm of the published Online Methods. The same Methods describe H3K27me3 ChIP MAB-seq and a separately ordered whole-genome pathway. In the whole-genome pathway, the first M.SssI round precedes shearing and adapter ligation, and the second follows ligation. The accepted manuscript grouped unenriched genomic DNA and ChIP DNA into the same description.

## Ordered ChIP MAB-seq preparation

1. 🟢 Start with 200–500 ng H3K4me1-enriched ChIP DNA. The original adds unmethylated lambda DNA at 1:400.
2. 🟢 Repair DNA and ligate **5mC-containing custom adapters** using NEBNext UltraDNA LibraryPrep. Purify with1.2×AMPure. Printed adapter identities,5′phosphate and terminal phosphorothioate are retained. The enzyme product's exact genomic ends are unassigned; no acquired index member is fabricated.
3. 🟢 Treat adapter-ligated DNA for two rounds with M.SssI and SAM. In each round,1U/µL M.SssI plus640µMSAM incubates4h in25µL; add25µL fresh same-concentration reaction and incubate another8h. Round1 uses Mg-free buffer with EDTA; round2 uses NEB buffer2 containing10mMMgCl2. PCI extraction/ethanol precipitation follow **each** round.
4. 🟢 EpiTect59104 bisulfite conversion follows methylase treatment; the source repeats the kit thermal cycle twice. The matched BS-seq control bypasses M.SssI. These are different analytical treatments.
5. 🟢 Pre-amplify five cycles with KAPA HiFi Uracil+ and NEBNext Multiplex Oligos Index Primers Set1 (indexed and universal primers). Determine final cycle count by qPCR, perform scaled-up PCR, and1.2×AMPure purify. Publisher Supplementary Table 1 specifies 60- and 76-base single-end H3K4me1 MAB-seq libraries. The associated manuscript identifies the HiSeq 2500. Do not turn the five pre-amplification cycles into the final cycle count.

## Source-exact adapters,5′→3′

| Component | Printed bases/modifications |
|---|---|
| Forward | ACACTCTTTCCCTACACGACGCTCTTCCGATC*T |
| Reverse | /5Phos/GATCGGAAGAGCACACGTCTGAACTCCAGTC |

The source says the custom adapters are methylated with 5mC and prints no position map. 🟡 The model draws every adapter C as 5mC: after bisulfite the libraries are amplified with the unmodified NEBNext Set 1 primers, whose computed contacts span the whole forward adapter and the whole reverse adapter, so any unprotected C there would become U/T and break those contacts. `*` marks the final phosphorothioate bond. Ordinary printed `C` letters alone are not evidence that these adapters are unmodified. The adapter pair forms a Y structure with a3′T end; exact pairing is computed from the printed strands. Historical kit end-prep implementation and the exact Index Primers Set1 members remain open source/model questions.

## Molecular products and reported bases

| Starting CpG cytosine | After M.SssI | After bisulfite, as specified by this source | Sequenced base |
|---|---|---|---|
| C | 5mC | protected5mC | C |
| 5mC | 5mC | protected5mC | C |
| 5hmC | 5hmC | source describes bisulfite-resistant behavior; exact derivative not assigned here | C |
| 5fC | 5fC | U | T |
| 5caC | 5caC | 5caU | T |

🟢 Source Results explicitly distinguishes chemical5caU from reportedT. The model preserves that distinction. Non-CpG C is poorly protected by M.SssI, so this table is **CpG-qualified** and must not be reused as a general genome-wide C-to-5mC rule. Conversion is not perfect: incompletely protected C can contribute falseT; measured controls/background correction are analytical necessities, not chemical guarantees. Neither a T call nor a diagram by itself establishes a pure5fC or pure5caC identity: the primary signal combines them.

## Related branches and ancestry

Locus-specific MAB uses four rounds of M.SssI with different additions, then bisulfite, locus-specific KAPA PCR and NGS/Sanger alternatives. Source caMAB treats methylase-protected DNA with NaBH4 before bisulfite to distinguish5caC. These source-local branches are not folded into the genome-scale graph.

The paper identifies standard BS-seq as the analytical baseline; it supplies its own custom adapters and protection order. Similar NEBNext products or comparison with TAB/redBS do not establish whole-protocol ancestry. The later2016 detailed protocol DOI10.1038/nprot.2016.069 is a follow-up source, not a predecessor supplying defaults to the2014 original.

Under the 2026-12-20 standard-vendor rule the Set 1 primers need no exact historical revision. 🔴 The paper does not report the Set 1 index member of each library or whether index cycles were acquired. No missing sequence or reagent is confirmed absent.

## Earlier public preparation review, 2026-10-30

The public page declares a **published preparation instance**, qualified to the source
and selected molecular scope described above. Role-level molecular classes are not
particular genomic sequences or complete final-library assemblies. The existing
normal typed graph gate is preserved; computed unresolved chemistry stays visible
in the full workflow.

SAM is now a molecular contribution in each source protection round. Each round remains a clearly labelled compound schedule: initial25µL4h, then fresh25µL same-concentration M.SssI/SAM8h. A single diagram step does not mean simultaneous50µL treatment. Catalyst, nucleotide and buffer classes are exposed from the actual named KAPA Uracil+ ReadyMix supply; this is not three additional fresh stocks. Exact formulation and allocations between preamplification/final PCR remain unassigned. The retained library and analytical qPCR aliquot remain distinct; sequencing now selects a loading aliquot and leaves an explicit stock remainder. No unreported sample pool, historical primer member or whole methylated-adapter modification map is invented.

The source investigation was closed before implementation. This pass rechecked two originals: the associated2014 manuscript genome-scale Methods110 and published supplement original FigS2p2/caption. No accepted/final-version equivalence, later protocol inheritance or complete historical vendor recipe is asserted.

Mandatory bundle scrapers ran in the read-only preflight. The explicit source inventory
was updated with literal curator-selected targets, not graph enumeration. Source and
material-fate checks were added. This is not a full linked-source audit or acceptance
of any missing-information claim. Earlier capped-review statements remain historical.


## Set 1 primer geometry for ChIP MAB-seq

The [publisher-format article hosted by the authors](https://www.wulabupenn.org/_files/ugd/2c83d0_82782553a27247399b8cc514d240feff.pdf), Online Methods “Library generation for genome-scale MAB-seq/BS-seq,” prints the two custom methylated adapters and names NEBNext Multiplex Oligos Index Primers Set 1. The [NEB E7335 manual v8.0_6/24](https://www.neb.com/-/media/nebus/files/manuals/manuale7335.pdf?rev=4bf1622b342b4d73a2b01443068ed2c5), p. 5, prints the universal primer and all 12 indexed members, each with a terminal phosphorothioate bond. The members share P7 and the reverse priming arm. For example, Index 1 carries CGTGAT on the ordered primer and is read as ATCACG. The diagram shows the shared structure with a six-base variable interval.

The reverse primer has a computed 32-base contact across the printed 31-base reverse adapter and an inferred junction dA compatible with the printed Y adapter’s 3′ dT. The universal primer binds 33 bases on the first daughter copy of the forward adapter. These early extensions illustrate the same five-cycle preamplification. Their copies yield the modelled P5 and P7 ends, which the retained material carries through the qPCR-controlled scale-up, bead cleanup and sequencing allocation. The retained library has a computed TruSeq-family Read 1 entry. The study-era kit revision, actual index word and physical instrument-primer order remain unassigned.

[Publisher Supplementary Table 1](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnbt.3073/MediaObjects/41587_2014_BFnbt3073_MOESM33_ESM.pdf) has 60- and 76-base single-end rows for H3K4me1 MAB-seq. The diagram represents this preparation family. A physical i7 interval in that library does not establish that the experiment collected an index read. Exact historical NEBNext Ultra end preparation, EpiTect handbook revision and run primer stocks remain follow-up questions. Public reads were not sampled during this pass while procedural dependencies remained open.

Each genome-scale methylation round starts with a 25 µL incubation
and receives a fresh 25 µL contribution of M.SssI and SAM before
continuing in the same tube. The retained DNA-bearing aqueous phase
then passes to ethanol precipitation before the next treatment.
[Associated manuscript, genome-scale MAB-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4269366/)

### Cycle determination controls production PCR

The genome-scale Methods prescribe five-cycle preamplification, qPCR to determine the production cycle number, and scale-up PCR at the resulting number. The graph now routes the cycle choice into production PCR and terminates the assayed material separately. The qPCR oligo identities and numerical cycle choice remain unresolved. [Associated manuscript, Genome-scale MAB-seq](https://pmc.ncbi.nlm.nih.gov/articles/PMC4269366/)
