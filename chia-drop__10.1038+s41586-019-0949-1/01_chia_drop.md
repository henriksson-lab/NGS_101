# ChIA-Drop — research notes

Zheng et al., *Nature* (2019),
[doi:10.1038/s41586-019-0949-1](https://doi.org/10.1038/s41586-019-0949-1).

## Sources read

- 🟢 Defining article and Figure 1 (PMCID: PMC7001875).
- 🟢 [Nature Supplementary Methods](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41586-019-0949-1/MediaObjects/41586_2019_949_MOESM1_ESM.pdf), "ChIA-Drop and RNAPII ChIA-Drop library construction and sequencing" (p. 6).
- 🟢 Supplementary Table 2 prints many **observed** 16-nt GEMcodes alongside called complexes; these observations are not the complete manufactured gel-bead barcode whitelist.
- 🟢 Primary read metadata in GEO series GSE109355, including GSM3347523 and
  GSM3347525.

## RNAPII ChIA-PET comparator

The Supplementary Methods, p. 6, cites Li et al. (2017) as reference 26
for the RNAPII ChIA-PET comparator's library construction. In the cited
original, **Reagents** specifies the biotinylated bridge linker, and the
**Procedure** describes linker-mediated proximity ligation, reverse
crosslinking and DNA purification, Nextera Tn5 tagmentation, streptavidin
capture, and indexed PCR. The ChIA-Drop paper describes sonication and
RNAPII immunoprecipitation for its standard comparator, in situ
restriction digestion for its in situ variant, and MiSeq 2 × 150 bp
sequencing for the standard comparator.
[Li et al., Nature Protocols](https://pmc.ncbi.nlm.nih.gov/articles/PMC5537732/).

## HindIII source and deposit review

The Supplementary Methods cites Lieberman-Aiden et al. (2009), reference 2,
for chromatin preparation. Figure 1A and its accompanying Results describe
crosslinking and restriction digestion. ChIA-Drop specifies its own preparation
and proceeds to GEM barcoding. The Hi-C biotin fill-in, proximity ligation and
capture are specific to the cited Hi-C workflow.
[Lieberman-Aiden et al., Science](https://pmc.ncbi.nlm.nih.gov/articles/PMC2858594/).

The Chromium Genome v2 guide CG00043 Rev A covers the commercial library finish.
Its components list and §§ 4.2 and 4.4 distinguish Adaptor Mix PN-220026 from
the i7 Sample Index Plate PN-220103 supplied by Multiplex Kit PN-120262.
The author methods govern the ChIA-Drop sample preparation and size selection.

GEO sample GSM3347523 identifies the unenriched HindIII preparation from
*Drosophila melanogaster* S2 cells and links it to paired-end SRA experiment
SRX4578933. GEO reports 16 barcode bases followed by an 8-base UMI in Read 1.
The sampled SRA reads retain opposite-arm read-through.
[GEO sample GSM3347523](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3347523).

SRA runs SRR7722052 and SRR7722053, first 4,096 spots each, fastq-dump -N 1 -X 4096 --split-files. Both mates were 151 nt in every sampled spot. Exact full reverse-complement TruSeq Read 2 arm in mate 1: 59 and 40 reads; reverse-complement Read 1 arm in mate 2: 53 and 29. Neither full motif occurred in the opposite mate. This supports the modeled read-binding intervals. Index cycles were not sampled. Complete stock oligos and the physical ligation junction remain unresolved.

## Protocol boundary

ChIA-Drop is a ligation-free chromatin-conformation assay. It must not be drawn as Hi-C:
the remote genomic fragments never become one covalent contact molecule.
The main diagram follows one representative fragment from the permeabilized
nucleus to the size-selected library. Other fragments in the same droplet
acquire the same GEM barcode on separate copies. The full chromatin
preparation, workups and analytical aliquot remain in the supporting section.

1. 🟢 About ten million cells are fixed with 1% formaldehyde for 10 minutes, quenched
   with 0.125 M glycine and lysed while crosslinked complexes remain intact.
2. 🟢 Permeabilized nuclei are restriction-digested in situ. The study compared the
   roughly 300-bp MboI products with roughly 3-kb HindIII products and approximately
   6-kb sonicated chromatin; longer templates produced more useful mapped reads.
3. 🟢 Sonication opens the nuclei and releases fragmented but still crosslinked chromatin.
   There is no end fill-in, biotin marking or proximity ligation, and the DNA is not
   purified before droplet partitioning.
4. 🟢 The chromatin sample is adjusted to 0.5 ng/µl with 50 µg/ml BSA; 0.5 ng is loaded
   with Chromium Genome v2 Library and Gel Bead Kit PN-120258 into the Chromium Genome
   Chip PN-120257.
5. 🟢 Each GEM contains a gel bead bearing many oligos with P5, a Read 1 priming site, a
   16-nt GEM barcode and a random 8-mer. Overnight 30°C isothermal linear amplification
   random-primes accessible stretches of several DNA fragments in the same complex.
6. 🟢 Products from one GEM are separate molecules bearing the same barcode. After GEM
   breakup they are pooled, end-repaired, A-tailed and adapter-ligated. Sample Index PCR and
   600-bp size selection finish the library. The Methods refer to PN-120262 for library
   finishing. The [10x CG00043 Rev A guide](https://assets.ctfassets.net/an68im79xiti/1Jw6vQfW1GOGuO0AsS2gM8/9dd2a091194693dd9dc11a1cd7768c17/CG00043_GenomeReagentKitv2UserGuide_RevA.pdf) distinguishes its i7 index plate from the v2 library kit adaptor mix PN-220026. The study-specific adapter lot remains open.

## Barcode and read meaning

- 🟢 The 16-nt GemCode is a **molecular-complex/partition barcode**, not a cell barcode:
  it groups all fragment copies made in one droplet.
- 🟢 Figure 1 calls the adjacent sequence a random 8-mer. GEO calls those same eight
  bases a UMI. These statements are compatible: the random priming sequence is retained
  on the product and can distinguish copies.
- The standard Chromium Genome v2 guide CG00043 Rev A §1.1 specifies a six-base
  random primer. The ChIA-Drop schematic uses the eight-base study figure and GEO
  assignment. The complete bead oligo sequence remains unresolved.
  [10x CG00043 Rev A](https://assets.ctfassets.net/an68im79xiti/1Jw6vQfW1GOGuO0AsS2gM8/9dd2a091194693dd9dc11a1cd7768c17/CG00043_GenomeReagentKitv2UserGuide_RevA.pdf)
- 🟢 The defining libraries were sequenced 2 × 150 bp. Read 1 starts with the 16-bp
  barcode and 8-bp UMI before genomic sequence; Read 2 is biological/genomic sequence.
- 🟢 ChIA-DropBox groups reads by GemCode, merges overlapping reads into fragments and
  groups fragments into putative complexes. A barcode records a GEM, not an infallible
  one-complex measurement: collisions can put unrelated complexes in one droplet.

## Sequence boundary

🟡 The exact Chromium Genome v2 bead oligo, manufactured barcode whitelist,
adapter stock strands and Sample Index PCR primers remain unresolved. The sampled
reads support both Read 1 and Read 2 binding intervals. The complete adapter
architecture and eight-base sample-index window shown in the schematic remain
inferred, and acquired index cycles are open.

## Bounded source check — 2026-10-17

Read the defining published article's preparation/analysis overview (PMC7001875
JATS text lines 64–66 and Figure 1 caption line 491) and Supplementary Methods
pp. 4–6 (text 137–226), plus Supplementary Note 1 pp. 15–17 (920–1002).
The oligo scraper was run across the bundle. Its example GEMcode at Methods
lines 952–958 was verified there; observed barcodes are not ordered oligo sequences.
Other output-table hits were not promoted to reagent facts.

The graph selects the published HindIII branch followed by sonication, with
MboI and sonication-only preparations retained as alternatives in the caveat.
Removed illustrative 1/2/3-kb per-fragment assignments: no exact molecular lengths
are assigned to those symbolic example molecules. Added explicit pooled DNA
recovery, end repair, A-tailing, adapter ligation, Sample Index PCR and post-PCR
selection around 600 bp. Exact commercial intermediate ends remain unresolved;
no adapter end or junction is invented. Library-adapter ligation does not join
remote contact fragments.

Corrected the former partition waste branch: colliding complexes can be copied
and sequenced. Their inter-chromosomal reads are subsequently split into
intra-chromosomal groups; singleton removal is also computational (article line
66; Supplementary Note pp. 15–17). Neither is a physical separation of GEMs.
The source acquired 2 × 150 bp but analyzed only R1; R2 was reserved for future
analysis (Methods lines 963–968). The index-cycle count remains open.

Deferred: full applicability of the historical kit procedure and cited linked
predecessor methods, exact bead/adapter/PCR oligos and modifications, full
Figure 1 rendered geometry, other supplements and complete per-product recovery
mechanisms. Existing GEO-based UMI assignments above are retained as earlier
provenance, not newly reverified: the generic GSM3347523 endpoint is a manual
challenge entry in the local manifest. This capped check is not a full protocol
review or confirmation of missing information.


🟡 Barcoded copies pass through GEM release and a separate purification
before end repair. The end-repaired state is blunt double-stranded DNA
with a symbolic insert. A-tailing adds one dA to each 3′ end on opposite
strands. The ligation view checks one of those ends against an inferred
complementary adapter dT. The exact adapter stock, sealed
junctions, and indexing sites remain open.

The indexed PCR now takes the recovered adapter-ligated DNA after a separate SPRIselect cleanup. The historical v2 guide specifies the cleanup in §4.3 and distinguishes the forward PCR primer, selected i7 stock and amplification mix in §4.4. The diagram leaves the study-selected index, occupied primer sites and actual junctions open. [10x CG00043 Rev A](https://assets.ctfassets.net/an68im79xiti/1Jw6vQfW1GOGuO0AsS2gM8/9dd2a091194693dd9dc11a1cd7768c17/CG00043_GenomeReagentKitv2UserGuide_RevA.pdf)

### Local ligated product

The adapter-ligation product shows one conditional sealed junction around
the inferred A:T pair. The fragment 3′ dA and complementary adapter 3′ dT
remain on their respective strands after joining. The barcoded fragment
and adapter body have unknown sequence in this view. The distal adapter
architecture and the study-specific stock remain unresolved.
[10x CG00043 Rev A guide, Library Construction](https://assets.ctfassets.net/an68im79xiti/1Jw6vQfW1GOGuO0AsS2gM8/9dd2a091194693dd9dc11a1cd7768c17/CG00043_GenomeReagentKitv2UserGuide_RevA.pdf)

### Preserve identifiers through end finishing

[Figure 1a and Supplementary Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7001875/) show the GEM barcode and random-primer sequence on each independent barcoded copy before end repair, A-tailing and library-adaptor ligation. The selected duplex view now carries both identifier features through those steps. The insert sequence and full commercial adaptor junction remain unresolved.

The original Supplementary Methods (MOESM1, lines 211–220) adds BSA after
fragmentation, reserves a separate chromatin aliquot for decrosslinking
and DNA quantification, then adjusts the production stock before loading.
The graph follows the adjusted crosslinked complexes into GEMs and
accounts for the purified DNA as an analytical endpoint. The aliquot
volume and concentration-adjustment recipe remain unassigned.

### Nuclear permeabilization and SDS quench

The published Supplementary Methods describe permeabilizing the
isolated nuclei with SDS, then adding water and Triton X-100 to
quench SDS before restriction digestion. The schematic now shows
those as distinct operations with their published conditions.
The same retained nuclear preparation proceeds to HindIII digestion.
[Published article and Supplementary Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7001875/)

The published Supplementary Methods describe adding Sample Master Mix from Chromium Genome v2 kit PN-120258 to the concentration-adjusted chromatin before loading 0.5 ng of chromatin into chip PN-120257. The schematic now shows the resulting load mixture as the direct partition input. The guide identifies the standard v2 kit and chip. Its purified-gDNA denaturation and exact loading volumes have no established applicability to the modified chromatin workflow. [Published ChIA-Drop article and supplement](https://doi.org/10.1038/s41586-019-0949-1)

The Chromium Genome v2 guide specifies a single amplification master mix, PN-220125, with separately supplied forward primer and selected sample index. Each finishing graph traces nucleotide, buffer and polymerase roles to that one mix. The native primer orders and occupied library sites remain open.

The ChIA-Drop Supplementary Methods (MOESM1 p. 6) attribute library finishing to PN-120262. The [Chromium Genome Reagent Kits v2 Rev A guide](https://assets.ctfassets.net/an68im79xiti/1Jw6vQfW1GOGuO0AsS2gM8/9dd2a091194693dd9dc11a1cd7768c17/CG00043_GenomeReagentKitv2UserGuide_RevA.pdf) lists PN-120262 as an i7 index kit and describes its separate library-kit mix in §4.1. The reference route adds one mix before both repair and A-tailing. The study-specific formulation remains unassigned.

The end-repair panel follows one of the recovered barcoded copies. Its
barcode and random-primer interval stay on the same symbolic genomic
insert as the model forms a blunt duplex and then adds opposite 3′ dA
overhangs. The adapter ligation panel shows one local junction and
retains the opposite 3′ dA in that view. Size selection takes the
amplified product into the recovered fraction.

Both selected ENA descriptors identify HiSeq 4000 for ChIA-Drop Rep1
and give a 302-base spot. The forward and reverse application reads
start at bases 1 and 152, giving two deposited 151-base mates.
Supplementary Methods p. 6 describes MiSeq sequencing with 2 × 150-base
reads. The page scopes each description to its source.
[SRR7722052 descriptor](https://www.ebi.ac.uk/ena/browser/api/xml/SRR7722052?format=xml)
· [SRR7722053 descriptor](https://www.ebi.ac.uk/ena/browser/api/xml/SRR7722053?format=xml)

### HindIII cleavage before GEM partitioning

The selected HindIII branch now shows the two separate local 5′ AGCT
ends. The cut geometry follows the R0104 specification and the paper
identifies this enzyme in its Supplementary Methods. The drawing leaves
the actual genomic site and the ends remaining after sonication open.
[HindIII specificity](https://www.neb.com/products/r0104-hindiii)

### Read 1 arm before end finishing

Figure 1a places the Read 1 priming site upstream of the GEM barcode.
The exact reverse-complement Read 1 arm observed in the matched Read 2
read-through supports the inferred fixed interval on the representative
bead primer and each independently copied fragment. The same interval
continues through recovery, end repair and local adapter ligation. The
full bead oligo order, distal P5 boundary and native ligation junction
remain open. The evidence comes from the previously reviewed read
subset of SRR7722052 and SRR7722053.

The GEM view draws each associated genomic template as its own duplex
with unresolved ends. Each random-primer copy carries its own insert.
The compatible indexed endpoint takes the barcode, UMI, insert and dA
junction from the regional adapter-ligated product. The complete
native adapters, primer contacts and selected index remain open.
