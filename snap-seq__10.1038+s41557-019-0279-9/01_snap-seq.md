# snAP-seq

Defining DOI: https://doi.org/10.1038/s41557-019-0279-9

Liu et al. (2019), Sequencing abasic sites in DNA at single-nucleotide resolution.

## Source scope

🟢 Associated accepted author manuscript PMC6589398, chemistry/assay rationale and Figures1–2, Methods105–115. Publisher Supplementary Information MOESM1, custom-adapter generation196–200, genomic extraction240–245, oligo Table1 around635–665 and caption713, synthetic N10 control/deduplication282–284/1241–1251. Publisher SI is used rather than the separately cached associated supplement; no version equivalence is presumed. Full VOR comparison remains pending.

## Selected native HeLa AP route

1. 🟢 Extract source HeLa genomic DNA and sonicate around450bp (publisher SI). Treat with hydrazino-iso-Pictet–Spengler probe1,10mM,40mMNaPi pH7.4, room temperature2h; spin-column purify. Perform CuAAC with CuBr/THPTA/biotin-PEG3-azide37°C2h; filter/wash/elute. Source AP and competing reacted aldehyde classes remain distinct; no perfect conversion/selectivity is assumed.
2. 🟢 Use NEBNextUltraII preparation with the source customP7 adapter replacing the kit adapter. Treat with SAP37°C30min, AMPure-purify. Historical kit end-processing details and full duplex assembly are not substituted from another protocol.
3. 🟢 Prewash streptavidin beads, add poly(dI:dC) blocker to ligated DNA and capture15min; wash6times. Room-temperature100mMNaOH10min removes complementary strands; a further alkali wash and3buffer washes follow. DNA blocker and complementary-strand fractions are not covalently joined to the captured strand or treated as enzymatically destroyed.
4. 🟢 HOT100mMNaOH70°C15min cleaves at tagged AP sites and releases truncated DNA with5′ phosphate; quench immediately with Tris. This target fragment is not the complementary-strand eluate from the previous step, and its missing AP/tag region is not drawn as a retained adduct in the sequenced molecule.
5. 🟢 Fresh PREWASHED streptavidin beads plus blocker capture still-biotinylated off-target material, including reacted5-fU. KEEP the supernatant containing AP-cleavage products and purify with the modified Zymo ssDNA protocol. Second capture enriches the unbound product, rather than retaining the biotin fraction again. No complete background removal is claimed.
6. 🟢 Prime with sourceP7, denature95°C1min, anneal65°C30s, hold37°C30min then add Klenow(exo−). Clean dsDNA, ligate customP5 at20°C30min, AMPure-clean, Q5PCR, quantify, MiSeq orNextSeq. Exact run/cycle layout and complete final product remain unassembled.

## Oligos and branch limits

P7 top/extension primer as written: Me-GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT. P7 bottom: p-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC-NNNNNN-ATCTCGTATGCCGTCTTCTGCTTG-spacerC3; the source explicitly calls N6 the TruSeqLT index. Me is preserved as printed; detailed terminal chemistry is not guessed. P5 top as printed: GAATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT; P5 bottom: p-GATCGGAAGAGCG. The leadingG in the P5top is retained, not silently changed to the amplification primer. ForwardPCR: AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGA. ReversePCR: CAAGCAGAAGACGGCATACGAGAT.

The source's synthetic5-hmU controls contain randomizedN10 blocks used to deduplicate CONTROL molecules; no genomic UMI is imported from them. SMUG1/UNG pretreatment routes and TruSeq-indexed input libraries are separate branches, not part of this selected native-AP enrichment graph.

The private model keeps chemical classes, both capture directions, tagged off-target material and physical blocker/reagent carryover explicit. Full atom-level probe/adduct structures, exact adapter/strand assembly and linked historical kit documents remain deferred; no confirmed absence or finished marker is asserted.

## Bounded physical-inventory corrections; required assembly hold retained

The closed-source implementation preserves the selected native AP route and the
original `vor_and_kit_assembly` obligation. It now declares HIPS probe, CuBr
catalyst, THPTA and biotin-PEG3-azide as physical molecular contributions, rather
than hiding them all in conditions. The extension nucleotide/buffer inputs and
components of the actual Blunt/TA and Q5 prepared master stocks are explicit.
They are same-stock components, not extra independently added doses. Actual
KAPA library-quantification material, loading allocation and untransferred
library stock are separate physical fates.

Fourteen focused checks, private build, source guard and pairing pass. These
corrections do not reconstruct the historical kit ends, Me terminal chemistry,
full adapter/genomic strand arrangement or acquired run layout. The normal
gate still lacks a sequencing terminal and retains the unaccounted broad source
item. It is not covered by an opaque kit or final-library label, excluded, or
renamed to match the partial product. The page remains private with no completion
marker. No new source, VOR access failure or accepted absence claim was added.

## Bounded custom-adapter and endpoint review — 2026-12-03

Published supplementary adapter-generation methods and Table 1 establish
annealing of the written P5 and P7 strands. Their antiparallel overlaps each
leave one 3′ dT on the top strand next to the phosphorylated bottom strand's
5′ end. The graph derives both adapter ends from the published sequences.
P5 annealing is an explicit preparation before ligation. The exact Klenow
product end, historical kit-prepared substrate end and sealed junctions
remain open. The protocol does not assign a chemical identity to the P7
`Me` notation. Supplementary Figure 13 reports possibly dimer-derived
bands in the amplified reaction, so successful adapter assembly does not
imply a pure product. [Publisher supplementary information](https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41557-019-0279-9/MediaObjects/41557_2019_279_MOESM1_ESM.pdf)

The deposited author manuscript Methods specifies the sequencing handoff
to MiSeq or NextSeq. The supplement documents 3′ read-adapter trimming and
a downstream R1-based analysis, but the reviewed sections do not establish
the complete run and index-cycle layout. The NEB E7645/E7103 manual located
during this pass describes the kit-family end repair and dA-tailing.
Its study-era applicability remains open. The final publication's full
procedural comparison and linked kit versions remain required. No reads
were sampled. [Author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC6589398/)

## Ultra II end-prep follow-up — 2026-12-04

The author manuscript Methods, “P7 adapter ligation,” uses the NEBNext Ultra II
DNA library preparation kit and replaces its adapter with custom P7. NEB's
2015 Ultra II protocol video and its written protocol, “End Prep,” describe a
single reaction that repairs the DNA ends, phosphorylates them and adds
opposed 3′ dA overhangs. The schematic now shows the resulting genomic duplex
with unknown internal sequence and the inferred end geometry before the
published custom 3′ dT adapter joins. The kit-family evidence does not establish
the study's exact kit revision, ligation occupancy or later strand arrangement.
The version of record and full end-to-end assembly remain open.
[Manufacturer protocol and transcript](https://www.neb.com/en-us/tools-and-resources/video-library/nebnext-ultra-ii-dna-library-prep-protocol)
[2015 manufacturer video](https://www.youtube.com/watch?v=C7juaX5WP1o)

## HeLa paired-end endpoint and conditional PCR contact

Published Supplementary Table 4 (printed page 15) reports raw and aligned
R1+R2 counts for the native HeLa snAP libraries, including all four
control-siRNA enrichments. The graph now declares both acquired reads.
The separate sequencing-data processing section uses R1 for strand-resolved
coverage. Read lengths, physical primer landing and index cycles remain open.

Supplementary Table 1 also supplies the P7-bottom strand and reverse PCR
primer orders. The private page shows their exact local complementarity,
including the adjacent six-base sample index outside the primer contact and
the adapter's terminal C3 spacer. This reference contact is conditional on
retention and accessibility of that P7 interval in the actual PCR precursor.
The full ligated product and native PCR occupancy still need source-backed
assembly. The publisher page provided the article identity but the full
Methods were inaccessible on the checked route. No public reads were sampled.
[Published supplementary information, Tables 1 and 4](https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41557-019-0279-9/MediaObjects/41557_2019_279_MOESM1_ESM.pdf)


## P7 priming before Klenow addition

The primer-extension Methods describe a heat and annealing program with
P7, dNTPs and NEBuffer 2. Klenow is added only after the 37 °C hold.
The schematic tracks the primed preparation into extension and keeps the
Table 1 Me-tagged P7 primer at the 5′ end of the new strand. The complete
native primer footprint, copied genomic interval and timing after enzyme
addition remain unresolved.


## AP-facing P5 ligation contact

Figure 2c depicts an A at the AP-facing end of the new P7-initiated
strand, opposite the AP-derived phosphate on the original strand.
Publisher Supplementary Table 1 supplies the custom P5 strands and
their 3′ dT overhang. The private page relates those two depicted
terminal bases in a local ligation-ready view. The mechanism that
installs the A and the complete sealed junction remain unresolved.

## AP-facing P5 seal

The associated manuscript's Results identify the exposed AP-derived
5′ phosphate as the ligation site. Figure 2c and the published
Supplementary Table 1 support a representative seal from the
P5top terminal 3′ hydroxyl to that exposed end. The private model
carries the same local product through cleanup into PCR. The
opposing backbone and the origin of the depicted terminal A
remain open, along with exact PCR and sequencing geometry.
[Published supplementary information, Table 1](https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41557-019-0279-9/MediaObjects/41557_2019_279_MOESM1_ESM.pdf)

## KAPA library quantification

The Methods report KAPA quantification after preparative Q5 PCR. The 2017 KAPA Illumina kit data sheet gives the P5- and P7-end qPCR primers. Both match the corresponding outer portions of the two published snAP-seq PCR orders, so a library carrying those complete primer-derived arms is compatible with the quantification assay. The private workflow now exposes the two kit primers and the qPCR catalyst as inputs to a separate analytical aliquot. The analytical reaction mixture and the recorded quantification signal have separate fates. The exact study kit configuration and the complete native amplicon remain open. The publisher still did not expose the version-of-record Methods through the tested route. [KAPA September 2017 data sheet, p. 2](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-Lib-Quant-ILMN_9.17-IfU_1.pdf#page=2) · [Archived accepted manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC6589398/)

### Post-ligation DNA entering Q5 PCR

The associated manuscript's P5 adapter ligation Methods specify
AMPure XP retention followed by elution in Tris–HCl at pH 7.4.
The schematic now carries the eluted P5-bearing DNA into Q5
amplification and records the separated bead fraction. The exact
native junctions and study-specific library geometry remain open.
[Associated manuscript, P5 adapter ligation Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6589398/)

### Deposited HeLa control-siRNA read layout

The ArrayExpress sample table matches the four HeLa control-siRNA
snAP enrichments to ERR2777659–ERR2777662. It reports 150 bases per
spot with the second read starting at base 76. ENA reports paired
NextSeq 500 acquisition for all four runs. The graph therefore gives
75 bases per deposited mate for this branch. Instrument cycle masks,
native primer sites and physical index acquisition remain open.
No reads were sampled.
[ArrayExpress sample table](https://www.ebi.ac.uk/biostudies/files/E-MTAB-7152/E-MTAB-7152.sdrf.txt)
[ENA study](https://www.ebi.ac.uk/ena/browser/view/PRJEB28471)

The inferred duplex tracks the first retained genomic base immediately
after the AP site through the P5 seal and the reciprocal PCR copies.
The results place the candidate AP site one nucleotide upstream of
the aligned Read 1 start. Native primer placement and index acquisition
remain open.

### Genomic DNA allocation before labeling

Supplementary Information, DNA isolation for snAP-seq, p. 4, places Qubit 2.0 quantification after extraction and uses up to 5 µg of the quantified HeLa stock for Covaris M220 sonication to an average of 450 bp. The analytical and fragmentation portions are now separate. The modeled enrichment starts from native genomic AP sites. [Published Supplementary Information](https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41557-019-0279-9/MediaObjects/41557_2019_279_MOESM1_ESM.pdf)

### Supplies carried into delayed Klenow extension

The primer-extension Methods place the dNTPs and NEBuffer 2 in the P7
priming mixture before the 37 °C hold. The graph now traces those same
components into extension when Klenow is added. A component inventory
records their presence in one primed preparation. The complete native
primer footprint and copied ends remain open. No reads were sampled.
[Associated manuscript, Primer extension](https://pmc.ncbi.nlm.nih.gov/articles/PMC6589398/)
