# Holo-seq

Xiao et al.(2018), *Holo-Seq: single-cell sequencing of holo-transcriptome*. Defining original: https://doi.org/10.1186/s13059-018-1553-7 .

## Source scope

🟢 Published non-manuscript PMC6193298: Results75, carrier preparation165, library Methods177–197 and capture-library primers219–233. Published Additionalfile1/MOESM1 original DOCX: FigS1 original embedded image inspected, and FigS2/S8/S13 captions; Additionalfile4/MOESM4 original DOCX: step-by-step mRNA/total/small-RNA and dual branch recipes read. Mandatory full-bundle scraper run; its library PCR primers in main Methods are for the explicitly captured/re-amplified directional library branch, not automatically every Holo-seq branch. Supplementary expression workbooks and Additionalfile5 remain unreviewed. One capped source-reading pass only.

## Carrier and physical material

🟢 T7-transcribed carrier RNA supports low-input recovery. Source preparation digests template DNA with DNaseI before RNA purification. The source mixes poly(A)-negative/positive carrier species and supplies a separate25nt5′phosphorylated small-RNA carrier. FigS1 shows artificial DNA transcription templates with repeated NotI recognition motifs and a separate Cas9-targeted alternative. The read image establishes the architecture, not a full base transcription of every template. Poly(A) capture in the dual branch retains mRNA on beads and small RNAs in the supernatant; these are separate physical fractions from one cell.

NotI acts on carrier-derived library DNA, not by directly deleting carrier RNA. The source acknowledges that endogenous DNA can also contain NotI sites. The local selected-cleavage helper therefore preserves both DNA pieces and original outer-adapter associations for either declared origin; it predicts no site efficiency, no universal carrier specificity and no removal before physical purification. Exact staggered ends and full adapters remain unassembled. Source cleanup retains an unquantified mixture, not perfectly carrier-free native products.

## Branch order and boundaries

🟢 The mRNA E7490/E7530 route applies USER after ligation, purifies with1×AMPure (the detailed protocol adds100ng~2kb DNA carrier), then NotI37°C2h,1×AMPure, then16cycleQ5 enrichment and0.9×AMPure. The total-RNA E7420 route uses dUTP in second-strand synthesis, ligation,1×AMPure with the late DNA carrier, NotI,1×AMPure, then USER37°C15min in the pre-PCR mixture and16cycleQ5. These USER operations are source-reported; full historical adapter/second-strand substrate and USER cleavage geometry remain unreviewed rather than supplied from a newer kit.

🟢 Small-RNA E7300 places NotI after library PCR/1.8×AMPure, followed by1×AMPure with added100ng~2kb DNA carrier. Main Methods193 reports15PCRcycles, whereas original Additionalfile4 small-RNA step-by-step protocol prints22cycles. Both are retained; branch applicability/revision is unreconciled. The graph starts after source PCR and assigns no numerical count. A graph-owned source-value comparison preserves both locations. This is not silently repaired by taking a current small-RNA kit.

The partial graph constructors represent three source-owned post-adapter/PCR branches and the actual cleanup order. Late DNA carrier is a separate structural input at the specified cleanup and does not disappear by being called a carrier. Residual carrier-derived, native and late-carrier material remains unquantified through physical selection. Full upstream library chemistry, exact historical oligos, USER processing and acquired read layout remain explicit uncovered source items. No finished schematic or absent-information claim.


## Bounded publication adjudication — 2026-10-30

🟢 The source-local selected mRNA route now includes actual cell/carrier lysis, oligo(dT) selection, fragmentation/random priming, first- and second-strand synthesis, end preparation, adaptor ligation/USER, late DNA carrier, NotI, source16-cycle indexed PCR and final cleanup. Source aliquots7.5ul,27.75ul,43ul and10ul retain explicit untransferred stocks. NotI cuts DNA rather than carrier RNA; susceptible endogenous DNA and physical digest fragments are not silently removed. The separate small-RNA15-cycle main versus22-cycle Additional4 discrepancy is not imported into mRNA.

🟡 Original required unreviewed_full_library remains uncovered: Historical E7490/E7530/E7420/E7300 polymers, upstream reactions, USER substrate topology and final read plan. The actual selected mRNA producer is extended, but whole historical polymers/USER substrate/read architecture are not assembled; no semantic narrowing or exclusion waives this obligation.

The module retains a source-qualified private producer graph and a page renderer, but its normal publication gate remains false. The page is not promoted or generated as a valid public schematic. This is an unresolved model/source-coverage obligation, not a confirmed absence claim. No additional originals or vendor recipes were acquired in this implementation pass.

## Molecular states through carrier removal

Additional file 4 (text lines 15–42) supports separate fragmentation,
random priming, first-strand synthesis and second-strand synthesis in the
selected mRNA route. The model tracks cellular and carrier-derived
material through these transformations. After adapter ligation, USER
treatment and NotI cleavage (lines 51–77), the indexed PCR points to the
recovered carrier-removal aliquot, with both uncut and cut DNA classes
still possible. Exact adapter geometry, USER substrate structure and
primer landings remain unassigned.

NEB E7530 manual v10.1 (May 2020), §§1.6–1.7, corroborates the end-preparation temperatures and the ligation-before-USER order. The 2018 Holo-seq supplemental protocol supplies its own adaptor dilution and reaction volumes. The exact study adaptor stock remains unresolved. [NEB E7530 manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7530.pdf?hash=ADE32B2F124ADC2587869B2DAAF1094F&rev=071d46347b5c4d1aa116f27abd8f1d22).

## Local NotI cleavage in the mammalian mRNA route

The published article's carrier-design Results and single-cell mRNA Methods,
Additional File 1 Fig. S1, and the Additional File 4 mRNA recipe identify NotI
sites in the transcribed carrier and place digestion after adaptor ligation.
At one internal susceptible site, the private workflow draws both immediate
DNA products with their computed four-base 5′ overhangs. The cleavage
coordinates come from NEB's NotI recognition-site chart. Neighboring
carrier/adaptor DNA and cut positions across the library remain unassigned.
The reference fragments remain in the digest mixture until purification. The
subsequent bead-recovered material carries no claim about which exact fragments
were recovered. [NEB recognition-site chart](https://www.neb.com/en-us/tools-and-resources/selection-charts/alphabetized-list-of-recognition-specificities)

## Conditional mRNA adaptor and USER geometry

Additional File 4's mRNA end-preparation, ligation and USER sections
supply the study's reaction order and quantities. The archived E7530
v10.1 guide gives the compatible end-preparation and adaptor/USER
workflow. The older NEB E7335 oligo manual, v3.1 (April 2016), names
E7530 as compatible, depicts dA-tailed DNA joined to a dT loop adaptor
in Figure 1, and specifies the E7337A adaptor on p. 5. The listed
5′ phosphate, internal dU and terminal phosphorothioate dT match the
reference hairpin used here. The exact oligo pack and lot used by
Holo-seq remain unassigned. [NEB E7335 v3.1 manual](https://manualzz.com/doc/23807359/new-england-biolabs-nebnext-multiplex-oligos-for-illumina...)

The private mRNA graph shows an inferred dA-tailed cDNA and the
conditional E7337A product at one end after USER. The model checks the
paired stem and A:T junction and retains both covalent insert–adaptor
connections with the opened arms. This reference depends on the named
study adaptor having the documented E7337A geometry. The sample-specific
stock, relative populations, native PCR substrate and complete read
geometry remain open. No public sequencing reads were sampled.

## Conditional hairpin ligation before USER

Additional file 4 uses NEBNext E7530 for the selected mRNA route and
places USER after adaptor ligation. The compatible April 2016 E7335 guide's
Figure 1 and E7337A specification show a phosphorylated hairpin with
a terminal dT and an internal dU. The private page now shows the
reference dA/dT geometry, the sealed intermediate, and the opened
adaptor view. The specific adaptor and index orders used in the study,
final PCR contacts and read layout remain unresolved.
[NEBNext E7335 guide](https://manualzz.com/doc/23807359/new-england-biolabs-nebnext-multiplex-oligos-for-illumina...)

### RNA recovery after fragmentation and priming

Additional file 4 (text lines 15–24) elutes the captured RNA in the random
primer mix and transfers 7.5 µL of fragmented, primed RNA into reverse
transcription. The compatible E7530 v10.1 manual (§§1.2.37–1.2.39,
May 2020) corroborates the physical handoff: magnetically separate the
beads after heated elution and transfer the RNA supernatant. The graph
keeps the bead fraction separate and uses the study's volumes. The
random primers enter with the elution mix and remain in the reaction
during priming.

### Universal PCR primer contact in the selected mRNA route

The April 2016 NEB E7335 guide (v3.1, pp. 7–8) prints the E6861A
Universal PCR Primer and the E7335 index primers. The universal primer's
3′ tract pairs across the insert-terminal dA and the 12-base E7337A
reference adaptor stem after USER opening.
The index primers share that terminal tract. The local match therefore
leaves primer assignment and native occupancy unresolved. Main Methods
and Additional file 4 name the E7490/E7530 kits for the mRNA route.
E7420 and E7300 apply to the separately described total-RNA and
small-RNA routes.
[NEBNext E7335 guide](https://manualzz.com/doc/23807359/new-england-biolabs-nebnext-multiplex-oligos-for-illumina...)

### Opened adaptor through carrier removal

Additional file 4 orders USER opening before the first cleanup, then
NotI digestion and a second cleanup before PCR. The reference cDNA with
a USER-opened adaptor follows that route as an intact molecule when it
has no susceptible NotI site. The separate NotI view shows what happens
at a susceptible site. The recovered mixture and actual study adaptor
remain open.
[Published article and Additional file 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC6193298/)

🟢 Additional file 4 ends the selected mRNA recipe with 0.9× AMPure XP cleanup of the indexed PCR product. The recovered library is the acquisition input shown in the schematic. The source does not establish a separate loading aliquot, loading volume or study-specific primer placement for this branch.

### Indexed mRNA library product and acquisition scope

Additional file 4 (mRNA route, PCR Enrichment) reports sixteen-cycle
indexed amplification followed by 0.9× AMPure cleanup. The model carries
a representative amplified duplex with symbolic terminal regions through
that cleanup. Historical primer and index identities remain open. The
defining article points to CRA001133 and CRA001131. The archive pages
were not reachable during this pass, so a matched mRNA run layout could
not be established from their metadata. No reads were sampled.

Additional file 2 contains mouse and human NotI-site inventories, mapping statistics and cost calculations. Additional file 3 contains transcript and expression analyses, including HCC results. Additional file 5 records the authors’ exchange about possible native cDNA cleavage. The library graph uses the published Additional file 4 for the final bench procedure and continues to show susceptible cellular cDNA as an outcome.

### Checkpoint 3720 source follow-up

Published Additional file 4 routes bead-retained poly(A) RNA from the dual assay through the same mRNA library construction. NCBI RunInfo for PRJNA492821 identifies 32 human HCC mRNA runs as single-end HiSeq 2500. The first is HCC_dual_mRNA_1, SRX4732818/SRR7895276. Each averages 50 deposited bases per spot. The graph records the deposited biological read, with instrument cycles, index acquisition and the occupied primer site open. [Published detailed protocol](https://doi.org/10.1186/s13059-018-1553-7) [NCBI RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA492821)

The selected mRNA PCR now consumes the explicit sixteen-cycle program from Additional file 4. The post-PCR handoff retains a local insert–adaptor reference window copied from the preceding conditional post-NotI state. Exact historical indexed ends and occupied primer sites remain open.

The May 2020 E7530 manual identifies changes to adapter dilution in v3.0,
oligo concentrations in v4.0, and the supported multiplex kits in v5.0
and v8.0. Its tables give a comparison for the kit family. The 2018
study's procedure revision and ordered adaptor and PCR stocks remain open.
[Manufacturer E7530 v10.1, revision history](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7530.pdf?hash=DB47CB277C42E13EA3AA9492F7FFC585&rev=071d46347b5c4d1aa116f27abd8f1d22#page=32)

The selected HCC_dual_mRNA_1 record identifies SRR7895276. SRA
`Statistics/Read` shows one populated 50-base read with zero length
standard deviation in each of 1,537,461 spots. This verifies the
fixed stored length for that mRNA sample. The study's small-RNA
processing length is scoped separately. Instrument cycles, sample
index acquisition and exact occupied primer contacts remain open.
No reads were sampled.
[Official SRA archive XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR7895276&rettype=full&retmode=xml)

## The retained mRNA library in the private preview

Additional file 4 orders the mRNA preparation as adapter ligation,
USER, carrier digestion and indexed amplification. The compact view
starts at the end-prepared cDNA and follows a single conditional
adapter geometry through that route. DNA containing a susceptible
NotI site can be cut regardless of its origin. The exact SRR7895276
deposit stores a fixed 50-base mRNA read per spot. The archive's stored
length does not establish a native sequencing recipe, occupied primer
or index acquisition.

## Inferred NEBNext indexed mRNA library (2026-12-20)

🟡 Under the 2026-12-20 rule for standard vendor chemistry, the mRNA route now carries
the USER-opened NEBNext adaptor arms into an exact PCR: the NEBNext Universal PCR
Primer anneals to the Read 1 arm and an E7335-type Index (i7) primer
(P7–six-base index–Read 2 primer) to the Read 2 arm, giving a P5…P7 single-index
library read by the standard Read 1 primer. Additional file 4 names the "20 fold
Diluted NEBNext Adaptor", USER, "Index Primer/i7 Primer" and "Universal PCR Primer/i5
Primer" without sequences. Supporting evidence: the article's captured-sequencing
variant prints an indexed P7 primer `CAAGCAGAAGACGGCATACGAGATNNNNNNGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT`
identical in form to the drawn index primer (checked by the self-test). The i7/i5
naming also fits NEB dual-index sets, which would add an i5 index next to P5; the
study index members, the index family, index-read cycles and lane loading remain
unassigned. SRR7895276 stores single-end 50-base reads.
