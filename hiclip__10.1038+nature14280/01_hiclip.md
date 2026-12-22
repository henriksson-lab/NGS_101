# hiCLIP

Defining original: https://doi.org/10.1038/nature14280

Sugimoto et al.(2015), *hiCLIP reveals the in vivo atlas of mRNA secondary structures recognized by Staufen1*.

## Source identity and capped scope

🟢 `nature14280_PMC4376666.xml.txt` explicitly identifies an accepted author manuscript (provenance44), not the VOR. Read Introduction46–48 and detailed hiCLIP Methods104–174, sequencing206 and barcode-processing240/290, including source oligos and complete downstream outline. Associated original `Guide.docx` opening source-file inventory and `Note.docx` opening discussion/identity were inspected. The latter contains embedded reference-code noise; it was not a complete linked-source review. Original publisher supplement mirrors arrived later and are deferred under the three-original cap. Final published procedure applicability remains unverified; manuscript detail is used explicitly as manuscript-qualified evidence, not silently promoted to VOR.

Preliminary2026-10-28 fetched files were unread before pause. Resumed2026-10-29 pass inspected actual originals and ran the mandatory full-bundle scraper, checking modified adapter and RT-primer hits in Methods104/164. No absence claim or independent second pass.

## Ordered nucleotide/adapter chemistry

🟢 AdaptorA as written: `/5Phos/rArGrArUrCrGrGrArArGrArGrCrGrGrUrUrCrArG/3ddC/`. Its body is20RNA nucleotides; terminal ddC is an additional blocked cytidine nucleotide, not a non-nucleotide spacer. AdaptorB: `/5Phos/rCrUrGrUrArGrGrCrArCrArUrArCrArArUrG/3Phos/`,19RNA nucleotides with a3′phosphate block, no extra terminal nucleotide. Source Mth RNA ligase/ATP preadenylates both5′ends, followed by PAGE purification.

🟢 After capture and3′dephosphorylation of RNA, source T4RNA ligase2 truncatedK227Q attaches preadenylated A/B donors to RNA3′OH. The source's nominal50% hetero-adapter fraction explicitly assumes perfect/random ligation and is not treated as measured recovery. The local graph follows the selected A/B-bearing class with residual classes unquantified.

T4PNK plus ATP then phosphorylates RNA5′ends and removes B's3′phosphate; it does not restore an OH to A's ddC. After physical washes, source T4RNA ligase1 joins B3′OH to the other RNA5′phosphate. Conditional order is RNAarm1–B–RNAarm2–A. The constructor requires B already attached at5′and deblocked at3′; it preserves both RNA arms, the bridging linker and terminal A ddC through joining. Exact3D stem geometry and fractions remain unassembled. Free adapters/material remain in the reaction until actual source bead washes.

## RT, identifiers and remaining boundary

🟢 High-RNase RT primer `/5Phos/NNTATTNNNAGATCGGAAGAGCGTCGTGGATCCTGAACCGC`; other local sample barcodes AACC, CGCC, GTGG. Methods240 identifies random read positions1–2 and7–9 versus experimental positions3–6; Methods290 uses matching random barcodes to remove PCR duplicates. Accordingly the two random windows form a composite identifier with distinct stable partIDs and a shared group; the intervening4bases are a separate inline sample barcode. A source-qualified computed alignment shows the RT3′nine-base seed pairing inside A's RNA body before the terminal ddC; the5′primer tail is unpaired at the adjacent ddC. This is a local alignment relation, not a general RT-binding/efficiency predictor; terminal ddC is retained on the original RNA template.

🟢 Methods lines 128–132 and Extended Data Fig. 1a establish the selected A/B route. After PNK treatment, the schematic shows adapter B’s restored 3′ hydroxyl, the other RNA arm’s 5′ phosphate and adapter A’s retained ddC. The second-ligation panel marks the two single-strand reacting ends on the same bead-retained material. The separate hybrid product marks the sealed B–RNA junction. The RNA pairing register and three-dimensional arrangement remain open.

🟢 Source Methods160–174: protease release from selected RNP membrane region; SSIII; frequent crosslink-associated truncation; NaOH RNA hydrolysis; ethanol and100–300nt cDNA selection; CircLigaseII60°C1h; Cut_oligo `GTTCAGGATCCACGACGCTCTTCAAAA`/BamHI reopening; source P5/P3 PCR primers and24cycles. These downstream steps are recorded but not assembled into the prefix graph. No iCLIP module is imported merely because the circle/BamHI design resembles it. The ribosome-profiling/mRNA-seq branches in this paper do not supply missing hiCLIP chemistry.

🟢 Methods206 reports MiSeq ReagentKitv2(300cycle), acquired196cycles for hiCLIP. The50cycle HiSeq statement applies to separate ribosome/mRNA-seq branches; it is not substituted here.

Graph boundary: upstream capture/workup, stringent purification, proteolysis/RT/hydrolysis, cDNA circle/cut/PCR and final sequencing geometry remain unassembled, alongside VOR procedural reconciliation. No finished schematic.

## Component lineage

Introduction46 explicitly compares direct-arm CLASH ligation with hiCLIP's inserted bridge strategy: candidate CLASH→hiCLIP is a strategy refinement, not complete recipe inheritance. Main Methods calls denaturing purification adapted from Kiel etal.ref31 and iCLIP protocolsref19/32; exact editions/components require independent predecessor review before an import/registry claim. Shared RT motifs or matching primers alone do not establish ancestry.

## Bounded unlinked-page adjudication: source/model scope retained

The 30 October 2026 read-only pass revisited only the existing associated
accepted manuscript's detailed Methods 104–174 and sequencing paragraph 206.
No additional original, publisher retry, vendor source or reference was opened.
The required `unreviewed_final_vor` source item remains unresolved; this pass
did not establish a new version-of-record access failure. Its applicability
is unperformed source/version scope, not a claim of missing disclosure.

The present six-step adapter-gating graph still omits the actual adapter factory,
cell/capture preparation, urea denaturation and second immunoprecipitation,
20% radiolabel allocation/recombination with the other 80%, membrane selection,
proteinase extraction, RT/hydrolysis, cDNA size selection, circularization,
BamHI and PCR producer path. Those actual preparation and physical-fate
obligations cannot be excluded merely to qualify a coarse RNA endpoint.

The second-ligation paragraph states a 20 µl added mixture but lists component
volumes totaling 100 µl. A possible bulk-stock versus aliquot interpretation
remains unassigned here; neither normalization nor a publication-error claim is
justified by that referent alone. The later source 11 µl cDNA stock contributes
5 µl to PCR, with 6 µl nominal untransferred stock. The 24-cycle hiCLIP PCR and
MiSeq 196-cycle report must remain distinct from the separate ribosome/mRNA
protocol's modifications and cycles. The model is unchanged and remains a
private source-qualified prefix, with no accepted absence claim.


## Publication readiness

The high-RNase human STAU1 preview now follows the washed hybrid RNA into the source-reported downstream library path. It records RNA recovery, Rt15clip priming, RNA hydrolysis, denaturing-gel cDNA selection, CircLigase II treatment, Cut_oligo/BamHI reopening, precipitation, and the 5 µL PCR allocation from the 11 µL stock. The initial cDNA diagram retains the original primer-derived ends and labels the copied tract as variable. The three downstream oligos were checked against the accepted manuscript. The sequencing endpoint records the reported MiSeq kit and cycle count without assigning an exact read mask.

The detailed version-of-record procedures were not recovered from the publisher route in this pass. Upstream capture and adapter preparation, the intervening radiolabel and stringent purification populations, and exact circle, linearization, PCR, and sequencing geometries remain open. The combined recovery boundary in the preview does not resolve those physical allocations. The later protocol article is a distinct revision and was not substituted. [Publisher article](https://doi.org/10.1038/nature14280) · [Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC4376666/)

### Stringent purification follow-up

🟢 The associated author manuscript Methods lines 134–158 establish release
from the original beads during urea denaturation, capture on fresh anti-FLAG
beads, a separate radiolabelling aliquot and its recombination with the
remaining beads. The graph now tracks those two portions and the successive
physical recoveries through electrophoresis, excision from the transferred
membrane, proteolysis and RNA extraction. Off-target populations and molecular
recovery are unquantified. The corresponding publisher procedure and the cited
Kiel/iCLIP purification scope remain open. No public sequencing reads were
analyzed.

### BamHI-site oligo

The associated manuscript prints both Rt15clip and Cut_oligo in
Methods 164 and 170. Cut_oligo's 23-base core pairs to a contiguous
Rt15clip-derived interval containing the BamHI recognition site, and
the four terminal adenosines remain outside the checked pairing.
The preview draws this local contact on the cDNA circle. The complete
linearized molecules and occupied PCR sites remain unresolved.
[Associated manuscript, circularization and linearization](https://pmc.ncbi.nlm.nih.gov/articles/PMC4376666/)

The original manuscript names FastDigest BamHI FD0055. Thermo’s 2012
product sheet (MAN0012419 Rev. 9, p. 1) specifies the cut between the
first and second G of the paired recognition site. The preview now
opens the selected cDNA circle at that bond. From the new 5′ end
through the new 3′ end, the strand contains the downstream Rt15clip
sequence, the unassigned RNA-derived cDNA, the former CircLigase
junction, and the original barcode, UMI segments and upstream Rt15clip
sequence. The diagram retains this strand through ethanol recovery
and PCR aliquot allocation. Cut_oligo-fragment carryover, cDNA stops
and occupied PCR primer sites remain unassigned. The associated
manuscript is the authority for this modeled branch. The final
publisher Methods remain unverified. [Thermo FastDigest BamHI FD0055](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0012419_FastDigest_BamHI_UG.pdf)

### PCR primer overlap and iCLIP sources

The associated manuscript Methods 170–174 place a single P5Solexa/P3Solexa
mix into PCR. The graph exposes the two oligos as contributions from that
stock. In the selected reopened Rt15clip strand, the full 19-base terminal
handle is complementary to the 3′ end of P5Solexa. The private page shows
this conditional contact on the selected single strand. The terminal 14
bases of P3Solexa also match in reverse complement within that same handle,
so this comparison alone cannot establish the productive opposing contact.
Native strand classes, primer occupancy and the final library duplex remain
open. [Associated manuscript, circularization and PCR](https://pmc.ncbi.nlm.nih.gov/articles/PMC4376666/)

Reference 19 is König et al. (2010), whose Figure 1a and iCLIP analyses
Methods describe an RT primer with inversely oriented adapter regions
separated by BamHI, followed by cDNA circularization, reopening and PCR.
This establishes the design being referenced. Its experimental barcode
and GA2 acquisition belong to its own hnRNP C study. The linked
Supplementary Methods remain unread in this pass.
[Original iCLIP article](https://pmc.ncbi.nlm.nih.gov/articles/PMC3000544/)

Reference 32 is Huppertz et al. (2014), whose sections 3.8 and 3.10
describe separate iCLIP test and preparative PCR and an alternative
urea/dual anti-FLAG immunoprecipitation protocol. The defining manuscript
applies reference 32 to the separate STAU1 iCLIP comparator. The selected
hiCLIP branch uses its own stated 24-cycle amplification, and the
denaturing purification paragraph cites Kiel et al. (reference 31).
The Kiel original and the final publisher Methods remain open. No reads
were sampled.
[Huppertz et al., published article](https://edoc.mdc-berlin.de/id/eprint/21794/1/21794oa.pdf)

### BamHI stop before cDNA recovery

The [accepted manuscript, Methods, Circulization and linearization of cDNAs](https://pmc.ncbi.nlm.nih.gov/articles/PMC4376666/pdf/#page=13), places heat inactivation between BamHI digestion and ethanol precipitation. The private graph preserves the reopened cDNA mixture through this separate stop. Final published revision applicability and the complete first PCR geometry remain unresolved.

## Denaturing recapture and cDNA recovery

Kiel et al. describe hot urea/SDS denaturation before Tween-buffer dilution
and immunoprecipitation. The hiCLIP manuscript specifies its own starting
bead suspension, transfer, dilution, residual-bead clearing and FLAG–STAU1
recapture. The graph shows these as separate operations. The older Kudla
CLASH paper supplies historical context for the direct-arm ligation strategy.
[Kiel et al.](https://doi.org/10.1074/jbc.M403632200) · [Kudla et al.](https://doi.org/10.1073/pnas.1017386108)

The selected cDNA view shows the computed Rt15clip contact before RT and
retains a conditional copy of the adapter A prefix before the
unresolved RNA-derived interval. After RNA hydrolysis and neutralization,
the workflow shows pre-gel ethanol precipitation, band excision and
recovery before circularization. The published version-of-record Methods,
opposing PCR contact and full read mask remain open.

### Sequential contacts of the terminal PCR primers

The associated manuscript (PMC4376666 Methods, text lines 170–174)
specifies the BamHI-reopened substrate and the complete P5Solexa and
P3Solexa orders. On the selected linearization path, the P5Solexa
3′ end has a 19-base footprint. Extending that contact creates a
complementary strand with a 20-base P3Solexa footprint spanning the
copied Rt15clip–adapter A boundary. The schematic shows the two
successive contacts and a representative daughter duplex. Native
precursor and product populations and the exact MiSeq read mask remain open.
The publisher still serves a subscription preview for the final paper.
[Final publication](https://www.nature.com/articles/nature14280)

## Conditional standard sequencing-primer contact

Illumina *Adapter Sequences* 1000000002694 v11, p. 45, lists the 33-base PE
Read 1 sequencing oligo alongside the same PE PCR primer bodies printed in
the associated hiCLIP manuscript Methods line 174. The full sequencing
oligo pairs on the selected daughter duplex. That modeled register reads a
three-base random window before the four-base sample barcode, while the
associated manuscript line 240 reports a two-base random window before
the sample barcode in the processed reads. This is a difference between the
conditional molecule and the manuscript's read description. The local
pairing leaves the study sequencing start, loaded oligo, and acquisition
layout open.
[Illumina oligonucleotide table, p. 45](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/media/documents/2019-illumina-adapter-sequences-1000000002694-11.pdf#page=45)

## RNA phase transfer and denaturing gel input

The accepted manuscript's “RNA isolation” section specifies urea-buffer treatment of the membrane digest, transfer of the supernatant, and acid phenol–chloroform extraction before RNA precipitation. The working diagram now carries the aqueous RNA phase into precipitation, with the resuspended pellet supplying reverse transcription. The later TBE–urea heat treatment is shown before cDNA band selection. The published Supplementary Information discusses the purpose of the bridging adaptor. It does not provide these workup sections. The publisher PDF still redirected to a subscription preview, the MDC institutional record provided metadata, and the Max Planck teaching PDF reproduced the published introductory page without the online Methods. The final-version Methods and acquisition remain open. No reads were sampled. [Accepted manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC4376666/) · [Published record and supplementary material](https://www.nature.com/articles/nature14280) · [MDC record](https://edoc.mdc-berlin.de/id/eprint/21801/)

### Deposited protocol and acquisition metadata

The E-MTAB-2937 submitter description for the HEK293 STAU1 experiment
reprints both P5Solexa and P3Solexa ordered polymers, confirming those
orders independently of the associated manuscript. It lists HiSeq 2500
at study level, while manuscript High-throughput DNA sequencing (line
206) names MiSeq and 196 cycles for the hiCLIP library. Study-level
metadata does not settle the sample-level platform or read mask. The
ArrayExpress SDRF response could not be opened during this pass. Final
version-of-record Methods applicability remains open. No reads were sampled.
[E-MTAB-2937 indexed submitter description](https://www.omicsdi.org/dataset/biostudies-arrayexpress/E-MTAB-2937)

The accepted manuscript distinguishes separately added water from the named AccuPrime SuperMix 1. The graph exposes the catalytic and supporting components as views of that single SuperMix. Published Supplementary Tables 1 and 2 contain mapping statistics and target-duplex annotations, respectively. Neither supplies the original reagent formulation or acquired read mask.

The submitted ArrayExpress sample table pairs the HEK293 hiCLIP library LUs27 with ERX562029 and ERR605257 and records a single-read layout. The distinct iCLIP library maps to ERR605258. The selected run’s instrument cycles and the apparent instrument discrepancy with the manuscript remain open. [ArrayExpress sample table](https://www.ebi.ac.uk/biostudies/files/E-MTAB-2937/E-MTAB-2937.sdrf.txt)

The ERR605257 experiment-package XML names the uploaded file `LUs27_196.fq.gz`. Its first read has 7,984,640 observations, mean length 196 and standard deviation zero. A second statistics entry has zero observations. The deposit therefore contains one fixed 196-base read per spot. The archive instrument field remains HiSeq 2500, while the associated manuscript reports MiSeq and 196 cycles. The instrument discrepancy, index acquisition and version-of-record applicability remain open. [ERR605257 record](https://www.ncbi.nlm.nih.gov/sra/ERR605257)

## Cut oligo annealing preparation

The accepted manuscript's circularization and linearization section adds the Cut_oligo in water and FastDigest buffer and cools it gradually before adding BamHI. The annealing step now has its own condition input, separate from the restriction enzyme. The accepted-manuscript scope remains conditional pending access to the version of record.
[Accepted manuscript, p. 13](https://pmc.ncbi.nlm.nih.gov/articles/PMC4376666/pdf/#page=13)

## Circularization mixture

The accepted manuscript, p. 13, lists MnCl₂, CircLigase buffer II and water alongside CircLigase II when the selected cDNA pellet is resuspended for ligation. The graph identifies the cofactor and buffer contributions separately. The version-of-record coverage remains open.
[Accepted manuscript, p. 13](https://pmc.ncbi.nlm.nih.gov/articles/PMC4376666/pdf/#page=13)

## Original read length and opposing RNase labels

The 2017 protocol's accepted version explicitly names the original LUs27_196 FASTQ and ERR605257, corroborating the original 196-base acquisition. Its demultiplexing example labels read GGTT high RNase and AATA low RNase. The 2015 accepted manuscript's ordered primers assign TATT to high RNase and AACC to low RNase, corresponding to read AATA and GGTT, respectively. The private graph preserves its 2015 order and displays the unresolved label conflict. No reads were examined.
[2015 accepted manuscript, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4376666/pdf/#page=12) · [2017 accepted protocol, steps 119 and 122–124](https://discovery.ucl.ac.uk/id/eprint/1543857/1/Ule_2017%20Sugimoto%20for%20UCL%20discovery.pdf#page=43)

## Cited iCLIP assembly and 2015 publication access

The publisher’s Extended Data Fig. 1 caption points to König et al. 2010 for the iCLIP-derived conversion and sequencing steps. That original’s Methods confirm the inverse-adapter arrangement, circularization, restriction-site oligo and BamHI reopening. They describe a different barcode structure and GA2 run, so they cannot settle the hiCLIP high/low assignment or native read start. The Nature PDF request still returned a publisher landing page without the online Methods. The original STAU1 author repository explains its demultiplexing scope, but the analysis source itself could not be inspected in this pass.
[Publisher Extended Data Fig. 1](https://www.nature.com/articles/nature14280#Fig5) · [König et al. 2010 Methods](https://file.biolab.si/papers/2010-Konig-NatStuctMolBiol.pdf#page=8) · [Author repository](https://github.com/ulelab/STAU1_hiCLIP)

## Later protocol endpoint after amplification

The 2017 protocol accepted manuscript, steps 111–113, separates a post-PCR gel aliquot from the material retained for AMPure XP cleanup. The preview now represents this as a conditional library recovery, preserving the selected duplex through cleanup. The 2015 version-of-record procedure and exact native acquisition remain open.
[Later protocol, steps 111–113](https://discovery.ucl.ac.uk/id/eprint/1543857/1/Ule_2017%20Sugimoto%20for%20UCL%20discovery.pdf#page=42)

## What counts as a sequenced duplex

The associated 2015 manuscript, “Sequence processing and mapping of
reads,” assigns the experimental barcode to bases 3–6 and the split UMI
to bases 1–2 and 7–9 of Read 1. Its classification of trimmed reads requires
one internal Adapter B and at least 17 nucleotides for each arm. The two
arms are aligned separately. The readout shows a representative final
duplex with that internal junction. The archive's instrument discrepancy
and the 2015 versus 2017 barcode-label discrepancy remain visible. Exact
version-of-record preparation details and separate instrument index
acquisition remain open.

## Published version of record, 2026-12-20

The user supplied the Nature article (`user_hiclip_nature14280.pdf`) and
MOESM48 (byte-identical to the copy already read). 🟢 The published Methods
print adaptor A, adaptor B, Rt15clip (with Rt1clip, Rt5clip and Rt12clip),
Cut_oligo, P5Solexa and P3Solexa exactly as in the accepted manuscript. The
100–300 nt cDNA window, CircLigase II, Cut_oligo/BamHI reopening, the 5 µL
of 11 µL PCR allocation, 24 AccuPrime cycles and MiSeq v2 (MS-102-2002)
196 cycles also match. Extended Data Fig. 1a step 6 points to the iCLIP
design of König et al. 2010, already reviewed; the hiCLIP Methods give their
own oligos and conditions. [Published article](https://doi.org/10.1038/nature14280)

🟡 P5Solexa pairs to the 19-base terminal handle of the reopened strand and
P3Solexa's 3′ 20 bases pair to the copy across the Rt15clip–adapter A
boundary. P5Solexa contains the whole TruSeq Read 1 primer site, so the
schematic draws the standard MiSeq Read 1 primer as inferred (standard
vendor chemistry). From that start, Read 1 gives random bases 1–2, the
experimental barcode at 3–6 and random bases 7–9, then the RNA arm, Adapter B
and the second arm, ending in adapter A. That matches the published
read-processing section and its cutadapt adapter sequences. No index read is
reported.

The post-PCR handling before sequencing is not described in the published
Methods. The instrument of the ERR605257 deposit (HiSeq 2500) differs from
the published MiSeq setting, and the 2017 protocol swaps the high/low-RNase
barcode labels. Both conflicts remain declared on the page. The
`unreviewed_final_vor` hold is discharged.
