# ChIP-BS-seq

Brinkman et al.(2012), *Sequential ChIP-bisulfite sequencing enables direct genome-scale investigation of chromatin and DNA methylation cross-talk*, defining DOI https://doi.org/10.1101/gr.133728.111 .

## Source scope

🟢 Published main PMC3371717, original JATS identity/version and Methods140–150, Results58–72/Fig1A, and separate validation Methods154 inspected. The manifest identifies the main as published, not an author manuscript. The mandatory bundle scraper was run again after source retrieval completed: zero oligo hits. This is not evidence that primers are unpublished. The acquired supplementary ZIP contains only figure JPG/GIF aliases; its inventory is not inspected chemical SI. Main names SupplementalTableS1 and directly points to the publisher DOI page for supplemental material; actual attachment identity remains unresolved. A candidate publisher supplement-index route returned HTTP403; no attachment filename is invented.

The initial bounded pass covered one chemistry original. Subsequent passes reviewed the primary ChIP workup and selected library precedents. The remaining delegated library sources and historical kit assignments are listed below.

## Selected preparation

🟢 The source captures H3K27me3-associated DNA by ChIP before bisulfite library preparation. The graph follows the operation order in the delegated Denissov method, with exact study-specific harvest settings unassigned. The main assay uses100ngChIP DNA. Its10ngHIGH-fraction MethylCap route is a separate source branch using an MBD capture reagent, not an antibody replacement inside the selected graph. Cell lines, histone marks and knockout comparisons are not new catalogue protocols.

T4 DNA polymerase/Klenow/PNK end repair precedes phenol:chloroform:isoamyl alcohol extraction and ethanol precipitation. Exo-minus Klenow/dATP adenylation is followed by a second organic extraction/precipitation. Preannealed ATDBio Illumina genomic adapters contain5mC in place of cytosine; T4 ligation occurs before bisulfite treatment, then another extraction/precipitation. Full adapter bodies, exact cohesive ends and junctions remain unassembled. No contemporary Illumina adapter sequence is imported on endpoint resemblance.

The source adds50ng sheared/dephosphorylated E.coliK12 carrier for size selection and bisulfite conversion. This is physically distinct carrier DNA, not a sample index, UMI, adapter or guaranteed nonsequencing contaminant. Low and high gel fractions correspond to80–280bp and280–430bp inserts. Apparent pre-PCR migration windows200–400/400–550bp differ from actual post-PCR library sizes140–340/340–490bp because of adapter structure; they are not interchangeable exact molecular lengths. Low/high preparations remain physically separate through downstream operations.

Source analytical PCR aliquots assess ligation/size. Those PCR products are not the preparative bisulfite inputs. Two successive5h EpiTect treatments follow the FFPE program, with historical kit details unresolved. Source methylated adapter cytosines, genomic modification states, possible incomplete conversion/degradation, physical uracil-containing templates and later copied DNA remain distinct; no perfect protection/conversion/recovery is assumed.

Post-conversion analytical PCR determines sample-specific preparative cycle counts; tested15/19/22 cycles are not a universal22-cycle recipe. Eight preparative reactions each take3µl from40µl converted DNA, retaining the remainder as−80°C backup. LPX1.1/LPX2.1 and PfuTurboCx are source-named, but full primer sequences/geometry remain unreviewed. MinElute PCR purification and final gel isolation follow; no carrier is newly added to the final gel, and perfect depletion of original carrier is not inferred. Analytical gel and Quant-iT assess final libraries.

## Readout, ancestry and limits

🟢 Main150 specifies GenomeAnalyzerIIx or HiSeq2000 standard36-base sequencing. Complete acquired primer/index layout and final duplex/end geometry remain unassembled. Low/high reads are combined after sequencing, a computational operation rather than premature molecular pooling. The separate Methods154 untreated/crosslinked PCR-fragment validation uses concatamerization, sonication and in-house six-base inline single-read adapters; those indexes are not assigned to the main ChIP-BS route.

The source explicitly adapts its library preparation from Smith2009 and Gu2010/2011, and ChIP from Denissov2007. Their directly cited originals are pending; no general WGBS/ChIP module is imported by resemblance. Main144 discusses5′-end acquisition when assessing end-repair fill-in, not proof that every newly synthesized base retains native methylation. Full reaction geometry and assay performance remain unresolved. The graph represents known operations and physical aliquots without finished-schema or accepted missing-information claims.

## Bounded unlinked-page adjudication (2026-10-30)

🟢 Published main144 specifies100ng captured ChIP DNA, actual T4 DNA polymerase/Klenow/PNK contributions, four dNTPs and ATP-containing ligase buffer. The graph now traces the100ng allocation from the captured preparation, separates NTs from catalysts, and exposes ATP/buffer as co-present components of the actual working buffer. A-tail dATP and ligation ATP-buffer contributions remain separate actual steps; no fresh duplicate ATP or undocumented premix is asserted. Phenol/chloroform/isoamyl-alcohol/ethanol recovery reagents are molecular contributions, not solid selection matrices.

🟢 Main148/150 diagnostic PCRs are now actual three-reaction0.3ul template collections with source LPX/NT/polymerase/buffer functional supplies and stage-specific tested cycle numbers. Their analytical outputs remain QC material. Preparative amplification explicitly allocates3ul into each of eight independent25ul reactions before amplification; its compound output is a reaction collection, not one PCR relabeled as eight. Backup follows analytical consumption and24ul preparative allocation; no numerical16ul remainder is asserted. Actual remaining volume is unassigned.

Final analytical-gel and Quant-iT allocations are separate from retained production libraries. Low/high fractions still remain physically separate through sequencing, and only reads are combined computationally afterward. The original predecessors SourceItem stays required and uncovered. Upstream ChIP, exact methylated adapters/LPX/kit geometry and independent source inventories remain unresolved; no source absence, generated coverage or endpoint-only promotion is claimed.


🟡 Each library branch now passes the retained DNA through two consecutive
bisulfite conversions before post-conversion PCR diagnostics. The model
keeps physical uracil distinct from thymine reported after copying.
Conversion occupancy and historical inter-treatment workup remain open.

## Cited ChIP recovery method

The [Denissov et al. 2007 original](https://pmc.ncbi.nlm.nih.gov/articles/PMC1852848/)
describes affinity capture, elution, cross-link reversal and DNA extraction
under “ChIP and ChIP cloning.” The ChIP-BS graph now represents capture,
subsequent release and DNA recovery separately. The ChIP-BS article
establishes the study antibody and library preparation. The predecessor's
anti-TBP reagent, sequential recapture and cloning steps are outside
the modeled route. Original methylated adapter polymers and final PCR
landing sites remain open.


## Methylated adapter ligation contact

🟢 Brinkman et al., Methods, describe dA tailing followed by ligation of
preannealed ATDBio methylated Illumina genomic adapters. The directly cited
[Smith et al. 2009 methods original](https://pmc.ncbi.nlm.nih.gov/articles/PMC2864123/)
specifies the companion adapter 3′ dT under “End Repair and Adapter Ligation
of DNA Fragments.” Its “Size Selection of Adapter-Ligated Fragments” also
describes forked methylated adapters and LPX 1.1/2.1 diagnostic PCR.

🟡 The diagram shows the inferred local dA/dT cohesive contact. The study's
ATDBio adapter orders, full sealed product and LPX primer contacts remain
open. Gu et al. 2010 and 2011 remain for follow-up review.

The original Methods excise separate low- and high-size gel slices,
then recover DNA from each using MinElute Gel Extraction. The private
schematic now follows each slice through its own extraction and
into its own diagnostic aliquot and bisulfite route.
[Defining library Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3371717/)

## Recovery after EpiTect conversion

Brinkman Methods line 150 delegates conversion to the QIAGEN procedure for DNA
isolated from FFPE samples. The period [QIAGEN EpiTect Bisulfite Handbook,
September 2009](https://abcdocz.com/doc/261396/sample-andamp%3B-assay-technologies-epitect-bisulfite-handbook),
catalogue 59104, FFPE procedure pp. 26–30, specifies binding to a spin
column, washing, desulfonation on the membrane, further washes and elution.
The graph shows those recovery stages after the second treatment for each
size fraction. The exact study handbook edition and the recovery or transfer
between the two conversion treatments remain open.

The Illumina patent US8822150B2 describes LPX-named primers in a multiplexing
design. It does not identify its SEQ ID 7 and 8 as the LPX 1.1 and 2.1 pair
named in the Brinkman Methods. Gu et al. 2011 Figure 4 is an identified
predecessor adapter diagram whose original image still needs review. Neither
reference establishes an exact ChIP-BS primer body or binding site here.

## Local seal after methylated-adapter ligation

Brinkman Methods line 144 establishes dA tailing followed by ligation to the
preannealed ATDBio adapters. Smith et al. 2009, “End Repair and Adapter
Ligation of DNA Fragments” and “Size Selection of Adapter-Ligated Fragments,”
describes the dT overhang and the forked adapter architecture. The inferred
product now shows both strand seals around one paired dA/dT junction and an
adjacent paired adapter window with unknown sequence. The distal fork,
full ATDBio orders and LPX landing remain open.

The full-issue article PDF gives the dated publisher supplemental index URL
on its final metadata page. HTTPS and HTTP retrieval of that index failed
during this pass, so the linked attachments remain uninspected.
[Publisher supplemental index](https://genome.cshlp.org/content/suppl/2012/03/30/gr.133728.111.DC1)

### Post-PCR MinElute cleanup

The defining Methods specifies the MinElute PCR Purification Kit between
preparative PCR and final gel selection. The March 2008 handbook's spin
protocol supports PB-assisted DNA retention, PE washing, and elution.
Each size fraction now follows its own retained material through this
workup. The study's handbook edition, elution buffer choice and exact
fraction recovery remain unassigned.
[QIAGEN MinElute Handbook, pp. 18–19](https://www.b2b-qiagen.com/ca/resources/download.aspx?id=fa2ed17d-a5e8-4843-80c1-3d0ea6c2287d&lang=en#page=19)

🟢 The post-conversion diagnostic gels select the lowest tested cycle count that yields visible product in the desired size window. The preparative PCR receives that decision and a distinct DNA aliquot. Diagnostic DNA remains on the analytical path.

## Post-PCR band and extracted sequencing material

The defining Methods distinguish the migration of forked adapter-ligated
preparations from that of the amplified duplexes. They report the latter
at 140–340 or 340–490 bp and describe final whole-gel SYBR Green staining
with no added carrier. Each branch now separates the final selected band
from its recovered eluate, which supplies the final QC and retained library.
The observed PCR size ranges do not establish adapter occupancy or genomic
insert recovery for every molecule.
[Published ChIP-BS-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3371717/)

### Checkpoint 3980 source follow-up

The published Methods use a stained 50 bp marker lane to mark the migration windows in the otherwise unstained preparative gel. The guide lane and positional decision now enter separate paths before the low and high slices are excised. The historical LPX primer orders and methylated ATDBio adapter geometry remain open. [Published ChIP-BS-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3371717/)

The final ChIP-BS library QC branches now carry separate aliquots through the TBE Criterion precast analytical gel and Quant-iT dsDNA HS measurements. Low and high production libraries bypass both aliquots. The original methods still delegate chromatin harvest and ChIP to Denissov et al. The attempted full-text retrieval of that source did not return procedure text. [Brinkman et al., Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3371717/) · [Denissov et al. 2007](https://doi.org/10.1038/sj.emboj.7601550)


### Checkpoint 4360

Smith et al. 2009 (PMC2864123) names the same LPX 1.1 and 2.1 Illumina primers, but the inspected text does not establish their exact orders. The low and high size fractions remain separate through submission, and the Methods combine the resulting reads in analysis.


## Selected archive metadata

For the selected HCT116 ChIP-BS preparation, GEO GSM699327 links to SRR363943. RunInfo lists a single-end Illumina Genome Analyzer IIx deposit with a 35-base mean, while the article describes a standard 36-base acquisition on Genome Analyzer IIx or HiSeq 2000. The archive aggregate does not establish when trimming occurred or how the low and high size fractions were assigned. The article says those fractions were combined after sequencing. [GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM699327) [NCBI run](https://www.ncbi.nlm.nih.gov/sra/SRR363943)

## Delegated primary ChIP recovery

The published Denissov et al. 2007 paper is available on the publisher’s
PDF route. Its primary ChIP workup elutes precipitated chromatin before
salt and heat reversal of cross-links, then recovers DNA by extraction
and precipitation. The ChIP-BS graph now preserves these separate steps
with the H3K27me3 antibody named by Brinkman. Denissov’s TBP antibody,
serial cloning workflow and exact U2OS conditions are outside this scope.
The native methylated adapter and LPX primer orders remain open. No reads
were sampled. [Denissov et al., ChIP and ChIP cloning](https://onlinelibrary.wiley.com/doi/pdfdirect/10.1038/sj.emboj.7601550) · [Brinkman et al., Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3371717/)
## HCT116 chromatin input to ChIP

The defining Methods delegates both chromatin harvesting and ChIP to Denissov
et al. 2007. Its primary ChIP section describes fixation and quenching, followed
by washing, resuspension, sonication, centrifugation and then immunocapture. The
graph uses that order for the selected HCT116 preparation and infers clarified
soluble chromatin as the retained fraction after centrifugation. The defining
study supplies the H3K27me3 antibody. Denissov’s exact settings were reported
for U2OS and anti-TBP, so this graph carries the operation order and leaves
study-specific harvest settings open. The subsequent TBP serial IP and cloning
are specific to Denissov’s assay. [Brinkman Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3371717/) · [Denissov Methods, p. 952](https://onlinelibrary.wiley.com/doi/pdfdirect/10.1038/sj.emboj.7601550#page=9)
## Reciprocal strands after bisulfite treatment

Figure 1A depicts the two converted parental strands and separate PCR product
classes. The graph shows two distinct possible surviving strands from the
previously modelled dA/dT adapter junction, with their inherited seals in
opposite directions. The displayed preparative PCR interval follows one of
these strands. The figure's separated base symbols illustrate conversion and
copying; they do not supply a continuous study adapter or genomic oligo
sequence. [Published Figure 1 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3371717/)

## Inferred legacy adapter stem and retained copied interval

Brinkman specifies preannealed Illumina Genomic DNA adapters from ATDBio
with cytosines supplied as 5mC. Smith's cited library Methods describe
the fork and its 3′ dT overhang. The vendor reference supplies the 12-base
paired stem of the legacy Genomic DNA adapter. Together these sources
support drawing that stem as an inferred sequence at the dA/dT seal.
The stem persists in the illustrated bisulfite-surviving strands. The
amplified duplex preserves the copied base identities at that seal.
ATDBio fork orders and LPX primer contacts remain open. The publisher's
DC1 supplement is still unavailable, so no reads were sampled.
[Brinkman Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3371717/)
[Smith adapter section](https://pmc.ncbi.nlm.nih.gov/articles/PMC2864123/)
[Illumina Genomic DNA oligo listing](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsgDNA.htm)

The original SRR363943 run record identifies HCT116 H3K27me3-ChIP-BS
on the Genome Analyzer IIx and reports 79,361,626 deposited reads at
35 bases each. The Methods' 36-base acquisition statement and the
assignment of the two preparative size fractions have separate scope.
[SRA run record](https://www.ncbi.nlm.nih.gov/sra/SRR363943)

## 2026-12-20 hold review: methylated adapter and LPX primers

The graph hold `predecessors` (remaining cited originals and historical kit geometry) was
reviewed against Brinkman Methods lines 144–150 and Gu et al. 2011, *Nature Protocols*
6:468 (doi:10.1038/nprot.2010.190), which Brinkman cites as a source of this preparation.

- 🟢 Brinkman: “Illumina genomic DNA adapters containing 5-methylcytosine instead of cytosine
  (ATDBio)” and “Illumina primers LPX 1.1 and 2.1”.
- 🟢 Gu 2011 Table 2 prints the ATDBio methylated standard adapter
  (top `ACACTCTTTCCCTACACGACGCTCTTCCGATCxT`, bottom `pGATcGGAAGAGcTcGTATGccGTcTTcTGcTTG`,
  every C as 5mC, x = phosphorothioate) and PCR primers LPX1.1
  (`AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCxT`) and LPX2.1
  (`CAAGCAGAAGACGGCATACGAGCTCTTCCGATCxT`). These equal the Illumina Genomic DNA adapter and
  PCR primers 1.1/2.1 (Illumina Adapter Sequences v16).
- 🟡 Applying these orders to Brinkman is inferred from the shared vendor, names and cited
  derivation. LPX2.1 is the reverse complement of the dA-joined bottom oligo, so it primes each
  separated converted strand; LPX1.1 pairs to the copied top-oligo sequence of the first copy.
  Read 1 uses the standard Illumina Genomic DNA sequencing primer (inferred).

The model now draws both sealed adapter ends, the two converted strands with protected
adapters, the LPX contacts and the final library. The hold is covered as modelled. The
publisher supplement (genome.cshlp.org DC1) is still unretrieved; its main-text pointers are
to results figures and Table S1 mapping statistics. Earlier statements here that the adapter
arms and LPX orders “remain open” are historical.
