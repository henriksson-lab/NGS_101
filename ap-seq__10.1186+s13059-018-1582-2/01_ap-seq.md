# AP-seq

Defining DOI: https://doi.org/10.1186/s13059-018-1582-2

Poetsch et al. (2018), Genomic landscape of oxidative DNA damage and repair reveals regioselective protection from mutagenesis.

## Sources inspected

🟢 Published open-access PMC6284305 main, AP-site colorimetry/AP-seq and OGG1 enrichment Methods171–179, library preparation181–183, data interpretation thereafter. Publisher Supplemental PDF MOESM1 FigureS1 was rendered and visually inspected on PDFpage2: ARP tags BOTH intact AP aldehydes and AP β-elimination intermediates (bE sites), forming biotin conjugates. Publisher Supplemental DOCX MOESM2 TableS1 identifies synthetic in-vitro pulldown/qPCR oligos; those are not the genomic library adapters. Superseded preprint request failures are excluded from active chemistry evidence and are not source blockers.

## Direct AP and OGG1-AP branches

1. 🟢 Source genomic DNA is kept cold during extraction. For directAP-seq, tag5.7µg with5mMARP inPBS37°C2h, then1.8xAMPure/two70%ethanol washes. ARP is O-(biotinylcarbazoylmethyl)hydroxylamine. The reactive site class includes AP aldehydes and β-elimination products, not a single intact sugar structure only; exact genomic site coordinates/yields are unassigned.
2. 🟢 OGG1-AP is a distinct source pretreatment: recombinantOGG1,0.1µg perµg genomicDNA,NEBbuffer2/BSA37°C1h, AMPure-purify, thenARP. Glycosylase reaction/end-product distribution is not assumed quantitative or identical for all genomic substrates. This branch contains native AP signal in addition to newly generated reactive products; it is not modeled as a perfect subtraction measurement of8-oxoG.
3. 🟢 Only AFTER tagging/cleanup, Covaris-fragment toward300bp. Reserve30µL of130µL as the matched sequencing input; this input has undergone tagging. It is not replaced with untagged genomic DNA from another method.
4. 🟢 Prewash MyOne streptavidin beads3times, resuspend2MNaCl/TE, capture genomicDNA10h at room temperature, wash3times1MNaCl/TE and resuspendTE. No antibody or strand-selective alkali elution is imported.
5. 🟢 Treat BOTH enriched material and input withPreCR. The source then AMPure-purifies input and pulldown supernatant, and recombines recovered pulldownDNA with the beads. Thus both soluble and bead-associated material are retained for library preparation; PreCR is not assumed to leave every adduct or molecule bead-bound. Exact tag/repair/end chemistry and partition remain unassembled, not claimed absent.
6. 🟢 Source KAPA kitKK8504, described as125bp paired-end ChIP-seq preparation, thenHiSeq2000 rapid/high-output runs; combine read data. Adapter/index/PCR polymers, original kit revision and exact primer geometry remain unassembled. No synthetic-controlM13 primer is substituted for genomic reagents.

## Interpretation and boundaries

Enrichment is quantified relative to the matched input over genomic bins; this is a regional damage signal, not a lesion-encoded single-base call. Computational alignment/duplicate/repeat analyses are distinct from molecular purification. The colorimetric assay is source-described as semi-quantitative and was not used to normalize sequencing. DirectAP andOGG1-AP patterns are compared with the source's caution about relative quantification and fragment distributions.

The private graph preserves tagging-before-fragmentation, both source branches, input allocation, PreCR-associated soluble/bead fractions and recombination. It cannot validate full PreCR/ARP chemistry, quantitative enrichment, exact historical library products or run/index geometry. It has an uncovered historical kit/source-assembly item and no finished marker. OG-seq appears as a comparison/reanalysis source, not evidence that its oxidative tagging/complement-release recipe is inherited. Direct reagent originals and independent review remain deferred; no missing-information claim is accepted.


## Bounded publication adjudication — 2026-10-30, batch 11

🟢 DirectAP and independent OGG1-AP genomic preparations are supported. Tagging precedes Covaris;30ul/130ul matched input and remaining100ul pulldown remain paired. PreCR-treated soluble pulldown material is purified and recombined with bead-associated material before library preparation. Lesion enrichment is regional relative to tagged input, not a lesion-specific basecall.

🟡 Original required historical_reagent_and_library_assembly remains uncovered. It explicitly requires historical PreCR/KAPA original reaction details and full library assembly. Existing originals establish actual genomic selection, PreCR handling/recombination and KAPA KK8504/HiSeqPE125 handoff, but not the required historical reaction/polymer/read assembly. A sequencing terminal or narrower label cannot satisfy this original obligation. No source acquisition attempted and no information is claimed absent.

Source scopes inspected: Published PMC6284305 main XML/PDF: Methods163–183: validation controls versus genomic preparation; ARP before shearing, tagged input, OGG1 separate branch, PreCR and pooled bead/supernatant DNA, KK8504/HiSeqPE125; Published MOESM1 PDF: Actual FigureS1 original PDFp2: intact AP and beta-elimination aldehydes with ARP oxime/biotin classes and capture diagram; Published MOESM2 DOCX: Actual document.xml TableS1 six rows; guanine/8oxoG damage controls and M13 qPCR primers, no genomic-library primer substitution.

Bounded remaining physical/model obligations: Document required historical PreCR/KAPA scope hold; retain both actual DNA fractions. The model represents ARP as the covalent tagging reagent and PreCR as an enzyme mix. Pulldown repair precedes the physical split, and both fractions continue to the recombination. OGG1 BSA is physical component, not only catalyst label. Prewashed bead stock and PreCR/KAPA supplies are currently shared across independent source branches without actual allocation/provenance. Any future extension should allocate true source branch stocks and QC/loading remainders without inventing study sample counts. Do not substitute synthetic in-vitro/qPCR TableS1 polymers for genomic KAPA library reagents. Whole library/input lesion states may remain unknown, but original required source obligation cannot be excluded.

The existing private preview and normal publication gate remain unchanged. No required source item is excluded or renamed, no unknown occupied molecule is invented, and this is not a confirmed absence claim. No source acquisition or architecture expansion was undertaken.

## KAPA library input geometry

The study names KK8504 in “Library preparation and sequencing.”
The June 2016 KAPA Hyper Prep data sheet KR0961 v5.16 identifies
KK8504 in its product table. Its Product Description and Library
Construction Protocol §1 specify a combined end-repair and A-tailing
reaction that produces a 5′-phosphorylated duplex with one 3′ dA
overhang at each end. The private model shows a representative end-prepared
duplex for both enriched and matched input DNA in both study branches.
The insert sequence and length remain unassigned. The exact study kit
lot, separately supplied adapters, amplification and index acquisition
remain open, as does the molecular distribution after PreCR treatment.
[KAPA technical data sheet, pp. 1–2 and 11](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-Hyper-Prep-Kit-1.pdf)

## KK8504 adapter-ligation boundary

The June 2016 KR0961 data sheet identifies the compatible adapter as a duplex
with a 3′ dTMP overhang and shows adapter stock added separately from the kit
ligase. Each private library branch now passes its end-prepared DNA through
an inferred ligation step with that compatible end, while preserving the
unknown adapter body and final junction. The data sheet makes amplification
optional. The study's adapter stock, post-ligation cleanup, actual use of
amplification, physical primer contacts and index acquisition remain open.
[KAPA KR0961 v5.16, pp. 2 and 11](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-Hyper-Prep-Kit-1.pdf)

The NEB M0309 product record names the M0309L package and lists the enzymes
in its repair mix. Its standard formulation and lesion-class tests leave the
historical study's reaction conditions and the fate of its ARP-bearing DNA
unresolved. No public sequencing reads were sampled.
[NEB M0309, Kit Components and Product Notes](https://www.neb.com/products/m0309-precr-repair-mix)

The streptavidin beads are washed in 1 M NaCl in TE, then suspended in 2 M NaCl in TE for DNA capture. After capture, the salt washes remove liquid from the DNA-bound beads. A separate suspension in TE feeds PreCR. The selected DNA state carries through each physical handoff. [Published AP-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6284305/).

The named KK8504 kit data sheet supports a local product with paired dA/dT adapter contacts. The schematic now shows the corresponding regional ligation boundaries in each DNA library branch. The separately supplied adapter bodies, study index members and actual sealing remain unresolved. The printed M13 oligos apply to the synthetic control assay. [KAPA KR0961 v5.16, pp. 1–2 and 11](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-Hyper-Prep-Kit-1.pdf).

🟢 KAPA Hyper Prep KR0961 v5.16 Step 3 specifies bead cleanup after ligation, before optional amplification or sequencing. The schematic now shows the recovered adapter-bearing fraction conditionally; the actual bead stock, ratios and study-specific amplification remain open.

## OGG1 reaction inputs

The published OGG1-enrichment Methods (PMC6284305 JATS line 179) name recombinant OGG1, bovine serum albumin and NEB buffer 2. The graph records BSA as a physical component of the reaction and buffer 2 as a separate condition. The subsequent AMPure recovery precedes ARP tagging. The study-specific KAPA sequencing-library assembly remains open.

## Acquisition modes and archive scope

The published Methods report HiSeq 2000 acquisition first in rapid mode and then in high-output mode. The GEO sample GSM3428222/SRX4894884 matches an untreated control input and identifies HiSeq 2000. It does not say which mode acquired that sample or specify adapter or PCR stock. The GEO extraction field also mentions antibody ChIP, so the protocol's ARP input and capture chemistry are sourced to the article Methods rather than the mixed archive description.
[Published Methods, p. 15](https://groups.oist.jp/sites/default/files/imce/u588/s13059-018-1582-2.pdf#page=15) · [GSM3428222](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3428222)

## Source follow-up

The study names PreCR M0309L for both DNA preparations. The NEB Standard Reaction Protocol identifies separately added dNTPs, NAD⁺ and ThermoPol buffer. The diagram makes these roles explicit as kit reference inputs. The exact study preparation and the chemistry of the repaired native DNA in both branches remain unresolved. [NEB protocol](https://www.neb.com/en-us/protocols/standard-reaction-protocol-for-precr-repair-mix).

The private sequence-submission view retains the regional KK8504-compatible insert seals across the unresolved finishing choice. KR0961 v5.16 pp. 10–12 places physical bead recovery before optional amplification. The study does not select full-length or stubby adapters, disclose the oligo stock, or assign the optional amplification route. [KAPA Hyper Prep data sheet](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-Hyper-Prep-Kit-1.pdf). The published guanine pulldown control remains displayed as its own annealed duplex. It has no material handoff into the native KAPA library preparation.

The Methods and GEO list HiSeq 2000 with paired 125-base reads. Illumina identifies the reported FC-401-4002 code as a 50-cycle package for HiSeq 2500 high-output SBS v4. The preview keeps the reported acquisition and displays the unresolved instrument and package assignment. Individual run records would be needed to distinguish the combined runs and resolve the index mask. [GEO GSE121005](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121005) · [Illumina high-output catalog](https://support.illumina.com/sequencing/sequencing_instruments/hiseq_2500/high-output-kits.html).

KAPA KR0961 v5.16 pp. 10–12 places optional amplification after
post-ligation bead recovery. A PCR-free library requires adapters that
already support cluster amplification and sequencing. The amplification
option requires the corresponding PCR sites, and the stock in KK8504 is for
full-length adapters. The specific study adapters and use of PCR remain open.
[KAPA Hyper Prep guide](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-Hyper-Prep-Kit-1.pdf)
### Capture bead allocation

The genomic extraction and AP-seq Methods describe washing a 120 µL stock of
capture beads and report 10 µL per sample. The graph allocates separate
prepared aliquots to the DirectAP and OGG1-AP branches before either sees
DNA. Other aliquots or remaining stock stay separate. The 10 µL statement
does not establish the resuspended volume entering either depicted branch.
The historical adapter bodies remain open and are shown without a numerical
width. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6284305/) · [Matched DirectAP GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3428234)

### DirectAP repair handoff and matched deposits

The intact AP site leaves an unpaired base opposite the abasic sugar. The private model follows the same regional genomic flanks from the PreCR-treated soluble duplex back into the preparation recombined with the retained bead fraction, then into KAPA end repair and adapter ligation. The exact base, residual tag and molecule-level outcome at the repaired lesion remain open. The recovered KR0961 v5.16 guide, steps 1–3, supports combined repair and dA tailing followed by ligation and bead recovery as a kit reference. Its standard workup does not identify the study’s adapters or its native choice of amplification versus size selection.

The matched untreated enrichment and tagged input are separately deposited HiSeq 2000 runs. SRR8066553 averages 100.28 and 100.23 bases per mate. SRR8066541 averages 100.32 and 100.33. Both have variable deposited lengths, while the article reports 125-base paired acquisition for the combined data. [Published AP-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6284305/) · [Enrichment run](https://www.ncbi.nlm.nih.gov/sra/SRR8066553) · [Input run](https://www.ncbi.nlm.nih.gov/sra/SRR8066541)

## Publication review (2026-12-20)

The `historical_reagent_and_library_assembly` hold is discharged as follows.
PreCR follows the NEB M0309 standard reaction; the study formulation
remains unassigned. KAPA KR0961 v5.16 gives the combined end repair and
dA-tailing step and the ligation of adapters carrying a 3′ dT. The
published Methods (PMC6284305 line 183) name KK8504 but not its adapters.
They report standard HiSeq paired-end sequencing with no custom primers.
Such sequencing requires the Illumina P5/Read 1 and Read 2/P7 interface.
Under the 2026-12-20 rule for standard vendor chemistry, the library is
therefore drawn as the 🟡 inferred TruSeq-family interval. The ligation
view shows the paired adapter stems, and the finished library shows P5,
the Read 1 arm, insert, the Read 2 arm, a possible sample index and P7.
The adapter vendor, the presence and member of an index, and whether the
optional KAPA amplification was used remain open. All of these are
labelled on the page.

The page declares one discrepancy (`SourceDiscrepancy`). The Methods report
125-bp paired-end reads on a HiSeq 2000 and name kit FC-401-4002. Illumina
lists that kit for the HiSeq 2500 high-output v4 chemistry. The matched
SRA runs SRR8066553 and SRR8066541 are HiSeq 2000 runs whose variable
mates average about 100 bases.

Because the ARP tagging, capture and PreCR states carry no known bases,
the open route starts at the end-prepared DNA. The damage chemistry is in
a closed disclosure above it.
