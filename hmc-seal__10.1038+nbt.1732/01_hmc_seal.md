# hmC-Seal

Defining DOI: https://doi.org/10.1038/nbt.1732

## Sources read and scope

🟢 `nbt.1732_PMC3107705.xml.txt`: Associated author manuscript NIHMS295550 identity, abstract73, Results79–95 and Fig1/2/4. Main delegates Methods to online publication. Selective azido-glucose/cyclooctyne-biotin chemistry and actual mouse genomic deep sequencing; separate HeLaHRMS and streptavidin-stop validations.

🟢 `nbt.1732_41587_2011_BFnbt1732_MOESM6_ESM.pdf.txt`: Published supplement with DOI header; synthesis26–137 and selected Fig5/7 captions180–217. Long gene/data lists not chemically reviewed. Published supplement title differs slightly from final article title, but DOI/authors/figure identity match. Synthesis/controls inspected, not a genomic library recipe.

Capped pass: at most10minutes/3originals, published supplements preferred over associated-manuscript aliases where available. No linked-reference recursion, two-reader absence audit or finished-protocol promotion.

## Source chemistry and model

🟢 The original uses T4 β-glucosyltransferase to transfer 6-azido-glucose from UDP-6-N3-Glu onto pre-existing5hmC, then copper-free click chemistry with cyclooctyne-biotin compound1. The selected chemical state is biotin-N3-5gmC: the genomic cytosine remains a cytosine nucleotide with a covalent substituent. No C→T conversion or guaranteed all-site tagging is implied. The local constructor requires caller-declared5hmC-bearing cytosines and preserves nucleotide identity; it does not label every genomic C.

🟢 Main describes sonicated100–500bp genomic DNA, biotin-affinity enrichment, multiple actual mouse-cerebellum deep-sequencing libraries and input/no-biotin controls (regular UDP-Glu). Source input and no-biotin controls are distinct experiments; this selected graph follows the chemically labeled branch and does not duplicate input DNA into it. Actual capture/recovery reagent, end preparation, adapters, amplification and raw run schedule remain unassembled because the associated main delegates online Methods. Their source-known library/acquisition boundary remains in the graph without fabricated recipe details or molecular disposal. No DTT/disulfide chemistry is borrowed from the later SMRT method.

🟢 The accessible published supplement identifies UDP-azido-glucose synthesis and selected validation controls. Its source title says “intragenic enrichment ... in mouse cerebellum” while the final article says “genome-wide distribution”; DOI10.1038/nbt.1732 and matching authors/figures establish the supplement association. This ordinary title difference is not asserted as a chemical conflict. Much of the large text extraction is data; no claim is made to have inspected every gene row or image-based oligo table. Mandatory scraper0hits is not absence evidence. The actual PMC supplement aliases remain gated, and their equivalence to the published supplement was not assumed from filename.

### Boundaries and readout

Region enrichment from fragment sequencing is not itself a single-base assay. Main's streptavidin-dependent polymerase-stop experiment is a separate proposed locus readout; it is not inserted into the actual genomic NGS library. HeLa monomeric-avidin purification followed by digestion/HPLC/HRMS is also separate and does not establish the exact mouse NGS capture/recovery recipe. No selective cleavage, ideal purification, universal label yield or synthetic oligo sequence is imposed on the genomic branch.

Actual online Methods and historical library/vendor originals remain relevant direct targets, not confirmed missing disclosures. Final publication chemistry applicability remains explicit. Nano-hmC-Seal, cell-free-DNA applications and the later disulfide-SMRT method are not imported as substitutes.

## Actual online Methods target and access history

The original retrieval target was https://www.nature.com/articles/nbt.1732 (associatedmain106 delegates online Methods). The prior discovery browser request returned a tool500 after redirect to an inaccessible `idp.nature.com/authorize` endpoint. This is an access-route failure, not evidence of absent Methods. Standard retrieval obtained the associated main, whose excerpt omits those Online Methods. A subsequently located mirror of the typeset article includes the Online Methods, as described below. The available publisher supplement was already read; its gated PMC aliases are recorded below as retrieval history, **not requests to reacquire an already inspected original merely because byte equivalence is unverified**.

## Actual access barriers and deferred originals

- https://pmc.ncbi.nlm.nih.gov/articles/instance/3107705/bin/NIHMS295550-supplement-data.pdf — PMC supplementary file; PMC download gate (not in the PMC Cloud bucket: licence TDM); the publisher's ESM files were fetched, so probably redundant
- https://pmc.ncbi.nlm.nih.gov/articles/instance/3107705/bin/NIHMS295550-supplement-supplement_1.pdf — PMC supplementary file; PMC 'Preparing to download' gate; the publisher's ESM files were fetched, so probably redundant

Manifest wording such as “probably redundant” is a fetcher hint, not an identity/equivalence conclusion. Exact inspected scopes above determine authority; ordinary deferred historical geometry is not an access failure.

## Validation

Protocol-owned `tools/chem.py` has a zero-argument graph and focused state/fate checks. It has a private preview and remains incomplete. Source-known late operations/acquisition are retained; unassembled adapters, modifications and fates are not inferred from other families.

## Bounded unlinked-page adjudication (2026-10-30)

🟢 Associated manuscript76/80 identifies β-glucosyltransferase, UDP-6-N3-Glu and cyclooctyne-biotin compound1 as actual chemical contributors. The genomic graph now separates the glycosyl donor as a molecular reagent from the β-GT catalyst, and exposes compound1 as the molecular click reagent rather than a condition. Genomic doses, actual packaging, transferred fractions and full chemical products remain unassembled. The separate 11mer validation's enzyme fractions, reaction times and yield are not assigned to genomic DNA. No actual new reaction or bench condition is supplied by the inventory correction.

The actual online-Methods/library SourceItem remains uncovered. Source multiple biological samples/libraries, input and regular-UDP-Glu controls stay distinct obligations; no one-product array, modern library kit, HeLa recovery procedure or later disulfide-cleavage route is substituted. Typing an opaque boundary as a library would not establish its complete producer. The source pass remains closed on the associated main74–106 and selected published supplement synthesis/validation contexts, with source-version limits retained. No new original or access request, source-absence conclusion, public page or completion marker is introduced.


## Mouse cerebellum sequencing handoff

The recovered Online Methods reports two rounds of Pierce Monomeric Avidin enrichment, followed by centrifugal concentration and Qiagen DNA purification. For the 5-hmC-enriched route, 25 ng of the recovered material enters library preparation. Song et al. printed Illumina part number **111257047 Rev. A**. Illumina's manual with the matching title and revision is **11257047 Rev. A**. The private model follows the title-matching manual for end repair, dA-tailing, ligation and PCR, and uses the study's approximately 150–300 bp post-ligation gel range in place of the guide's 200 ± 25 bp example. The amplified library is quantified using an Agilent 2100 Bioanalyzer, diluted to 6 pM and sequenced for 38 single-end cycles. Exact adapter and primer bases, together with the historical avidin kit workup details, remain unresolved. The article's spike-in enrichment run uses a separate gel range. [Online Methods mirror](https://www.researchgate.net/publication/49676836_Selective_chemical_labeling_reveals_the_genome-wide_distribution_of_5-hydroxymethylcytosine) · [Illumina ChIP guide](https://support.illumina.com/downloads/chip-seq_sampleprep_11257047.html)

The private preview now follows phosphorylated blunt ends through QIAquick,
then Klenow dA tailing and MinElute cleanup. Illumina guide 11257047 Rev. A,
pp. 7–9, specifies the two opposing 3′ dA ends and the complementary single
3′ dT on the adaptor. This defines the local contact. Complete adapter strands
and the downstream occupied PCR sites remain open.
[Illumina guide](https://support.illumina.com/content/dam/illumina-support/documents/documentation/system_documentation/cluster_station/11257047_ChIP_Sample_Prep.pdf)

### Two avidin enrichment passes

Each pass now shows tagged DNA retained on washed monomeric avidin resin
followed by competitive biotin elution. The first eluate feeds the next pass.
After the second pass, the study concentrates and purifies the eluate for
library preparation. The workup mechanism is inferred from the matching kit
guide. The study's historical revision and exact fraction handling remain open.
[Pierce Monomeric Avidin Kit guide, p. 2](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0011221_Pierce_Monomeric_Avidin_UG.pdf#page=2)

### Historical primer 2.1 contact

Illumina's ChIP kit lists adapter stock 1000521 and PCR primer stocks
1000537 and 1000538. The cited Rev. A guide names primers 1.1 and 2.1.
A period methods chapter prints a compatible single-end adapter and
PCR primer 2.1. The private page checks their conditional contact
across the insert-derived dA and adjacent adapter, while leaving the
study's native stock and contact unassigned.
[Illumina kit inventory](https://support.illumina.com/sequencing/sequencing_kits/chip-seq_dna_sample_prep_kit/contents_storage.html)
[Period sequence comparator, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3686501/)

The mouse cerebellum Online Methods places Bioanalyzer quantification before
dilution of the PCR library to 6 pM for cluster generation. The private graph
now carries the paired insert and adapter-derived regions from PCR through
cleanup, QC allocation and dilution. The dilution preserves the library
structure. The buffer, exact terminal geometry and occupied primer sites
remain unassigned. [Published Online Methods mirror](https://www.researchgate.net/publication/49676836_Selective_chemical_labeling_reveals_the_genome-wide_distribution_of_5-hydroxymethylcytosine).

### Archive scope of the mouse cerebellum acquisition

Official GEO GSE25398 identifies the Illumina Genome Analyzer II platform (GPL9250), the P7 5hmC enrichment GSM623640, and adult enriched libraries beginning with GSM623641. Input and controls are separate records. The 38-cycle sequence length comes from Online Methods. Individual run masks and occupied primer sites remain open. [GEO GSE25398](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25398)

## Exact enriched native cerebellum deposit

In the defining series GSE25398, GSM623641 (Adult_F_Cb_5hmC_1) links
SRX031164 / SRR072926. RunInfo records 20,687,958 single-end Genome
Analyzer II spots and 786,142,404 bases, averaging 38 bases per spot.
This corroborates the 38-cycle single-end acquisition described in the
Online Methods. The input and control libraries are separate deposits.
The folded reference contact is library PCR primer 2.1. The occupied
sequencing primer and its contact in the native sample remain open.
[Defining article](https://pmc.ncbi.nlm.nih.gov/articles/PMC3107705/)
[Exact GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM623641)
[Official RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRP004445)

## Chemical tag retention through enrichment and library preparation

The mouse cerebellum graph now draws one representative 5hmC-bearing
cytosine with unknown genomic flanks. Its chemical marker follows the
same nucleotide through azido-glucosylation, attachment of the biotin
conjugate, and affinity recovery. The retained original strand carries
the marker through end preparation and adapter ligation. The copied
library products carry sequence from the selected fragment. The covalent
tag remains on the original parental DNA. The chosen site is schematic
and its native sequence context, strand assignment and occupancy remain
open. [Published Fig. 1 and Online Methods mirror](https://www.researchgate.net/publication/49676836_Selective_chemical_labeling_reveals_the_genome-wide_distribution_of_5-hydroxymethylcytosine)

The selected acquisition reports enrichment at genomic fragments. The
study gives a 150–300 bp interval after ligation, while details of the
study-specific gel recovery, exact historical adapter and primer
identities and the avidin-kit revision remain open.

## Resin contact and released DNA

The published Online Methods attributes the two affinity passes to the Pierce monomeric avidin kit. The kit-family Rev. B manual supports reversible binding and competitive elution. Pierce's 2012 certificate for kit 20227 lists a monomeric avidin column and a separate biotin blocking and elution buffer. This corroborates the supplied components near the study period. It leaves the study revision and exact column workup open. The bound-state diagram marks the inferred avidin contact next to the covalent tag. The recovered fragment retains the covalent tag and loses the resin contact. The first collected eluate supplies the second affinity pass. [Defining Online Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3107705/) [Pierce kit 20227 certificate, lot NE172683](https://documents.thermofisher.com/TFS-Assets/LSG/certificate/Certificates%20of%20Analysis/NE172683_20227.pdf)


## Separate unenriched cerebellum input

The GSE25398 family record identifies GSM623635 as Adult_F_Cb_Input_1,
unenriched genomic DNA from adult female cerebellum. Its SRX031158
experiment and SRR072920 run record report Genome Analyzer II and one
fixed 38-base stored read per spot. This comparison belongs to the
separate input library. The enriched library has its own acquisition
record and the two records leave native primer geometry open.
[Input archive run](https://www.ncbi.nlm.nih.gov/sra/SRR072920)

## Disabled-protocol review (2026-12-21)

The `pending` hold on historical kit workups and library oligos is discharged. The title-matching Illumina guide 11257047 Rev. A (pp. 7–13) was already read and supplies end repair, dA-tailing, ligation and PCR; the published Online Methods override the input amount and gel interval. Under the 2026-12-20 standard-vendor-chemistry rule the ChIP adapter oligo 1 (`GATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG`), PCR primers 1.1/2.1 and the genomic DNA Read 1 sequencing primer are drawn from Illumina 1000000002694 p. 29 and marked 🟡 inferred; the study does not print them. The adapter arm is now concrete in the ligation product and the Read 1 primer is placed on the final library. The Pierce monomeric avidin guide revision would not change the drawn molecules. The two NIHMS295550 supplement files in PMC are the author-manuscript copies of the published Online Methods and Supplementary Information, both read in published form, so they are not needed. Occupied PCR contacts remain conditional. The enrichment states before adapter ligation carry only unassigned genomic sequence.
