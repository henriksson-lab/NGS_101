# G4RP-seq

Yang et al.(2018), *Transcriptome-wide identification of transient RNA G-quadruplexes in human cells*. DOI https://doi.org/10.1038/s41467-018-07224-8 .

## Original sources and scope

🟢 Published non-manuscript PMC6226477 provenance36; Results60–76, limitations116, Methods138–148 inspected. Published SI MOESM1 identity/selected BioTASQ characterization pp1/5–6, crosslinked-control Fig6p11, analysis Fig7p12 and in-vitro Table3p22 inspected. Those labeled FRET/validation oligos are not sequencing-library adapters. Mandatory full-bundle scraper run; source modifications inspected where relevant. SI source-data/other workbook originals remain unreviewed; one capped pass, no absence audit.

## Source-owned baseline route

🟢 Source baseline MCF7 cells are fixed1%formaldehyde5min25°C, quenched0.125Mglycine5min, scraped/resuspended in G4RP buffer and sonicated(Covarism220,10%duty2min). The buffer contains150mMKCl. Separate BRACO19/RHPS4-treated cell conditions and biotin negative controls stay separate experimental branches; the graph does not assume baseline cells received a G4-stabilizing drug.

BioTASQ100µM overnight4°C associates with RNA-containing complexes. Its biotin supplies streptavidin affinity; this is not enzymatic/covalent biotinylation of the RNA nucleotide. Source5%sonicate input-control aliquot is separate from the pull-down; its exact handling point relative probe exposure is not fully reconciled in this capped pass, so the local split is bookkeeping for an unresolved control route, not a biochemical exposure conclusion.

Streptavidin magnetic beads10µg2h4°C capture complexes, followed by four G4RP-buffer washes5min. The bead fraction is heated70°C1h for reverse crosslinking, then TRIZOL RNA extraction. Heating alone is not physical removal of beads/probe/protein, nor proof all crosslinks reverse. The graph retains these materials until extraction and gives actual separated fractions unquantified recovery.

Main Methods148 explicitly orders DNase treatment, brief thermal fragmentation, Illumina Ribo-Zero rRNA removal and Illumina TruSeq RNA Library Prep. The graph shows the period Ribo-Zero kit mechanism, with the exact kit variant, cleanup and molecular recovery unresolved. Sequencing is paired-end 75 bases on NextSeq 500. The TruSeq edition, adapter and primer geometry and index scheme remain unresolved. Input-control and pull-down libraries are compared computationally, without physical pooling inferred from normalization.

## Physical relation and interpretation

🟡 `SelectedPartition` represents explicit caller-supplied molecular IDs and a selected binding outcome, conserving identities between retained/flowthrough and eluted/residual fractions. It predicts no G4 affinity, capture specificity, equilibrium, crosslink success or recovery fraction. Native RNA coordinates are not deleted because read enrichment changes.

🟢 Main limitations acknowledge probe-induced stabilization/parallel-G4 preference and formaldehyde capture of indirect RNA–RNA interactions. Fixed RNA structures and published enrichment signals do not prove every recovered RNA directly contacts a G4 or that every G4 is recovered. The graph keeps these limits rather than adding a universal G-rich binding rule. The paper explicitly describes G4RP as a modified RIP strategy; rG4-seq is a cited alternative with a distinct RT-stall frontend, not an inherited complete library.

Open work: exact full capture/polymer/adduct topology, input-control timing, historical kit originals, terminal adapters/index/strand/read geometry. No full finished page or confirmed missing-information claim.

## Bounded unlinked-page adjudication (2026-10-30)

🟢 Main140 specifies formaldehyde crosslinking and glycine quenching as actual reagent contributions. The local graph now represents those molecules separately from the source time/temperature conditions, with a typed quenching operation. The actual working G4RP buffer exposes its co-present KCl, Tris, EDTA, DTT, NP40, RNase inhibitor and homebrew protease-inhibitor-cocktail classes from one physical buffer aliquot; no extra doses or undisclosed cocktail components are invented. Working-buffer volume and all component allocations remain unassembled. TRIZOL is typed as a molecular extraction reagent rather than a selection matrix.

The original unreviewed_kit SourceItem remains uncovered. Main148 names historical Ribo-Zero/TruSeq preparation and specifies two sequencing replicates for each condition, with an input for each condition. It does not justify manufacturing replicate libraries by relabeling one reacted product, nor does it establish two input replicates. The current five-percent input-control producer and full library arrays remain unassembled obligations. Exact input timing/exposure stays qualified; no alternate exposure is asserted from the current split location alone.

Main144's SSIII/random-hexamer/SYBR qPCR route is separate analytical validation and is not substituted for the NGS kit recipe. BioTASQ remains a noncovalent probe; source heating is neither physical bead removal nor proof of complete reversal. No runtime source inventory, opaque endpoint or full-method equivalence is used to satisfy the unresolved kit/read-geometry item. The closed pass inspected published main140/148/limits116 and selected published SI contexts only; no new originals, recipe defaults or finished public page are introduced.


## Publication readiness

The private preview now follows the baseline input-control and pull-down libraries to separate sequencing endpoints. The pull-down path represents one of two sequenced replicates. The five-percent input allocation tracks the portion of the sonicate independently of its uncertain BioTASQ exposure and handling time. The exact input-control extraction and library reactions remain open.

Supplementary Table 4 supplies the HPRT1 forward and reverse primers in the separate RT-qPCR validation workflow. Their source-printed bases are visible in that reaction. The NGS adapter, primer and index oligos remain unresolved.

The 2014 Illumina TruSeq RNA Sample Preparation v2 guide (15026495 F) describes cDNA end repair, A-tailing and ligation. The G4RP-seq article gives the kit family and no edition or catalog number. The guide's applicability to this ribodepleted preparation has not been established. The exact historical Ribo-Zero and TruSeq editions, TRIZOL instructions and source library geometry still block publication. [Illumina TruSeq RNA Sample Preparation v2 guide](https://support.illumina.com/downloads/truseq_rna_sample_preparation_v2_guide_15026495.html)

## Delegated TRIzol phase separation — 2026-12-04

Published Methods delegate extraction of RNA from the heat-treated beads to
the TRIzol manufacturer's instructions. The historical MAN0001271 insert,
“Phase separation,” uses chloroform and transfers the RNA-containing aqueous
phase. The interphase and organic fraction are separate physical outputs.
The model now carries the aqueous fraction through RNA recovery into DNase
treatment. The study does not identify its manual revision or the fate of
the remaining phases, and the precise bead-specific extraction and RNA
recovery settings remain open. Ribo-Zero and TruSeq library assembly still
block publication.
[Historical TRIzol insert](https://www.yumpu.com/en/document/view/38132492/trizol-reagent)

## Historical Ribo-Zero kit mechanism

The published Methods name the stand-alone Illumina Ribo-Zero rRNA Removal Kit after DNase treatment and thermal RNA fragmentation. The matching family’s August 2016 reference guide (15066012 v02, printed pp. 11–14) describes hybridizing removal probes to rRNA, capturing the probes and hybrids on magnetic beads, and transferring the depleted supernatant. The graph now shows those as distinct molecular and physical events. The bead fraction is excluded from the library, with its eventual fate unassigned. The study-selected probe formulation, cleanup method and compatibility with the actual fragment distribution remain open. The guide covers more than one kit variant and offers several cleanup methods. [Illumina Ribo-Zero 15066012 v02](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/ribosomal-depletion/ribo-zero/ribo-zero-reference-guide-15066012-02.pdf)

The publication’s Library Preparation and Analysis paragraph was checked in the published PDF and JATS. MOESM2 is a peer-review record, and MOESM3 describes the transcript-count and enrichment tables. The precise TruSeq preparation is still a source obligation. Reads from the published GSE112898 deposit were not sampled. [G4RP-seq article](https://doi.org/10.1038/s41467-018-07224-8)

## Conditional TruSeq end preparation

The published Results and “G4RP sequencing (G4RP-seq) and analysis” Methods
name separate Ribo-Zero depletion and TruSeq RNA Library Prep. The Results
explicitly distinguish this sample preparation from poly(A) selection. The
article does not give a TruSeq revision. Supplementary Table 4 is for the
separate RT-qPCR experiment. [Published article](https://www.nature.com/articles/s41467-018-07224-8)

🟢 Two period vendor originals show the same ligation-ready boundary. The blunt
cDNA duplex receives one dA on each 3′ end, and the ligating adapters carry
complementary 3′ dT overhangs.
[TruSeq RNA Sample Preparation v2, 15026495 F, p. 31](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqrna/truseq-rna-sample-prep-v2-guide-15026495-f.pdf#page=47)
[TruSeq Stranded Total RNA, 15031048 E, p. 70](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqstrandedtotalrna/truseq-stranded-total-rna-sample-prep-guide-15031048-e.pdf#page=83)

🟡 The private schematic shows the reference blunt duplex entering A-tailing
and carries the resulting cDNA into the unresolved library finishing step. The study-selected kit, strand chemistry, adapter bodies and exact
junctions, index assignment, and PCR remain open. The drawing leaves the
duplex insert sequence and 5′ end groups unspecified. No sequencing reads
were sampled.

## TRIzol RNA recovery

The 2016 Thermo Fisher guide (MAN0001271 Rev. A.0, pp. 2–3) supplies the
reference workup after transfer of the aqueous phase. The schematic now shows
isopropanol precipitation, collection of the RNA pellet, a 75% ethanol wash,
and resuspension before DNase treatment. It separates the precipitation
supernatant and ethanol wash as physical fractions. Carrier use, resuspension
solvent and the study's exact settings remain open. The guide cautions against
SDS resuspension for downstream enzyme reactions. [2016 TRIzol guide](https://tools.thermofisher.com/content/sfs/manuals/trizol_reagent.pdf#page=2)

## TruSeq ligation and baseline sample metadata

The two period TruSeq guides support the same dA/dT contact and
an adapter-ligation stage before library finishing. The private page
shows this conditional contact and one selected covalent junction.
The full ordered adapter, opposite seal, cleanup and amplification
remain open.

The SRP139120 metadata mirror identifies the baseline BioTASQ
replicates as SRR6973955 and SRR6973956 and the untreated input
as SRR6973961. The published Methods report NextSeq 500 paired-end
75-base sequencing. The matching metadata summary supplies no kit
edition or catalogue number. Direct GEO, SRA and ENA record routes
were not reachable in this pass. The exact kit and procedural source
review remain open. No reads were obtained or examined.
[SRP139120 metadata mirror](https://www.refine.bio/experiments/SRP139120/transcriptome-wide-identification-of-transient-rna-g-quadruplexes-in-human-cells)


## Reference contact for first-strand synthesis

The published G4RP-seq Methods name a TruSeq RNA Library Prep kit
following Ribo-Zero depletion. The period TruSeq RNA v2 and TruSeq
Stranded Total RNA manuals both describe first-strand synthesis from
random hexamers with SuperScript II. The private page now follows a
representative hexamer contact on depleted RNA and a first strand that
retains that primer. The exact kit edition, selected hexamer sequence,
RNA priming position and second-strand chemistry remain unresolved.

[TruSeq RNA v2 Rev. F, first-strand synthesis](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqrna/truseq-rna-sample-prep-v2-guide-15026495-f.pdf#page=37) · [TruSeq Stranded Total RNA Rev. E, first-strand synthesis](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqstrandedtotalrna/truseq-stranded-total-rna-sample-prep-guide-15031048-e.pdf#page=37)

## TruSeq library finishing

The cited kit family guides describe recovery of adapter-ligated DNA,
amplification with a primer cocktail and master mix, and recovery of
the PCR products. The private pull-down workflow shows these three
operations and their physical workup fractions. Both primer roles
come from one cocktail. The exact study kit edition, ordered oligos,
sample-specific index assignments and occupied primer sites remain open.
[TruSeq RNA v2 Rev. F, pp. 36–42](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqrna/truseq-rna-sample-prep-v2-guide-15026495-f.pdf#page=52) ·
[TruSeq Stranded Total RNA Rev. E, pp. 39–46](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqstrandedtotalrna/truseq-stranded-total-rna-sample-prep-guide-15031048-e.pdf#page=51)

### Conditional TruSeq cDNA duplex recovery

The published G4RP-seq Methods name TruSeq RNA Library Prep without an edition. Both historical Illumina references show second-strand cDNA synthesis and bead recovery. The TruSeq RNA v2 guide 15026495 Rev. F additionally shows separate end repair and AMPure recovery before dA tailing. The preview follows this conditional example. The Stranded Total RNA guide 15031048 Rev. E includes dUTP during second-strand synthesis and sends its recovered duplex directly to dA tailing. The actual study edition and native intermediates remain unresolved.

GEO GSM3090949 identifies the untreated MCF7 input and records TRIzol
extraction, rRNA depletion and TruSeq library construction. The graph
now follows those stages after the input aliquot. The exact kit edition
and input-specific steps within the library preparation remain open.

The matched input and two BioTASQ pulldowns are SRR6973961, SRR6973955
and SRR6973956. RunInfo reports paired NextSeq 500 reads averaging
150 bases per spot in all three runs, consistent with the paper's
75-base mates. ENA lists the same accessions and averages of about
151 bases per spot. The aggregate records cannot explain the difference or
assign individual deposited mate lengths. GEO describes mapping paired reads
to hg19. The exact study TruSeq and Ribo-Zero kit procedures remain open.
[ENA release metadata](https://www.ebi.ac.uk/ena/browser/view/SRP139120)
[GEO input sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3090949)
[NCBI run metadata](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX3915698%2CSRX3915699%2CSRX3915704)

### Independent input RNA extraction

GSM3090949's Extract protocol names TRIzol for the untreated MCF7
sonicate aliquot. The private input route now shows the phase transfer
and RNA pellet workup separately. The conditional phase and pellet
operations use the same Thermo Fisher reference already reviewed for
pulldown RNA, MAN0001271 Rev. A.0, pp. 2–3. Only resuspended input RNA
feeds depletion. Organic/interphase and recovery-liquid fractions are
tracked separately, with their study disposition unassigned. The input
record does not establish a TRIzol revision, detailed recovery settings
or a TruSeq kit edition.
[GEO input sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3090949)

### Conditional RNA recovery after Ribo-Zero depletion

The G4RP-seq Methods name Ribo-Zero rRNA removal before TruSeq
library preparation. The 2016 Ribo-Zero guide describes cleanup of the
depleted supernatant and offers multiple workups. The pull-down preview
now follows its ethanol precipitation example through pellet recovery,
wash and resuspension, with the two removed liquids tracked separately.
This is one reference route. The cleanup used in the study and its RNA
recovery remain unassigned.
[Published G4RP-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6226477/) ·
[Illumina Ribo-Zero guide, pp. 14–15](https://jp.support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/ribosomal-depletion/ribo-zero/ribo-zero-reference-guide-15066012-02.pdf#page=14)

The untreated input-control record names the TruSeq library family
without specifying an edition. Both reviewed TruSeq guides use
random-hexamer priming and first-strand synthesis. The private
control branch shows these steps on its own recovered RNA as a
guide-based reference. Exact input-specific reagents and finishing
geometry remain unresolved.

### Input-control cDNA duplex recovery

The shared second-strand stages in the TruSeq RNA v2 and Stranded Total RNA guides support a conditional cDNA duplex and recovered DNA fraction on the independently extracted input route. These remain guide-based because GSM3090949 does not identify the kit edition. MOESM4 contains gene-enrichment results and MOESM5 reports mapped-read counts and computational filtering. Neither resolves the study's preparation stocks or read geometry in the inspected sections. [Input metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3090949). [Published supplementary inventory](https://pmc.ncbi.nlm.nih.gov/articles/PMC6226477/).

### Input-control library finishing

GSM3090949 names the TruSeq library family without an edition. The input preview now follows a conditional RNA v2 end-repair operation, recovered blunt duplex, shared dA/dT adapter contact, and the guide-based bead cleanups and enrichment PCR. The two primer roles derive from one reference cocktail. The exact study edition, used stocks, native contact and read geometry remain open. [Untreated input GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3090949).


### Checkpoint 13380

The published G4RP-seq Methods report NextSeq 500 paired 75-base sequencing for the pull-down and input. Both readouts now precede the selected pull-down finishing view. The untreated input and independent HPRT1 RT-qPCR each have a separate disclosure, with the analytical contact excluded from the visible production sequence gate. The study's specific Ribo-Zero and TruSeq editions and native library contacts remain open. [Published G4RP-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6226477/) · [Untreated input](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3090949)

## Shared TruSeq region and deposited MCF7 mates

Illumina’s 2015 oligo reference groups TruSeq RNA v2 and TruSeq
Stranded Total RNA LT under the same universal adapter sequence.
The conditional ligation view shows its common arm beside the terminal
dT, then carries that arm and the local cDNA junction into the recovered
library. The named study family supports this reference. Exact kit
edition, full adapter bodies, opposite ligation and native PCR and
sequencing contacts remain open.
[Illumina Adapter Sequences 1000000002694 v00, pp. 16–17](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf#page=16)

The untreated pulldowns SRR6973955 and SRR6973956 have deposited
mate means ± standard deviations of 75.47 ± 1.50 and 75.43 ± 1.48
bases, and 75.46 ± 1.67 and 75.40 ± 1.68 bases, respectively. The
untreated input SRR6973961 has 75.45 ± 1.61 and 75.42 ± 1.65 bases.
These are variable deposited extents. The published Methods report
75 bases per mate on NextSeq 500. No reads were sampled.
[SRR6973955 SRA XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR6973955&rettype=full&retmode=xml)
[SRR6973956 SRA XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR6973956&rettype=full&retmode=xml)
[SRR6973961 SRA XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR6973961&rettype=full&retmode=xml)

## Publication review (2026-12-20)

The `unreviewed_kit` hold covered the historical Ribo-Zero and TruSeq
editions. It is discharged under the 2026-12-20 rule for standard vendor
chemistry. The published Methods (PMC6226477 line 148) and all three GEO
extract protocols name the **Illumina TruSeq RNA Library Prep kit**, so the
model now commits to that non-stranded kit. The Stranded Total RNA edition
was only a conditional comparison and is no longer used for library geometry.
Its adapters and read and index primers are standard TruSeq LT chemistry.
They are drawn as 🟡 inferred from Illumina Adapter Sequences 1000000002694
v00 (pp. 16–17). The final library now runs from P5 through the Read 1 arm,
cDNA insert, Read 2 arm and a six-base sample-index placeholder to P7. The
index member is unassigned, and the PCR Primer Cocktail oligos are not
printed by Illumina, so both enrichment PCRs carry scoped primer exceptions.
Because the kit is non-stranded, reads do not report the transcript strand.
The Ribo-Zero probes are removed with the beads and are not library
components. The Methods report no index read, so Index 1 is shown as an
unassigned candidate role.

The open route now starts at the dA-tailed cDNA. The earlier states carry
no known bases; they remain in the full preparation disclosure.

Reference 30 (Selth, Gilbert and Svejstrup 2009, *Cold Spring Harb.
Protoc.*, [10.1101/pdb.prot5234](https://doi.org/10.1101/pdb.prot5234)) is
cited in the Results only as the RIP protocol that G4RP modifies. The G4RP
Methods write out the full crosslinking, capture, wash, reversal and
extraction procedure without delegating any step, and the reference covers
no library preparation. It is therefore outside the procedural scope.
