# Methyl-HiC — source notes

Defining paper: Li et al., *Nature Methods* (2019), [doi:10.1038/s41592-019-0502-z](https://doi.org/10.1038/s41592-019-0502-z).

## Sources read

- 🟢 PMC full text, main description and Methods.
- 🟢 Original Supplementary Protocol, including the reagent list, bulk on-bead
  adapter-ligation procedure and complete scMethyl-HiC oligo table.
- 🟢 The oligo scraper was run on the full Li source bundle; its P5L/P7L hits map to the separately headed single-cell oligo table, not the bulk adapter.
- 🟢 Two independent readers checked the [Rao et al. in situ Hi-C predecessor](https://doi.org/10.1016/j.cell.2014.11.021) original Extended Experimental Procedures, section I.a.1 step 54 (local extracted lines 6771–6775). It names an indexed Illumina adapter and says to record the sample-index combination, but prints no specific member. The linked ENCODE transcription agrees at its lines 227–261. Rao step 60 cites an Illumina 2007 protocol for PCR. Two readers checked a [period Illumina ChIP guide](https://support.illumina.com/content/dam/illumina-support/documents/documentation/system_documentation/cluster_station/11257047_ChIP_Sample_Prep.pdf): its adapter mix is unindexed, so it cannot identify Rao's indexed adapter or Li's selected bulk adapter.
- 🟡 The [Illumina TruSeq DNA guide](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqdna/TruSeq_DNA_SamplePrep_Guide_15026486_C.pdf) lists multiple indexed adapter families. The Li bulk method does not choose one. The Zymo D5005 conversion guide is linked for the named bisulfite reagent, not for adapter identity. A second independent source and link check is pending; the detailed bulk source checklist is retained in `catalogue/source_reviews/` for maintainers.

## Bulk Methyl-HiC

- 🟢 Fixed nuclei are digested overnight with DpnII. Ends are filled with biotinylated nucleotides and ligated in situ.
- 🟢 After crosslink reversal the DNA is sonicated to about 400 bp and pulled down with streptavidin beads.
- 🟢 Adapters are ligated on beads, then the molecules undergo EZ DNA Methylation-Gold bisulfite conversion and KAPA HiFi HotStart Uracil+ amplification.
- 🟢 Libraries were sequenced paired-end on HiSeq 2500 or 4000 with balanced libraries or PhiX because of bisulfite base imbalance.
- 🟢 The bulk supplementary protocol explicitly lists `TruSeq PCR Primers`, ligates an
  indexed `Illumina Adapter` on beads, and then performs uracil-tolerant PCR. The previous compatible TruSeq shell has been removed; a named primer class does not establish native adapter assembly. The article's explicit cytosine-methylated TruSeq adapter belongs to its
  separate whole-genome bisulfite sequencing control, not the bulk Methyl-HiC method.
- 🟡 The exact ligated adapter strands and selected index member are unresolved. Native adapter/index regions now remain roles. The ligation-ready end remains unresolved in this bounded reconstruction.

## Related single-cell branch

- 🟢 scMethyl-HiC sorts nuclei after proximity ligation, bisulfite-converts each nucleus,
  uses indexed P5 random priming, Exonuclease I/SAP cleanup, and Adaptase addition of P7
  before dual-index PCR. The supplement prints all four P5-tailed random-primer families,
  eight custom P5 indexing primers and twelve custom P7 indexing primers.
- 🟢 The separately documented [scMethyl-HiC protocol](../scmethyl-hic__10.1038+s41592-019-0502-z/scmethyl-hic.html) models this branch, including its published random-primer and indexing-primer families. This page models only the bulk library.

## Bounded source pass — 2026-10-17

Read published PMC6765429 JATS Methods79–105: bulk Methyl-HiC, separate
single-cell and WGBS branches, sequencing and mapping. Inspected published
MOESM2 reporting summary identity/sections1–59 and the original published
Supplementary Protocol `supplement-5.pdf.txt` reagent list1–57, shared
fill/ligation191–209 and bulk211–257,304–347,374–415,437–485. Manifest
identifies all three originals. Ran the full bundle oligo scraper; its hits
were assigned to the separately headed single-cell oligo table, not used
as bulk adapter evidence.

🟢 The graph now includes proteinase/reverse crosslinking, ethanol recovery,
post-sonication SPRI cleanup, on-bead end repair and dA tailing, Quick Ligase,
same-adapter-ligated lambda control before conversion, and final double AMPure
selection. The optional capture-supernatant background control is retained
as a stored branch rather than declared discarded. Its subsequent library
preparation is outside this graph.

🟡 Source handling differences remain public: shared fill-in step1 names
MboI although the main Methods and reagent list specify DpnII. Both bulk
and single-cell pages retain DpnII and display the unresolved label difference.
The bulk protocol sends converted supernatant to a purification column and
then says PCR directly on beads; the main article describes purified converted
DNA. The graph follows that purified-DNA route through a warned unresolved
recovery boundary, rather than inventing the bead/column mechanism.

🟡 Converted intermediates no longer display the unchanged contact state.
The final insert uses inferred C/T classes for cytosines after conversion
and PCR; methylation values remain unassigned. The canonical adapter shell
is still inferred. Source-specific primer/index identity is not supplied by
the single-cell oligo table or separate WGBS control.

Deferred: detailed source tables/figures and uninspected protocol parts;
Rao/vendor originals; explicit crosslink/precipitation/repair and conversion
recovery molecules; whether the protocol's 0.4 nM biotin stock wording is
intended; exact bulk adapters/indices and acquired run lengths. The shearing
recipe's “For PE2x100” is a preparation note, not independently sufficient
for a study-wide acquired cycle declaration. Counterpart single-cell page
received only the shared-source discrepancy notice, not its pending full
bounded pass. No absence claim is accepted or complete validation asserted.


## Bounded native migration — 2026-10-18 batch08

Inspected 3 verified originals: Published PMC6765429 JATS Methods78–96 bulk/single-cell/WGBS boundaries and sequencing; published Springer41592_2019_502_MOESM1_ESM.pdf reagent list155–205, nuclei/digest330–342, fill/ligation343–359, bulk recovery/sonication/capture360–474, endprep/ligation480–626 and conversion/PCR628–639. Reporting-summary MOESM2 opening identity/statistical scope1–25 inspected but not chemistry authority. Manifest checked; mandatory full-bundle scraper reviewed.

Native local graph removes ContactWorkflow/inferredTruSeq endpoint. Source ordered endprep/washes and actual optional10/40control split explicit; capture supernatant control stored. Exact bulk adapter/index/protection and primers remain roles. Actual physical convertedSS contact/lambda U-bearing templates feed uracil-tolerantPCR; daughter readout and residual modifiedoriginal/control populations distinct. Published SpringerMOESM1 says inactivateDpnII consistently withmain; prior MboI wording was from a distinct archived supplementary original, not promoted over publishedversion. Column/bead conversionrecovery remains bounded. Main positivepaired-end retained, but preparation noteForPE2x100 does not assignactual readcycles.

Deferred: Full bulk native adapter methylation/protection, index member/count/width and PCR primer boundaries; Exact conversion column/bead transfer, original/control/offproduct component recovery; Actual study run cycle mask; linked Rao/vendor originals and other source sections not freshly reread; Archived author-protocol versus published Springer protocol identity/comparison beyond inspected publishedsections; source0.4nMbiotin wording retained unassigned. This source-capped pass is not a complete protocol review or an acceptance of source absence. Historical audit paragraphs above retain their original scope; this entry states the current model.


The published bulk Supplementary Protocol, “Bisulfite Conversion”
(MOESM1, lines 627–634), instructs transferring the post-conversion
supernatant to a column, treating the retained beads with the named
buffers, and combining the column eluate with the beads for PCR.
The graph follows these paths explicitly. The main Methods’ shorter
description does not resolve class-specific bead or column recovery.

## Bulk contact daughter and matched sequencing deposit

The published bulk protocol fills two recessed DpnII ends with Klenow and biotin-14-dATP in the nucleotide mix. The compatible blunt ends can ligate to create one GATCGATC contact. The diagram shows one inferred strand carrying both local adapter junctions. Its left T comes from the compatible adapter and its right A comes from dA-tailing. Those bases and the contact region carry through conversion and PCR. The representative converted contact contains physical U where unprotected C converted. The copied library shows T at those positions. The PCR output also retains possible conversion templates and lambda-control products before the size-selection window. [Published Supplementary Protocol, Biotin Fill-in, Adapter Ligation, Conversion and Final PCR](https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41592-019-0502-z/MediaObjects/41592_2019_502_MOESM1_ESM.pdf)

GSE119171 identifies F123 bulk Methyl-HiC Rep1 as GSM3359960 and SRX4626250. All 48 extraction records repeat the same cytosine-methylated TruSeq sentence verbatim, including GSM3359970, whose published single-cell preparation instead uses indexed random priming and Adaptase. The replicated sentence leaves the bulk adapter’s subtype, protection, index and complete ends unresolved. The bulk supplement independently establishes a ligated indexed Illumina adapter and TruSeq-named PCR primers. [Original GEO source record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3359960) · [GEO family SOFT](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE119nnn/GSE119171/soft/GSE119171_family.soft.gz)

The matched experiment deposits two application reads for each spot in HiSeq 2500 runs SRR7770795–SRR7770797. Their respective mean mate lengths are 99.51 and 99.48, 99.02 and 99.05, and 99.03 and 99.06 bases. The archive reports different lengths within each run. The supplement’s 2 × 100 preparation reference and the deposited statistics leave exact instrument cycles and index acquisition open. The Methods report balanced-library or PhiX co-sequencing for bisulfite libraries and paired-end sequencing across the study. Only metadata was inspected in this round pending review of the still-unresolved applicable adapter source chain. [SRA experiment and run statistics](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR7770795&rettype=full&retmode=xml) · [Published Methods, Sequencing of DNA libraries](https://doi.org/10.1038/s41592-019-0502-z)

ENA independently links the same three runs to BioSample SAMN09930050 and
SRA sample SRS3727784. In SRR7770795, the nominal 200-base spot lists forward
and reverse application read starts at bases 1 and 101. The run report lists
two archive-generated FASTQs per run and leaves the submitted-file fields
empty. The original NCBI experiment package identifies paired submitted
files for the three runs with stems `JL_D3_1`, `JL_D3_3` and `JL_D3_4`, each
followed by `.R1.fastq.bz2` or `.R2.fastq.bz2`. These are useful identifiers
for a sample-sheet lookup. The file names contain no interpretable index
sequence and the archive package lists no separate index file.
[ENA run original XML](https://www.ebi.ac.uk/ena/browser/api/xml/SRR7770795) ·
[ENA experiment file report](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRX4626250&result=read_run) ·
[NCBI original experiment package](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR7770795&rettype=full&retmode=xml)

MOESM1 gives NEB Quick Ligase M2200 for the contact DNA’s on-bead adapter
ligation. The control route uses independent unmethylated lambda DNA
(Promega D1501). The main Methods report sonication, ligation with the same
adapter stock and a 0.5% spike-in before conversion. The lambda-specific end
preparation, ligase and occupied contacts remain open.
[Published MOESM1, Adapter Ligation and Bisulfite Conversion](https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41592-019-0502-z/MediaObjects/41592_2019_502_MOESM1_ESM.pdf)

The bulk supplement specifies double AMPure selection after PCR. It reports
a bead ratio notation of 0.6–0.15 and a product range mainly 400–700 bp.
The model shows the inferred two-sided fraction path. The representative
copied duplex remains in the first supernatant and is recovered from the
second bead fraction. The supplement leaves the ratio denominator and
fraction recoveries open. It subsequently calls for qPCR and fragment
analysis to assess the selected library. The main Methods identify the
fragment analyzer as an Agilent TapeStation. The model routes measurements
from an analytical aliquot to the pooling step and carries the same selected
duplex in the retained aliquot. The exact allocation, acceptance thresholds
and loading quantity for this replicate remain open. The bulk protocol says
to start the preceding uracil-tolerant PCR at 10 cycles. It does not report
the executed count for this replicate.
[Published MOESM1, Final PCR Amplification and Purification steps 2–3](https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41592-019-0502-z/MediaObjects/41592_2019_502_MOESM1_ESM.pdf)

The study pools bisulfite-converted libraries with at least 50% balanced
libraries or PhiX. SRX4626250 identifies the HiSeq 2500 for the selected
F123 replicate. The pool preserves the selected contact duplex. The
particular balancing material is unassigned for its three runs. The study
reports flow-cell clustering after pooling and before sequencing. The
diagram carries the known F123 sequence window into a representative
cluster strand. The surface contact, cluster mode and exact reagent kit
remain open. The
published Bhmem analysis trims adapters and low-quality bases with
Trimmomatic after acquisition. The paper does not establish that this
analysis step produced the variable lengths in the deposited files.
[Published Methods, Sequencing of DNA libraries and Methyl-HiC read mapping by Bhmem](https://doi.org/10.1038/s41592-019-0502-z)

The March 2018 HiSeq 2500 System Guide distinguishes High Output clustering
on a cBot from Rapid Run options and provides a sample-sheet field for indexed
runs. Its recipe distinguishes the cycles performed from the bases analyzed.
The F123 archive records do not specify which run mode, recipe or index
settings were used. [Illumina 15035786 v02, printed pp. 5–6 and 50–51](https://acmerevival.com/wp-content/uploads/2021/09/08-Illumina-HiSeq-2500-DNA-Sequencing-Laboratory-System-Manual.pdf)

## Bulk F123 follow-up — conversion and the TruSeq family

The main bulk Methods name EZ DNA Methylation-Gold D5005. The combined
supplement inventory also lists the EZ-96 Methylation-Direct deep-well kit
D5023, and the separately headed single-cell procedure directs readers to
the EZ96 Direct manual. The period Zymo catalogue lists these as different
products. The validated D5005 revision 2.1.5 (2021-07-28) recovers
bisulfite-treated DNA on a spin column and uses M-Desulphonation Buffer
before elution. The diagram uses that operation as a same-SKU inference
for the bulk column route. The historical manual revision remains open.
The supplement's separate retained-bead treatment says “dephos buffer”.
Its exact identity and chemistry remain open, as does fraction-specific
recovery. [Published Methods](https://doi.org/10.1038/s41592-019-0502-z) ·
[Zymo Gold D5005/D5006 manual, pp. 8–9](https://files.zymoresearch.com/protocols/_d5005_d5006_ez_dna_methylation-goldga_o_kit.pdf) ·
[Zymo 2017–2018 catalogue, pp. 14–15](https://files.zymoresearch.com/pdf/2017_2018_Catalog.pdf)

The 2015 Illumina v00 sequence reference provides two positive comparators.
The HT group (p. 15) has separate D501–D508 i5 and D701–D712 i7 adapter arms
with eight-base indexes. The LT/v1/v2 group (p. 16) has a universal arm and a
six-base indexed arm. Their fixed P5/P7 and genomic-read regions are shared
commercial reference intervals. The bulk supplement's generic indexed
adapter and TruSeq-named primers leave the actual ligated stock, PCR primer
orders, cytosine protection and resulting sequencing contacts open. The
separate WGBS and single-cell orders supply no missing bulk arm. [Illumina
Adapter Sequences #1000000002694 v00](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf)

The full Rao predecessor's bibliography identifies its step-60 reference as
*Preparing Samples for Sequencing Genomic DNA Using the Genomic DNA Sample
Prep Oligo Only Kit*, Illumina 1003492 Rev. A (2007). It is distinct from
the separately reviewed ChIP guide, part 11257047 Rev. A. The recovered 1003492 Rev. A lists Genomic Adapter Oligo Mix 1000521 and
PCR Primers 1.1 and 2.1 (1000537 and 1000538). Rao cites it in step 60 for
PCR with local changes, and introduces an unspecified indexed adapter in
step 54. Li names TruSeq PCR primers and uses KAPA Uracil+ after conversion.
The matched F123 adapter and primer orders, distal ends and sequencing
contacts remain open. No reads were sampled.
[Recovered Illumina 1003492 Rev. A, pp. 3–5 and 12–15](https://web.archive.org/web/20150511051555id_/http://support.illumina.com/content/dam/illumina-support/documents/myillumina/ee4267b1-4dc8-4692-b7db-ac55b8637de3/genomic_dna_sample_prep_oligoonly_1003492_rev_a.pdf)

## Inferred methylated TruSeq library ends — 2026-12-20

Under the project decision that standard Illumina adapters and primers need no exact
study revision, the bulk schematic now draws the library ends as 🟡 inferred standard
TruSeq chemistry:

- 🟢 MOESM1 bulk Adapter Ligation step 19 adds an “Illuminar Adapter”; step 18 uses a
  different adapter index for each split; the reagent list names “TruSeq PCR Primers”
  and KAPA HiFi HotStart Uracil+. The article's WGBS Methods and the GEO extraction
  protocol describe cytosine-methylated Illumina TruSeq adapters.
- 🟡 Adapter: TruSeq Universal Adapter `{{= illumina.TRUSEQ_P5_FULL }}` (3′ dT) and the
  5′-phosphorylated indexed strand `{{= illumina.CANONICAL_ARM_READ2 }}` + i7 +
  `{{= illumina.P7_RC }}` (Illumina Adapter Sequences 1000000002694 v00, TruSeq LT),
  drawn with 5-methyl-dC. Conversion precedes PCR, so the TruSeq primers can only
  anneal if the adapter cytosines are protected. The i7 is a
  {{= methyl_hic.INDEX_PLACEHOLDER_NT }}-position placeholder with an `unknown` feature.
- 🟡 Conversion changes only the drawn junction cytosines (unprotected); the arms keep
  their sequence.
- 🟡 PCR: TruSeq-compatible P5 primer `{{= illumina.TRUSEQ_P5_FULL }}` and P7 primer
  `{{= methyl_hic.P7_PRIMER }}` on the converted contact strand (`PCRGeometry.exact`).
- 🟡 Readout: TruSeq Read 1, Index 1 and Read 2 contacts land on the daughter library;
  index acquisition is declared unassigned.

No published discrepancy surfaced: the bulk supplement names TruSeq primers for this
route. Still open: the F123 adapter stock (LT or HT), i7 member and width, index
acquisition and primer stocks. A matching sample sheet or index-read FASTQ for the
JL_D3 stems would resolve the i7 interval.
