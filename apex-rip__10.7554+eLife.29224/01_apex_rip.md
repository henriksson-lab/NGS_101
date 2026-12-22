# APEX-RIP

Kaewsapsak et al.(2017), *Live-cell mapping of organelle-associated RNAs via proximity biotinylation combined with protein-RNA crosslinking*. DOI https://doi.org/10.7554/eLife.29224 .

🟢 Publisher eLife v1 VOR XML, MethodsPartsI–III source516–540 inspected. Supplementaryfile5 original construct/qRT-PCR primer sheets inspected; those primers are not assigned as NGS adapters. Mandatory bundle scraper run; two large data workbooks skipped by the default scan, explicitly not evidence of missing oligos. No chemistry reading of alternative archived manuscript/preprint versions. One bounded pass, no absence audit.

Source optimizedBP-first/quench/crosslink route is selected; alternative Mito and crosslink-first order experiments remain separate branches. BP500µM30min37°C; H2O2final1mM1min; azide-free ascorbate/Troloxquench1min;0.1%formaldehyde crosslink-quench1+9min; glycine125mM5min; washes/harvest. Local protein biotinylation and subsequent RNA–protein crosslinking differ physically from direct RNA biotinylation. No guarantee every recovered RNA directly binds a uniquely tagged protein.

RIPA lysis, sonication,15,000gclarification and NLBdilution precede20%input allocation and streptavidin2h4°C. Eight source washes precede ProteinaseK/sarcosine42°C1h then55°C1h. Proteolysis yields peptide/remnant-bearing RNA classes, not automatic complete reversal/removal. RNACleanXP→DNaseI37°C30min→RNACleanXP follows. Input/control routes remain separate physical libraries.

RiboZeroGold procedure is partly explicit in this source: removal mix68°C10min/25°C5min, magneticbeadbindingRT5min/50°C5min, recover RNA-containing SUPERNATANT. The graph may represent that source-established partition, unlike opaque unreviewed kits. RNACleanXP then elution into19.5µlTruSeqv2ElutePrimeFragmentmix, kit from Incubate RFP. The inferred RNA fragmentation, priming and two cDNA synthesis phases are separate graph steps. Exact ordered oligos remain unassigned. Unique-indexlibraries pool equimolarly,≤10perpool, HiSeq2500rapidPE50plusindex. No UMI/index architecture or uninspected kit chemistry assumed.

## Bounded publication follow-up (2026-10-30)

The required `pending_library` item remains uncovered: historical library finishing, Ribo-Zero reagent geometry and full polymer/read assembly still require review. The study does not identify a TruSeq v2 guide revision or exact index membership. No modern kit or alternate labeling order is substituted.

The limited fixes preserve the optimized BP-first route: labeling medium is aspirated, the azide-free quench is incubated1min and removed, then the first crosslink-quench solution is applied1min and removed before a fresh solution is applied9min. BP, oxidant, quench reagents, formaldehyde and glycine are molecular contributors distinct from conditions. This does not borrow the azide-containing crosslink-first alternative.

RNA-QA material is separated after DNase cleanup and before the selected RiboZero contribution; the source Bioanalyzer assay does not heat-cool the RNA. The32.5µl prepared-bead contribution retains an unassembled upstream90µl-slurry wash/resuspension interface, without inventing a57.5µl remaining stock. RNA remains in the actual recovered supernatant. The19.5µl ElutePrimeFragment mixture is an explicit molecular eluent after RNACleanXP retention, rather than an invented prior water elution or known fresh primer recipe. Residual cleanup material retains an unresolved fate.

DNA-HS library-QA material, the selected equimolar pool contribution, untransferred library stock and final two-lane loading contribution are now distinct. Other actual source library contributions remain external prepared boundaries; source-equimolar pooling does not consume the entire own library stock by assumption. Exact normalization volumes, index width and per-lane allocations remain unassigned. The20% input control remains separately unresolved and is not pooled as a molecular normalizer.

A literal reviewed subset replaces any implication of full historical kit reconstruction. The same one publisher-version1 original was used, without new acquisition or source expansion. Eight affected checks and a temporary private render pass; no public builder or completion marker. Notes status remains a source-scope hold, with no absence claim.

## TruSeq v2 starting phase

The published Methods (PMC5730372 JATS line 539) identifies the
Elute, Prime, Fragment mix and the Incubate RFP entry point. The
corresponding [Illumina TruSeq RNA Sample Preparation v2 guide, 15026495
Rev F](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqrna/truseq-rna-sample-prep-v2-guide-15026495-f.pdf)
describes the random-primer component and first- and second-strand
synthesis (pp. 20–26 and 59–66). The model uses that catalog-linked
sequence of phases while leaving the exact study revision, short- or
high-sample variant, finishing oligos and priming sites unresolved.

## Private TruSeq v2 workflow

The published Methods, Part III, delegates library preparation beginning at
Incubate RFP. Illumina guide 15026495 Rev F describes the same downstream
phases in its low- and high-sample protocols (pp. 26–42 and 66–85). The private
schematic uses those common phases to show cDNA purification, repair to blunt
ends, adenylation of both 3′ ends, complementary 3′ dT adapter ligation,
ligated-material cleanup, PCR enrichment and final cleanup. The symbolic
duplex preserves end polarity while leaving the insert sequence and length
unassigned. The guide gives the ligating base and identifies the supplied
PCR Primer Cocktail. The study guide revision, sample variant, exact indexed
adapter, complete junction and primer contacts remain open. The
`pending_library` publication hold applies to the study-specific implementation
and full polymer/read assembly. The upstream Ribo-Zero reagent geometry also
remains open. Public reads were not analyzed in this pass.

## Ribo-Zero probe capture

Ribo-Zero guide 15066012 v02, printed pp. 12–13, identifies the removal
solution as probes that hybridize to rRNA and describes their capture on
magnetic beads. The workflow carries the hybridized material into bead
capture and follows only the recovered supernatant into RNA cleanup.
The study's smaller reaction and RNA Clean XP workup take precedence
over the guide. Individual probe sequences and carryover remain open.
[Illumina reference guide](https://jp.support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/ribosomal-depletion/ribo-zero/ribo-zero-reference-guide-15066012-02.pdf)

## Sequence-bearing TruSeq enrichment product

Published Part III and the Key Resources Table identify TruSeq RNA
Sample Preparation Kit v2 (RS-122–2001). The period Illumina adapter
reference includes TruSeq RNA v2 and supplies the universal adapter
arm now shown on a representative PCR product. The Rev F workflow
places PCR Primer Cocktail enrichment after adapter ligation. The
model shows two binding roles in that same cocktail and leaves their
actual contacts unresolved. The private view passes the visible
sequence check. The study-specific kit implementation, exact indexed
member, complete polymer and sequencing-primer placement remain open.
[Illumina Adapter Sequences v00, p. 16](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf#page=16)

## Indexed arm and acquisition

Illumina Adapter Sequences v00 pp. 16–17 lists the common sequence
intervals flanking the TruSeq v2 sample index. Rev F Tables 10–11
distinguish the six sample-sheet bases from the seventh cycle.
The private schematic shows the flanking intervals and an unassigned
six-base index on the representative library. The post-index boundary
remains open. (Correction, 2026-12-20: an earlier note said that v00
prints A after the six index-13 bases. The v00 row for TruSeq Adapter,
Index 13 reads `…CAC AGTCAA C AATCTCG…`, so its seventh base is C, as in
Rev F Table 10; there is no vendor discrepancy.) The APEX-RIP Methods report paired
50-base reads and index acquisition but give no index-cycle count.
The study-specific adapter member, actual primer contacts, and
complete historical kit implementation remain unresolved.
[Illumina v00 sequence reference](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf#page=16) · [Rev F index tables](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqrna/truseq-rna-sample-prep-v2-guide-15026495-f.pdf#page=120)

The retained indexed product keeps its representative adapter intervals through analytical QA and aliquot selection for pooling. On the separate TruSeq v2 reference, both standard read primers have sequence-checked inward contacts at the insert boundaries. The study run’s primer stocks and the index junction remain unassigned. [Illumina Adapter Sequences v00, pp. 16–17](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf#page=16) · [APEX-RIP Methods, Part III](https://elifesciences.org/articles/29224).

### Adapter-ligation cleanup before enrichment

The published Methods Part III directs the reader to TruSeq RNA
Sample Preparation v2 from Incubate RFP. Illumina guide 15026495
Rev. F, “Clean Up ALP” (LS pp. 36–38, HS pp. 78–80), stops ligation and
uses two successive AMPure XP recoveries. The first DNA eluate
enters the second cleanup, and the second eluate supplies enrichment
PCR. The reference graph now distinguishes those physical fractions
and follows a representative adapter-bearing cDNA strand through both.
The study’s exact kit implementation, occupied adapter and PCR
junctions, and run-primer geometry remain unresolved.
[Illumina TruSeq RNA Sample Preparation v2 Guide, Rev. F](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqrna/truseq-rna-sample-prep-v2-guide-15026495-f.pdf#page=52)

### Biotin phenol exposure and bead recovery

Part I places the biotin phenol preincubation before peroxide addition
in the same growth medium. The model now carries the exposure medium
into the oxidant step and leaves intracellular occupancy unassigned.
Part II separates streptavidin capture from the subsequent eight
washes. The bead flow-through and wash liquid are separate fractions,
and the washed complexes supply RNA release by proteolysis.
[Published Methods, Parts I–II](https://elifesciences.org/articles/29224)

🟢 The published indexed library pool feeds two HiSeq 2500 flow-cell lanes in rapid mode. The representative indexed molecule remains visible through pooling and loading. Lane distribution, occupancy and exact index cycle count remain open.

## Source follow-up

Published Part III separates measuring RNA concentration and integrity on the Agilent 2100 Bioanalyzer before Ribo-Zero from final DNA High Sensitivity library QC. The graph shows the RNA measurement on the allocated analytical material while the production RNA continues independently. Supplementary File 1 contains expression and enrichment analysis, with its column definitions.

## Source follow-up

Published Part III reports measuring the concentration and checking the quality of indexed DNA libraries with Agilent 2100 Bioanalyzer DNA High Sensitivity kits. The graph shows the measurement after aliquot allocation. The production library remains separate for equimolar pooling. The transparent reporting form and Supplementary File 4 provide experimental reporting and enrichment results rather than the library reagent specification.

### Checkpoint 3740 source follow-up

The published JATS version, Methods Part III, confirms the order of post-library Bioanalyzer quality assessment, equimolar pooling of up to ten indexed libraries, paired biological acquisition and subsequent indexing. Supplementary Files 2 and 3 supply downstream cell-compartment RNA enrichment results and comparator tables. The precise historical library oligo allocation and contacts remain open. [Published article and supplementary files](https://elifesciences.org/articles/29224)

The private workflow now reaches the loaded two-lane pool. It carries the
representative indexed duplex into the DNA quality-control aliquot as
well as the retained production stock. The exact kit revision, adapter
member and occupied primer sites still limit the preparation.

The primer panel derives from the regional library tracked into the actual pooled submission. The canonical Index 1 primer matches the conditional adapter arm immediately before the six sample-sheet index bases. The seventh cycle and the actual adapter variant and run primer stocks remain open. [Illumina v00, TruSeq v1/v2 and LT](https://dnatech.ucdavis.edu/sites/g/files/gdvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf).

The article links the experiment to GSE106493. The GEO series lists HiSeq
2000, and SRA experiment SRX3359948 identifies its two runs as HiSeq 2000
for the named mitochondrial RIP negative control GSM2838990. Published
Methods Part III specifies a HiSeq 2500 rapid run. The negative-control
records do not establish which runs used the reported preparation for
the positive samples. The preview uses the reported Methods acquisition.
No reads were sampled.
[Published Methods Part III](https://elifesciences.org/articles/29224) ·
[GEO GSE106493](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106493) ·
[SRA SRX3359948](https://www.ncbi.nlm.nih.gov/sra/SRX3359948%5Baccn%5D)

## Archived mitochondrial RNA library and independent input

The mitochondrial RNA-enrichment replicate 1 (GSM2838985, SRR6253025
and SRR6253026) and its independent input (GSM2838982, SRR6253019 and
SRR6253020) each contain two fixed 50-base reads per spot on HiSeq 2000.
The article's Methods Part III report two 50-base reads on HiSeq 2500
in rapid mode, followed by index acquisition. The exact archived
comparators confirm stored biological lengths but do not settle the
instrument discrepancy or assign acquired index cycles.
[APEX-RIP GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106493),
[Published Methods](https://elifesciences.org/articles/29224)

The compact route follows the retained blunt cDNA through conditional
dA-tailing, complementary adapter ligation, and entry of enriched DNA
into the indexed pool. The native 5′ phosphorylation state and
enrichment primer contacts remain open.

## Publication review (2026-12-20)

The `pending_library` hold covered the TruSeq RNA v2 library finishing and
read geometry. Under the 2026-12-20 rule for standard vendor chemistry it is
now discharged. The adapters, PCR cocktail roles and read and index primers
are standard Illumina TruSeq chemistry. They are drawn as 🟡 inferred from
Illumina Adapter Sequences 1000000002694 v00, with the study kit
(RS-122-2001, published Methods Part III and Key Resources Table) named.
The TruSeq Universal Adapter is on p. 16 and the indexed adapters on
pp. 16–17. The ligation-product view now shows the paired stems of the
forked adapter on both sides of the insert; the forked arms lie outside
the window. Illumina does not print the PCR Primer Cocktail oligos, so the
enrichment PCR carries a scoped primer exception. The per-sample index
member and the index-cycle count stay unassigned.

Directly cited predecessor: Hendrickson et al. 2016, *Genome Biology*
17:28 ([10.1186/s13059-016-0878-3](https://doi.org/10.1186/s13059-016-0878-3),
PMC4756407). APEX-RIP cites it for shearing and for proteolytic release
(Methods Part II). Its Methods (JATS lines 220 and 224) give the same
Branson sonifier program (10 % amplitude, 0.7 s on and 1.3 s off,
90 s total) and the same proteinase K and N-lauroyl sarcosine release at
42 °C and then 55 °C. APEX-RIP states its own volumes and replaces the
TRIzol and RNeasy work-up with RNAClean XP. The predecessor adds no
library-chemistry information, and the APEX-RIP values are modelled.

The page shows one discrepancy between authoritative records. The
Methods report a HiSeq 2500 rapid run, while the GEO and SRA records list
HiSeq 2000. It is declared as a `SourceDiscrepancy` on the loaded pool.
