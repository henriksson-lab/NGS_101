# ini-seq

Defining DOI: https://doi.org/10.1093/nar/gkw760.

## Actually inspected sources

🟢 Published PMC5137433 Fig1/main54 and Methods62–80; published File010SI FigS1–S8 and TableS1(qPCR) scope. Whole-bundle mandatory primer scraper run; hits are reading aids and not independent evidence. Superseded preprints, when automatically fetched, are not read or used.

## Scope and boundaries

Selected DIG-labelled cell-free origin initiation, not EdU/BrdU live-cell timing. Standard assay conditions/nuclei preparation defer to cited sources; source ChIP-seq sample-prep kit version and molecular library/read geometry remain unreviewed. qPCR validation primers inTableS1 are not NGS adapters. No complete origin specificity or uniform DIG incorporation assumed.

## Readout

Source HiSeq2000; exact acquired read roles/cycles/index members unassigned. Enrichment near origins is not a direct physical read of replication initiation nucleotide.

The private graph records source-known operations, while unresolved exact molecular geometry is an explicit model boundary. This capped pass is not a complete source review or a missing-information audit.

## Source-known route and material retention

🟢 MainMethods64/68: source lateG1EJ30 nuclei are prepared under named predecessor methods and incubated15min in the cell-free replication assay with proliferatingHeLa extract andDIG-11-dUTP. Ice-coldPBS stops the reaction; centrifugation recovers nuclei. Sarcosinate buffer/proteinaseK2mg/ml55°C18h→phenol/chloroform→RNaseA200µg/ml37°C1h→secondphenol/chloroform preserves physical peptide/RNA products until their actual extractions. Sonication yields100–1000bp, then centrifugation removes debris; this is the source input pool.

🟢 AntiDIG/ProteinGDynabeads2hRT, sixLiCl/Igepal/deoxycholate washes and twoTrisNaCl washes precede bead transfer and twice15min65°CSDSeleution. Input andIPDNA receivephenol/chloroform andethanol recovery, then the source historicalIlluminaChIP-seq kit andHiSeq2000. The graph represents input/IP separately, and does not confuse this with qPCR validation. The kit boundary remains opaque: no end-repair/adapters/PCR/run defaults are borrowed merely because a kit is calledChIP-seq.

DIG is an affinity chemistry marker, not a molecular identifier. New nascent DNA remains separate from parental templates. Source records incomplete initiation and elongating-background nuclei, so no ideal specificity/completeness is assumed.

## Direct predecessor targets

MainMethods64/68 cite ref27Krude2000,10.1074/jbc.275.18.13699 (cell-free initiation/nuclei conditions) and ref28Krudeet al.1997,10.1016/s0092-8674(00)81863-2. These exact originals are deferred; matching replication assays do not establish a whole-library ancestry edge toOK-seq/Repli-seq. The named historicalIlluminaChIP-seq sample-preparation kit/version remains an unreviewed original target; no absent-sequence claim.


## Bounded publication adjudication — 2026-10-30, batch 18

🟢 10million isolated lateG1EJ30nuclei undergo15min cell-free initiation with DIG11dUTP. IcePBS/nuclearrecovery/proteinaseK/extractions/RNaseA precede100–1000bp sonication. AntiDIG-coupledProteinGIP and matched input remain distinct; sourceuncoupledbeads are anothernegativecontrol, not the inputDNA. SourceHiSeq2000 acquisition is named but exact read roles/cycles/indexes and historicalkit library producer remain unreviewed. This is cell-free origin mapping, not live-cellEdU/BrdUtiming.

Soluble proliferating HeLa extract is now a physical molecular source supply, not merely a condition; no purified replication-enzyme inventory is invented. Input and IP historical kit allocations are physical molecular supplies with packaging/stock count unassigned, not an invented master mix. A literal reviewed inventory records actual main-source input/IP operations; no source inventory is generated from graph nodes or graph calls.

🟡 Original pending_originals is untouched and uncovered: cell-free assay/nuclei preparation and historical IlluminaChIP-seq kit originals. Physical aggregate kit inputs are not the actual full NGS manufacturing producer, and input/IP library-role states are not assigned sequencing terminals. Exact historical versions, read/index geometry and source control/preparation obligations remain unresolved.

The curator-written inventory is literal and does not enumerate graph construction. The original broad required source item remains uncovered; nothing is excluded, renamed or satisfied through an opaque endpoint. BisMapR UDG base excision is not complete physical DNA disposal, and ini-seq matched input is not the uncoupled-bead negative control. No source information is claimed confirmed absent.

Closed inspected scopes: Published PMC5137433 main XML/PDF: Methods62–80 actual nuclei/cell-freeDIGlabel/proteinaseK/RNaseA/shear/IP/input/workup and historicalkit delegation; actualFigure1PDFp3 original initiation/IP/NGSconcept; Published supplementaryFile010PDF: Actual originalTableS1p9 complete validationPCRprimer role rows; p13TableS1–S3 captions and S1–S8legend scope, no genomicNGSadapter substitution; Published supplementaryFile011XLSX: Firstsheet/title identity and initial coordinate-row scope only: TableS2ini-seqpeakcoordinates, not a kit/primer original; biological coordinate data not adopted.

No additional originals were acquired, no predecessor or kit recipe was imported, and no shared architecture was changed. Existing private builders remain stable and have no finished-page markers.

## Sequential IP elution and library input

The defining Methods (PMC5137433 text lines 70–72 and 80) specify two
SDS-buffer elutions from the captured beads, followed by organic
extraction and ethanol recovery of the IP and input DNA. The second
elution consumes the residual first-elution beads. The model carries
both released portions into one IP workup, an inference from the
reported single IP preparation. Residual bead material and the
historical Illumina library kit internals remain unassigned.

## Historical kit and input run follow-up

The defining Methods (PMC5137433 line 80) specify the Illumina ChIP-seq sample
prep kit and HiSeq 2000. Illumina’s historical kit support identifies catalog
IP-102-1001 and guide 11257047 Rev. A. The guide’s pp. 7–12 specify phosphorylated
blunt end repair, a 3′ dA tail paired to the adapter’s 3′ T, adapter ligation,
gel selection and PCR. The paper does not give a catalog number or guide
revision. The guide supports a candidate contact, while its study applicability,
complete oligo sequences and PCR geometry remain open. The bundle scraper
surfaced 19 candidates, from the supplement’s validation oligo table.
[Illumina guide](https://support.illumina.com/content/dam/illumina-support/documents/documentation/system_documentation/cluster_station/11257047_ChIP_Sample_Prep.pdf)

PRJEB12207 links the EJ30 input sample SAMEA3716453 to SRA experiment
ERX1268792 and run ERR1195479. That record identifies single-end reads and
a Genome Analyzer IIx, whereas the paper identifies HiSeq 2000. The private
preview uses the single-end layout specifically for the matched input and
shows both instrument reports. The IP read layouts and index/cycle settings
were not resolved in this pass. No read sequences were sampled.
[Input BioSample](https://www.ncbi.nlm.nih.gov/biosample/SAMEA3716453) · [Input SRA record](https://www.ncbi.nlm.nih.gov/sra/ERX1268792%5Baccn%5D)

## Cited cell-free assay and molecular inputs

The defining Methods 64 and 68 delegate the nuclei preparation and cell-free
assay. Krude (2000), Materials and Methods p. 13700, describes a buffered
mixture of ribonucleoside and deoxyribonucleoside triphosphates, human nuclei,
and a HeLa cytosolic extract. The private model now follows nascent DNA
synthesis from those source roles. It keeps the DIG-11-dUTP tracer separate
from the rest of the nucleotide pool and represents the catalytic activity
within the one supplied cytosolic extract. The model uses the defining
ini-seq EJ30 nuclei and the local 15-minute incubation with DIG-11-dUTP.
The cited original's alternative tracer and longer reference incubation
belong to its own experiments.
[Krude (2000), Materials and Methods](https://www.jbc.org/article/S0021925819807408/pdf#page=2)

Krude et al. (1997), pp. 117–118, documents the earlier human nuclear
preparation and DNA synthesis protocols. The HeLa synchronization and
separate experimental nuclear-extract supplementation in that study
do not establish the corresponding EJ30 preparation or an extra
ini-seq stock. The exact local reaction concentrations, full nuclei
preparation, occupied genomic synthesis geometry, and historical kit
revision remain open. No sequencing reads were examined.
[Krude et al. (1997), Experimental Procedures](https://www.cell.com/article/S0092867400818632/pdf#page=9)


The physical input and IP libraries now have separate sequencing
endpoints. The input endpoint uses the single-end layout in the deposited
run. The IP endpoint records reported HiSeq 2000 acquisition with its
layout unassigned. The exact kit lot, primer contacts and cycle and index
settings remain open.

## Kit end reference and archive scope

The private preview now shows the opposed 3′ dA tails for the historical
kit reference next to each of the independent input and IP library boundaries.
The study kit edition and occupied adapter remain open. The project archive
also reports a single-end HiSeq 2000 run, ERR1195481, alongside the Genome
Analyzer IIx runs. The run summary leaves the IP replicate assignments open.

[ENA study](https://www.ebi.ac.uk/ena/browser/view/PRJEB12207)

Illumina 11257047 Rev. A, pp. 5–6, identifies Adapter Oligo Mix
1000521 and separate PCR primer stocks 1000537 and 1000538 in that
historical reference kit. Their stock identifiers help delimit follow-up
source review for both independent native libraries. The study's exact kit
revision and occupied sites remain unassigned.
[Historical Illumina guide](https://support.illumina.com/content/dam/illumina-support/documents/documentation/system_documentation/cluster_station/11257047_ChIP_Sample_Prep.pdf)

## Sequencing archive scope

The original published Methods describe HiSeq 2000 acquisition. The ENA
PRJEB12207 run table identifies the independently submitted EJ30 input
ERR1195479 as single-end on Genome Analyzer IIx and reports 11437561094
bases over 143723548 deposited reads, a mean of about 79.6 bases. Its
two other runs are both single-end, on Genome Analyzer IIx (ERR1195480)
and HiSeq 2000 (ERR1195481). The run table does not assign the two run
accessions to the paper's IP-A and IP-B labels. The aggregate input
count does not fix a programmed read length or index mask. No reads were
sampled.
[Matched input SRA record](https://www.ncbi.nlm.nih.gov/sra/ERX1268792%5Baccn%5D)
[ENA study](https://www.ebi.ac.uk/ena/browser/view/PRJEB12207)
