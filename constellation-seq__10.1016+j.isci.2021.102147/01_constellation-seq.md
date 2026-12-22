# Constellation-Seq: selected published Drop-seq branch

Defining paper: Vallejo et al., *Resolving cellular systems by ultra-sensitive and economical single-cell transcriptome filtering* (2021), DOI10.1016/j.isci.2021.102147.

🟢 The distinct preparative change is targeted single-primer linear amplification after cDNA synthesis. This is a method entry, not an additional target-panel count. The selected Drop-seq branch omits TSO during reverse transcription; the10X branch begins from separately prepared amplified cDNA and is not merged into this graph.

🟢 Transparent Methods761–813 adds the last14bases of the SMART primer, `TATCAACGCAGAGT`, to each target-specific primer. The whole published TableS2 rows are declared by `chem.SOURCE_PRIMERS`; representative LDHB ordering is `TATCAACGCAGAGTGGTGTGAATGTGGCAGGTGTT`. Actual table orderings are retained, including repeated rows; general design-length guidance is not used to truncate them.

🟢 Selected operations: prepared no-TSO RT bead stock → aliquot2000beads(~100STAMPs) →50ul KAPA reaction with hybrid-primer pool →20rounds60°C linear extension → standard Drop-seq PCR/library continuation →two1:0.6AMPure purifications →analytical Bioanalyser →Nextera XT library preparation →NextSeq sequencing. The source's10uM pool wording does not establish a different stock/final dosing convention. One actual ReadyMix addition supplies co-present enzyme, structural nucleotide and buffer components.

🟡 Prior bead/cDNA construction, target binding sites, full products, historical PCR/tagmentation stocks and read landings are unassembled. A single known common handle does not authorize inheriting the whole Drop-seq construct. The aliquot remainder and analytical material have separate fates. No source absence, complete chemistry validation or public schematic readiness is claimed.

## Selected sources and review scope

- j.isci.2021.102147_PMC7900351.xml: Published main Results91/97/111 and supplemental-role list283–289; selected targeted-linear-amplification boundary.
- j.isci.2021.102147_supp_mmc1.pdf: Published transparentMethods761–813: primer design; no-TSO Drop-seq branch and standard comparator separated; 10X branch824–831 read only as alternate scope.
- j.isci.2021.102147_supp_mmc3.xlsx: Published TableS2 CDS52 actual whole source rows4–55; original workbook cells and extracted orderings checked.

This capped pass is not a complete source, linked-information, chemistry or absence audit.


## Linear product and cited Drop-seq follow-up

The intended linear product begins with the entire extension primer in its source 5′→3′ order. The private workflow shows the LDHB example from Table S2 row 4, with the exact common tract and target tract preceding an unspecified copied region. This is a local depiction of an intended product class. Full substrate, occupied site and conversion remain unassigned.

The original Macosko published Extended Experimental Procedures and Table S6 describe Nextera XT, its catalog number and custom PCR and sequencing oligos. Constellation-seq explicitly omits TSO at RT, adds a linear extension first, and supplies its own sequencing allocation. Its 14-base hybrid-primer tract is a subsequence of the original longer amplification handle. The reference does not establish which exact full primer bodies and Nextera revision were used in the adapted branch. No public sequencing reads were sampled.

The reference Drop-seq SMART PCR primer ends with the same 14-base tract
as the 5′ end of the targeting primers. It can pair to that tract after
a complementary copy has been made. The preview shows this conditional
contact, leaving first-cycle initiation, the opposite contact and exact
study primer stock unresolved. The selected NextSeq library has the
reported 20-base Read 1 and 50-base Read 2.
[Drop-seq laboratory protocol v3.1, p. 3](https://mccarrolllab.org/wp-content/uploads/2015/05/OnlineDropseq-Protocol-v.-3.1-Dec-2015.pdf#page=3).

## SMART PCR continuation after linear amplification

The published Transparent Methods, lines 801–812, follow the
target-specific linear extension with standard Drop-seq PCR for the
selected no-TSO branch. The December 2015 McCarroll Lab protocol
v3.1, pp. 3 and 16–17, identifies a single SMART PCR primer species
and the KAPA HiFi PCR ReadyMix. The model now represents that
reference PCR and its single oligo species as an inferred continuation
from the actual linear extension step. The primer's local match to
the copied SMART-derived handle stays conditional. The original
Drop-seq template-switching reaction and reference cycling program
do not establish the corresponding Constellation-Seq conditions.
Exact dual contacts, the occupied products, and the complete library
remain unresolved. No public sequencing reads were examined.
[Drop-seq lab protocol v3.1](https://mccarrolllab.org/wp-content/uploads/2015/05/Online-Dropseq-Protocol-v.-3.1-Dec-2015.pdf#page=16)

## Bead-side SMART contact

Macosko et al., Supplementary Table S6, lists the same complete
SMART PCR tract within both bead oligo orderings. The intended
Constellation-Seq linear product can present the complementary
tract at its far end if it copies through the bead-derived end.
A separate reference view now checks that full SMART contact.
The other view checks the same primer against the shorter
targeting-primer tract on a complementary copy. Both views
depend on the indicated copies being present. Actual dual-site
occupancy and the full no-TSO PCR product remain open.
[Macosko et al., 2015](https://doi.org/10.1016/j.cell.2015.05.002)

## Targeted human archive records

PRJEB41830 records ERR5295457 and ERR5295458 identify human
Constellation-Seq libraries with 20 and 50 targets, respectively.
Both NextSeq 500 deposits have fixed 20-base Read 1 and 50-base Read 2
lengths with zero standard deviation. The cited Drop-seq readout
establishes the paired identifier and transcript roles. The selected
Table S2 inventory has 52 rows. The archive leaves the exact row-to-run
mapping, original read cycles and the indexed library contacts open.
No reads were sampled.
[20-target SRA archive XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=ERR5295457&rettype=full&retmode=xml) ·
[50-target SRA archive XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=ERR5295458&rettype=full&retmode=xml)

## Delegated Drop-seq library and publication-hold review (2026-12-21)

The Transparent Methods state that Drop-seq library preparation was "performed
as described previously (Macosko et al., 2015)". They also say the Constellation
branch continues "the standard Drop-Seq protocol for library preparation with PCR
amplification and tagmentation". The schematic therefore takes the following
🟡 inferred components from Macosko Table S6 and the Extended Experimental
Procedures: the barcoded bead oligo (SeqB drawn), the SMART PCR primer,
P5-TSO_Hybrid, the Nextera N7 primer structure and Read1CustomSeqB. The LDHB
linear-extension product is drawn copying through the bead oligo, which
supplies the copied SMART tract for the first SMART PCR contact. The amplicon
then carries full SMART sites at both ends. After Nextera XT tagmentation, the
bead-end fragment is amplified with P5-TSO_Hybrid and an N7xx primer. Read 1
(20 bases) reads the cell barcode and UMI, and Read 2 (50 bases) reads the
targeted transcript. The study does not report its bead batch, so SeqA would use
Read1CustomSeqA. It also does not report the N7 index member.
