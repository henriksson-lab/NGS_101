# scMNase-seq research notes

The source review, evidence record, and inferred oligo reconstruction are preserved in
the combined [scDNase-seq / scMNase-seq note](../scdnase-seq__10.1038+nature15740/01_scdnase-scmnase.md#scmnase-seq-supplementary-methods-moesm1).

The defining source for this protocol is Lai *et al.*, *Nature* (2018),
doi:[10.1038/s41586-018-0567-3](https://doi.org/10.1038/s41586-018-0567-3).

## Bounded primary-source check (2026-10-16)

Inspected: Original PMC8353605 JATS54–59; original MOESM1 PDF text27–48.

Added 23-cycle index PCR, 160–300 bp E-gel selection and source paired-end HiSeq2500 read roles. Removed upstream schematic as adapter evidence and assumed i7 acquisition; canonical geometry and six-base width remain illustrative. Public page records summarized recovery stages.

Deferred: Cited adapter method33 (Barski); exact adapter identity, index width and run lengths; graph recovery stages. This is a capped check, not a full source audit or confirmation of missing information.

## Source-owned graph migration, 2026-10-18

Replaced shared nuclease_accessibility recipe with a local scMNase graph. Added the source-described stop/proteinaseK and DNA recovery steps. No carrier assumption inherited from scDNase. Physical universal-adapter end geometry remains unavailable; inferred TruSeq end-prep/adapter/primer drawings are conditional references only. Removed the six-base illustrative index length from molecular declarations and use an unknown-length structured cell-index role. PCR source limitation references the actual ligated precursor, while the plan preserves source paired-end read roles and leaves run/index acquisition unknown.

Source scope: Lai etal.2018 published Supplementary Methods MOESM1 PDF pp2–3, extracted lines27–46: cell lysis/CaCl2, MNase incubation, SDS/EGTA stop/PK, phenol–chloroform/ethanol/glycogen recovery, cited universal-adapter ligation,23cycle indexPCR,160–300bp E-gel and paired-end HiSeq2500.

Deferred: Cited universal-adapter method33 Barski etal. remains deferred; exact study adapter/indexed primer identities and index length remain unassigned; Exact input-output molecular reaction relations and read/index cycle mask remain unresolved. This bounded check accepts no missing-information claim.

## Bounded universal-adapter review — 2026-12-03

The published Supplementary Methods pp. 2–3 specify universal adapter
ligation and cite Barski et al. 2007 as ref. 33. Barski Experimental
Procedures pp. 835–836 describe PNK/Klenow end repair, a protruding 3′ A,
and subsequent Solexa adaptor ligation. The graph derives an inferred
complementary 3′ dT ligation end and marks the two sealed insert junctions.
The exact adapter arms and terminal modifications remain unresolved.
[Barski original](https://doi.org/10.1016/j.cell.2007.05.009)

The deposited mESC sample GSM2906179 instead names Jin et al. 2015.
Jin's Methods describe Illumina-kit library preparation and their own
two-stage amplification. The model follows the published scMNase
Supplement for the reported 23-cycle indexing workflow. The sample
record does not establish a different terminal base or justify assigning
the Jin oligo stocks, PCR stages or carrier to the Lai graph.
[GSM2906179](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2906179)
[Jin original](https://doi.org/10.1038/nature15740)

The full TruSeq adapter and read site drawings remain illustrations.
Exact study adapter, primer and index identities and sequencing
acquisition were not recovered in this pass. No reads were sampled.


## Universal-adapter orders in the ligation step

Lai Supplementary Methods pp. 2–3 cite Barski’s Solexa ligation.
The deposited mESC sample GSM2906179 instead cites Jin’s 2015 method.
Jin’s library-preparation paragraph points to Hu et al. 2013 (ref. 29).
Hu’s Total RNA-Seq section specifies Illumina Multiplexing Sample Prep
Oligonucleotide Kit 1005709 for the DNA-library step. Illumina document
1000000002694 v22 gives these full orders for the kit candidate:

- 5′-ACACTCTTTCCCTACACGACGCTCTTCCGATCT-3′
- 5′-/5Phos/GATCGGAAGAGCACACGTCT-3′

The candidate has a 12-bp stem and a 3′ dT overhang. The ligation view
shows the full donor next to the retained dA-tailed fragment and carries
both adapter strands into the conditional product. This evidence
supports the candidate without assigning a native lot, primer occupancy
or sample index. No reads were sampled in this review.

[Deposited mESC sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2906179) ·
[Jin Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4697938/) ·
[Hu Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3805781/) ·
[Illumina adapter orders](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsMultiplexOligo.htm)

## Published route and deposited GB3722 preparation

Lai’s published Supplementary Methods (pp. 2–3, extracted lines 36–45)
cite Barski for universal-adapter ligation and select library fragments of
160–300 bp. The GB3722 mESC extraction record cites Jin for adapter ligation,
specifies circular carrier DNA during recovery and reports selection of
200–300 bp. The schematic follows the publication’s general route. The
GB3722 description applies to that deposited sample. Its citation chain
supports the conditional comparison to Illumina kit 1005709.
[Lai Supplementary Methods](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41586-018-0567-3/MediaObjects/41586_2018_567_MOESM1_ESM.pdf) ·
[GEO GB3722 extraction record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2906179)

### Kit primer roles and the GB3722 archive

Hu names kit 1005709 and its Multiplexing Sample Preparation Guide.
The guide’s February 2011 revision D, pp. 3, 9 and 25–27, distinguishes
InPE 1.0, InPE 2.0 and an index primer carrying six index bases. The
vendor oligo table (v22, pp. 100–101) prints a shorter 3′ annealing
sequence on the index primer than on InPE 2.0. The inferred kit view
now shows the three separate primers. The study index member, study
PCR contacts and the revision used by Hu remain unassigned.
[Illumina guide, Rev. D](https://manualzz.com/doc/10606272/illumina-pe-930-1002--pe-102-1001--pe-102-1002-dna-sequen...) ·
[Illumina oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsMultiplexOligo.htm)

The linked GB3722 run SRR6426710 is paired-end HiSeq 2500. A bounded SRA
`vdb-dump` of `READ`, `READ_LEN` and `READ_TYPE` in spots 1–2,048 found
two 50-base biological reads in every sampled spot. A mate-specific
exact search used the first 18 bases of the reverse complement of the
opposite multiplexing sequencing primer, then extended the match.
The two consecutive blocks of 1,024 spots each contained matches on
both mates. The longest exact span was 31 bases on each mate. This
supports the sequenced adapter-arm intervals for GB3722. Physical stock,
index acquisition, instrument cycles and prior trimming remain open.
[ENA run record](https://www.ebi.ac.uk/ena/browser/view/SRR6426710) ·
[GEO processing metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2906179)

## Which adapter strands are shown

The open page prints both kit 1005709 vendor orders, including the 5′
phosphate and the terminal T of the other strand. The inferred library
retains a paired six-position index window for that reference. The deposited
GB3722 read-through supports reference intervals adjacent to the insert.
Assignment of the complete kit, actual study index and acquisition settings
remains open. The published preparation follows Barski and selects 160–300 bp.
Deposited GB3722 follows a different preparation through Jin and selects
200–300 bp. The visible route depicts the published branch and uses the
vendor adapter as a compatibility reference. Optional digest, recovery,
conditional contacts and primer orders are under their own labels.
[Published Supplementary Methods](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41586-018-0567-3/MediaObjects/41586_2018_567_MOESM1_ESM.pdf) · [Illumina oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsMultiplexOligo.htm) · [GSM2906179](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2906179)

## Kit 1005709 primers in the PCR (2026-12-20)

🟡 The index PCR now uses the three kit 1005709 primers as inferred inputs
(Illumina 1000000002694 v22, pp. 100–101): Multiplexing PCR Primer 1.0
`AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT`, PCR Primer 2.0
`GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT` and PCR Primer, Index 1
`CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTC`. Primers 1.0 and 2.0 land on the
two ligated adapter arms. The index primer anneals to the 13-base Read 2
start added by Primer 2.0. Index 1 (`CGTGAT`, read as `ATCACG`) represents the
12 kit indexes. 🔴 Lai et al. and the cited Barski and Jin methods print no
primer orders, and Lai et al. do not list the index each cell received or the
run cycle counts.
