# OS-Seq: bounded source-qualified chemistry

[Defining DOI](https://doi.org/10.1038/nbt.1996).

Myllykangas et al. (2011), **Efficient targeted resequencing of human germline and cancer genomes by oligonucleotide-selective sequencing**, Nature Biotechnology29,1024–1027. The operational main source is the version-qualified author manuscript PMC4336783. The actual published supplementary Methods (MOESM13) control the inspected literal oligos/modifications and source molecular-event explanation. Its historical heading *A streamlined and high-throughput targeting approach for human germline and cancer genomes using Oligonucleotide-Selective Sequencing* is retained with the actual printed nbt.1996 DOI; a title difference does not establish a chemistry conflict. Final main comparison remains ordinary unread scope.

The positive preparation boundary is reengineering the flow-cell D-primer lawn into target-specific capture primers, then using genomic-template extension and C-primer bridging before cluster amplification. This is different from in-solution capture/OS-panel selection alone and from modern generic Illumina library construction.

Originals read: associated main Methods68–98 and source explanation34–38; published SI Methods1–5/literal primer tablep2 (original PDFp3 rendered /tmp/osseq22-primer-table.png), including C/D modified primer identities and single-primerPCR. Two originals only; actual probe tables4/5 and program exports acquired but unreviewed. Mandatory scraper32candidates/3files; rendered table and source text verified selected whole oligos. No third original was used to fill gaps by similarity.

🟢 Unindexed source adapter top `CGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCxT`; bottom `p-GATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCG`, where `x` is a phosphorothioate bond and `p` is5′phosphate. The top's terminalT is a nucleotide after that bond. Canonical Illumina substrings are imported, not retyped. SourceAdapter derives the antiparallel bottom and Scene verifies pairing/3′T geometry. Unindexed and indexed stocks differ: indexed top contains the common handle, six-base sample index and an extra terminal PS-T; the complementary indexed bottom starts with reverse-complement index plus the paired common handle. The unindexed paired core stops before its terminalT. These different lengths are not normalized into one invented stock.

🟢 Source sample indexes are `TGCTAA` (normal tissue),`AGGTCA` (tumor),`AACCTG` (NA18507 multiplex). They are fixed sample labels, not UMIs; structured features mark both complementary index-bearing segments in the optional stock constructor. Default graph is the unindexed column-probe OSSeq366 reference case, not an assignment of all options to one specimen.

🟢 Library construction:1ugDNA→CovarisE210R500bpmean→50ulend repair withKlenow/T4polymerase/T4PNK,dNTP/ATP,25°C45min→Taq/dATPtailing80ul,72°C15min→FermentasPCRpurification→T4ligase2000U25°C1h with sourceT-overhang adapter→Fermentaspurification→**one** Ad_top amplification primer/PhusionHotStart,20–22cycles→Fermentaspurification/quantification. Full genomic junctions and precise cycle choice remain unassembled. Separate adapter-stock annealing85→20°C then4°C avoids source short hairpins; it does not add a high-temperature step to the ligated genomic preparation.

🟢 The independently prepared GAIIx C/D flow cell has C-primer2-deoxyuridine and D-primer8-oxoguanine plus surface attachment; their historical cluster processing is not replaced by a modern standard-lawn constructor. Column-synthesized target-specific oligos are denatured95°C5min, loaded100nM30ul/lane, annealed96→40°C18min and used as **templates** to extend immobilized D primers. Original probe templates/inactive complementary strands are denatured and washed away, leaving new covalent primer probes. Target-specific40mers are selected genomic recognition sequences, not random molecular identifiers. Their actual complete panel is unreviewed.

🟢 Library aliquot22.5ul40–56.6ng/ul is denatured95°C5min and diluted to30ul; unused library stock stays unresolved. Capture65°C20h onto the modified lawn is followed by v4extension/denaturation/wash of original genomic templates. No fresh free D-primer stock is invented at capture; primers already reside covalently on the input lawn. Subsequent96→40°C18min bridging allows the source12base library tail to hybridize with C, and polymerase extends both C and captured DNA into two surface-bound molecules before bridge amplification/cluster processing. Whole modified-surface intermediates remain unassembled.

OSSeq366 uses GAIIx PE40 andOSSeq11k PE60; Read1 reports captured genomic DNA while Read2 derives from the synthetic primer probe. They are not assumed to be two independent genomic ends. Array-synthesized probe production is a separate source option: uracil-primer amplification/excision yields mature capture stocks, but that whole route is not silently inserted into the column-probe graph. Printed U/2-deoxyU/8oxoG and PS/phosphate modifications are preserved in notes; no source-template update is inferred from canonical sequence similarity.

Historical Illumina surface kit/program details, optional sample-index run layout, actual target-panel membership and complete molecular states remain open. No predecessor origin is curated beyond the explicit technology adaptation to source Illumina surface primers; no recipe is inherited. No source absence or full chemical validation is claimed.

## Single-primer library PCR

Published Supplementary Methods p. 4 shows the unindexed duplex after adapter ligation and places Ad_top_FC_capture_A_tail inward at both ends. The model carries this duplex through cleanup and computes both primer landings from one declared oligo species. The genomic insert stays sequence-unknown. Capture and flow-cell read geometry remain open.

## Surface sequencing reference

Supplementary Methods steps 4–6 show both surface partners and the
two sequencing-primer contacts. In the unindexed OS-Seq-366 reference,
Read 1 approaches the captured human genomic interval and Read 2 starts
at the synthetic 40-base probe. The acquisition plan records 40 bases
for each mate. The diagram shows the conditional CDKN2A_1 surface construct
with unspecified adjoining genomic bases. Exact cluster processing,
modified surface primer inventory and selected probe-panel membership
remain open.
[Version of record and Supplementary Methods](https://www.nature.com/articles/nbt.1996)

```
{{duplex: chem.protocol_graph().materials["library"].state}}
```
## Selected CDKN2A_1 probe and matched archive

Published Supplementary Table 4 lists the CDKN2A_1 target-specific
40 bases. The extent of the compatible surface copy derives from the
printed target and common D and Read 2 tracts in Supplementary Methods
pp. 3–5. The selected singleplex view shows this inferred probe pair and
the adjacent copied genomic region, whose flanking bases remain open.
[Published Supplementary Table 4](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnbt.1996/MediaObjects/41587_2011_BFnbt1996_MOESM14_ESM.pdf)

The source reports 40-base genomic Read 1 and 40-base probe-identifying
Read 2 for OS-Seq-366. The matching unindexed NA18507 experiment SRX092160
lists run SRR331904 with one fixed 40-base forward read. The archive
record leaves retention of the reported Read 2 open.
[Matched archive record](https://www.ncbi.nlm.nih.gov/sra/SRX092160)


## From captured DNA to the opposite flow-cell primer

In the original Supplementary Methods p. 5, the captured DNA pairs to C
through 12 bases at its adapter-derived 3′ end. The model now checks that
contact on the output of the D-linked genomic copy and passes the paired
intermediate into bridge extension. The initial lane and retained
cluster identify different read entries. The published paired layout
assigns genomic sequence to Read 1 and probe identity to Read 2. The
matched NA18507 archive SRR331904 records only one 40-base forward read,
so the availability of the probe-identifying mate in that deposit remains
open. [Original supplement](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnbt.1996/MediaObjects/41587_2011_BFnbt1996_MOESM13_ESM.pdf)

## Cluster-station programs and version of record, 2026-12-20

The published MOESM16 programs (OSSEQ_program_p1.xml and p2.xml, “Use ONLY
for V4 Cluster kits and Phusion”) were read. Program 1 hybridizes the
OS-oligos with a 96→40 °C ramp, extends and strips with NaOH, then
hybridizes the library at 65 °C for 20 h before a second extension. Program 2
is the PhiX/standard V4 bridge amplification, linearization, blocking and
Read 1 primer hybridization. Both match the modelled steps. The GAIIx V4
cluster chemistry is standard vendor chemistry under the 2026-12-20 rule.

## Version of record, 2026-12-20 (user-supplied)

The user supplied the Nature Biotechnology article (`user_os_seq_nbt.1996.pdf`)
and MOESM13–16. 🟢 The four supplements are byte-identical (md5) to the
copies already read. The published Online Methods were compared sentence by
sentence with the accepted manuscript PMC4336783 Methods: apart from page
furniture, every sentence is present unchanged, including fragmentation, end
repair, dA tailing, the T-overhang adapter ligation, the single-primer PCR,
probe-lawn modification, 65 °C/20 h capture, 12-base C-primer bridging and
GAIIx 40 × 40 paired-end acquisition with v4 reagents. The published Methods
state a 6-base optional index in the adapter and a 7-base tag in
demultiplexing; the seventh base is consistent with the adapter's base after
the index and is not treated as a conflict. The `pending` hold is discharged:
the model's oligos come from the published Supplementary Methods, the steps
from the published Methods, and the GAIIx V4 cluster and sequencing chemistry
is standard vendor chemistry. [Published article](https://doi.org/10.1038/nbt.1996)
