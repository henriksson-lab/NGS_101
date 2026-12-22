# Apt-seq

Defining original: **Combined aptamer and transcriptome sequencing of single cells**, DOI[10.1038/s41598-018-21153-y](https://doi.org/10.1038/s41598-018-21153-y).

Capped source/model pass,2026-10-29. Private and incomplete;structural graph validity is separate from source completeness. No missing-information claim has passed the two-reader gate.

## Originals inspected

- `s41598-018-21153-y_PMC5811598.xml`: Published article Methods85–99 and Results/Fig1: aptamer folding/staining, five washes, source Drop-seq capture, Maxima DNA/RNA copying classes, 13cycle joint PCR, aptamer-specific Nextera overhangs and MiSeqv3 paired-end acquisition.
- `s41598-018-21153-y_supp_41598_2018_21153_MOESM1_ESM.pdf`: Published SI Tables1–2, originalpp3–4: TD05 sequence and flanks, printed B followed by21A, aptamer-specific Nextera-tailed primers, smartPCR primer and mixed DNA/rGrGrG TSO. Rendered originalp3 confirms printedB and bold identity region.

## Chemistry and scope

🟢 The original Apt-seq uses DNA affinity aptamers whose own sequences identify the binders. The local sequence example is TD05; it does not stand for the other seven panel members or guarantee specific binding. Aptamers are folded in PBS/Mg/glucose at95°C5min then ice10min, pooled, incubated with mixed Ramos/3T3 cells30min on ice, and washed through five cold centrifugation/resuspension cycles. These are physical cell/wash separations, not computational enrichment.

🟢 The source uses Drop-seq cell/bead droplets and polyT capture. MaximaHMinus produces two distinct classes: cDNA–RNA hybrids from RNA and barcoded double-stranded aptamer DNA from DNA templates. Calling both ordinary RNA reverse transcription would erase the aptamer's physical identity. Full historical bead polymer, cell-barcode/UMI widths and workup details remain unassembled; no current Drop-seq or inDrops recipe is substituted.

🟢 Source joint PCR is13cycles, with aptamer-specific primers at1:20 relative to the smartPCR primer. The aptamer primers append `GTCTCGTGGGCTCGG`; short aptamers are expected by the source to experience little Nextera tagmentation, but this is not enforced as perfect exclusion. The mixed sample receives tagmentation; no unreported physical RNA/aptamer separation is invented. Further processing follows the cited Drop-seq original/protocol. MiSeqReagentKitv3 paired-end acquisition is reported; cycles, sample-index identities and exact read-primer geometry remain unassembled. In-silico aptamer/transcript separation is not physical library fractionation.

🟢 Published TD05: `AAGGAGCAGCGTGGAGGATA AACACCGTGGAGGATAGTTCGGTGGCTGTTCAGGGTCTCCTCCCGGTG TTAGGGTGTGTCGTCGTGGT BAAAAAAAAAAAAAAAAAAAAA`. The original table renders B immediately before the21A tail. It is retained as the printed constrained nucleotide class (C/G/T), not interpreted as a biotin modification or silently replaced by a fixed base. The recognition sequence carries feature identity; neither that identity nor the tail is a per-molecule UMI.

🟢 Published TC/TD/TE Nextera primer: `GTCTCGTGGGCTCGGAAGGAGCAGCGTGGAGGATA`;smartPCR `AAGCAGTGGTATCAACGCAGAGT`;TSO `AAGCAGTGGTATCAACGCAGAGTGAATrGrGrG`. The final three TSO guanosines have RNA sugars; they are not silently rendered as an all-deoxy oligo. Aptamer folded-state assertions end after copying/amplification, not carried as a predicted PCR-product structure.

Component ancestry: Methods99 explicitly follows Drop-seq (ref13) and its online protocol(ref70) with listed modifications. That supports the bead/capture/library operational relationship only; whole later recipes remain unread. The source mentions inDrops software adaptation for analysis; this does not establish inDrops molecular preparation inheritance. The2025 JACS Apt-seq homonym is not used as authority or a second counted entry.

## Deferred originals and questions

- Direct cited Drop-seq defining original and online protocol ref70; full historical workflow and cleanup/index steps
- Complete bead, cDNA/aptamer product, end geometry and sequencing primer/run declarations
- Remaining source-linked chemistry originals and independent review

## Validation

Local source transcription and physical branch/state checks are recorded in the source-review JSON. Full chemical products,library completion and complete source coverage are not established.

## Bounded publication follow-up (2026-10-30)

The required `unassembled` source/geometry item remains uncovered. Main Methods99 explicitly cites the Drop-seq defining original and online protocol; reference70/text543 identifies the latter as Macosko,Goldman andMcCarroll, Drop-Seq Laboratory Protocol **v3.1 (2015)**, http://mccarrolllab.com/dropseq/. No later revision is substituted. The source-positive summary of joint library production does not waive that real historical finishing obligation or the unassembled whole bead/product/read scope.

Limited private fixes preserve the actual bead primer introduced once during encapsulation as co-present components through capture and copying; no second fresh bead addition is implied. The Maxima step is now explicitly a compound source-positive RNA-dependent/DNA-dependent copying and template-switch operation, because the DNA aptamer is not an RNA template. Whole occupied products and exact nucleotide/priming relation remain unassembled. The source13-cycle joint PCR is typed as PCR using its known primer classes and functional polymerase/nucleotide components of aggregate actual supplies, without an invented enzyme identity, dose, stock recipe or thermal program. Folding, binding and dilution are physical operations, not DNA copying.

A literal reviewed input/step inventory replaces runtime graph enumeration and deliberately excludes the unread downstream continuation. No captured/fluorescent or opaque molecular product is promoted to sequencing-ready DNA. Existing published main/SI scope only; no new originals, acquisition, absence claim or completed whole-library geometry. Notes status remains a source-scope hold.


🟡 The joint Maxima reaction shows the RNA/cDNA and aptamer DNA
components in one preparation. The PCR boundary uses those same
components as its template reference. Nextera acts on the co-amplified
preparation, with no physical separation of the two library classes at
that step. Exact occupied products and downstream priming remain open.

## Cited bead capture and downstream handoff

The defining Methods and its Supplementary Tables 1–2 were checked against
the cited Drop-seq laboratory protocol v3.1, dated 28 December 2015. The
protocol's p. 3 primer table specifies the bead-side SMART handle,
12-position cell barcode, eight-position UMI, and 30-base dT region.
The private view uses that reference to show a selected 21-base contact
between the 3′ dT footprint and the TD05 tail. It preserves the printed
constrained B before the aptamer tail and leaves the distribution of
binding registers unresolved. Cell and molecule identities remain
separate from the aptamer's own feature identity.

Pages 18–19 specify the predecessor's Nextera neutralization, a PCR with
separate New-P5-SMART and N70X primers, and AMPure cleanup. The original
Drop-seq paper's Supplemental Experimental Procedures also use the hybrid P5
primer and a Nextera index primer followed by AMPure recovery. The local
schematic shows these inherited operations on the joint library. Apt-seq's
paired-end MiSeq v3 acquisition is local to the defining paper. The chosen
N70X member, occupied precursor and mixed product structures, and cycle
mask remain open.
[Cited Drop-seq v3.1 protocol](https://mccarrolllab.org/wp-content/uploads/2015/05/Online-Dropseq-Protocol-v.-3.1-Dec-2015.pdf) · [Original Drop-seq paper](https://doi.org/10.1016/j.cell.2015.05.002)

The private preparation now shows the TC/TD/TE primer on the copied TD05 flank. Published Supplementary Tables 1 and 2 give the shared flank and the ordered primer. If Maxima copies the complete flank, the terminal PCR contact pairs and the Nextera tail remains unpaired. The opposite contact, actual occupied molecules and full mixed PCR products remain open. [Defining Methods and supplementary tables](https://pmc.ncbi.nlm.nih.gov/articles/PMC5811598/)

## Primer-derived aptamer tail and transcript fragment end

The joint PCR already supplies the sequencing-related tract to the
representative short DNA aptamer. The later Nextera treatment supplies
the corresponding tract to the separate transcript-derived fragment.
The paper describes escape from tagmentation for the short aptamer as
an expectation. The paired MiSeq Methods and read analysis support the
joint DNA aptamer and RNA transcript readout, while the Data Availability
statement directs readers to request the study data from the authors.
Exact read lengths, index acquisitions and occupied primer contacts
remain open. [Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC5811598/)

## Aptamer read path is not explained by the standard layout (2026-12-21)

🟡 Computed from the printed primers: the aptamer PCR primer adds only
the 15-base Nextera s7 tract (`GTCTCGTGGGCTCGG`) directly before the
aptamer flank. The transcript class gets s7 plus the 19-base mosaic end
from tagmentation. The standard Nextera Read 2 primer (s7 + mosaic end)
ends in the mosaic-end portion, which has no partner on the aptamer
class (3′ mismatch). The Nextera Index 1 primer keeps a 15-base 3′ match
to s7 but its 5′ mosaic-end portion is unpaired. The standard Drop-seq layout (custom Read 1 for barcode/UMI, Nextera
Read 2) therefore cannot by itself read aptamer identities. Either an
unreported custom primer was used or Read 1 ran through the barcode, UMI
and dT30 into the aptamer. The run cycles are not reported and the data
are available only on request, so `native_miseq_acquisition` stays open.

## Joint library and readout (2026-12-22-drawing)

🟡 Both library classes are now computed from printed orders. Published SI Tables 1–2 give
TD05, the s7-tailed TC/TD/TE aptamer primer, the SMART PCR primer and the TSO. The cited
Drop-seq v3.1 protocol (oligo table p. 3; pp. 18–19) gives Barcoded Bead SeqB,
New-P5-SMART (`P5 + GCCTGTCCGCGG + SMART + AC`, printed T*A*C), Read1CustomSeqB and names
Nextera N70X, drawn with the standard Nextera i7 layout and an unreported member.
The aptamer library is P5–spacer–SMART–AC–barcode–UMI–dT30–V–TD05 (reverse complement)–s7
(rc)–i7–P7. The transcript library carries the Tn5 9-base duplication, mosaic end and s7.

🟡 Readout. Read1CustomSeqB gives the cell barcode (cycles 1–12) and UMI (13–20). On the
aptamer class the Nextera Read 2 primer has no 3′ match, because s7 is followed by the
aptamer flank rather than the mosaic end (computed; selftest). The aptamer starts after the
first 51 bases of Read 1. The paper matches three overlapping 20-mers per aptamer anywhere in
a read, which fits either a long Read 1 or an unreported custom primer. Cycle counts and
index acquisition are not reported; the data are available only on request, so no reads
could be checked.
