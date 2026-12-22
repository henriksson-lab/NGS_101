# icSHAPE — research notes

## Native graph scope — 2026-10-18 batch 11 and 2026-12-06 follow-up

One original was inspected: published Flynn2016 author-manuscript PMC4896316,
reagent/oligo list154–206; Procedure3–9, polyA13–17, click18–20, fragmentation/end
repair21–25, ligation/PAGE26–39 and RT/enrichment/release/circularization/qPCR/
selection40–68. Mandatory scraper found five hits in one file. The column workup and RNA quality
control remain bounded by the inspected Methods.

🟢 Selected NAI-N3 branch: acylation →cell harvest/TRIzol extraction/RNeasy midi cleanup →two polyA
selections/RNeasy →DIBO-biotin click/column →fragmentation/stop/column →FastAP+
PNK repair →T4RNA ligase1 with5′App adapter →column/RNA PAGE/column →SSIII
RT →streptavidin capture/five4MSHAPE+twoPBS washes →RNaseA/T1/H →DMSO95°C
elution/magnetic separation →SS-specific DNA column/cDNA PAGE/column →CircLigaseII
circle/column →Phusion real-time PCR →column/nativePAGE>150bp/column. RNA digestion
and physical magnetic/column/gel recovery remain distinct operations.

🟡 `/3ddC/` adds an actual terminalC residue to the adapter; it is not merely
an inert modification label. The source RT primer has5′P, `DDDNN–AACC–NNNN`, a
fixed DNA handle, two nonnucleotideiSp18 spacers separated byGGATCC, and its3′
annealing tail. D=A/G/T;5+4 random positions form one9-base UMI around the4-base
experimentalbarcode. Compound identifier features remain on native cDNA/circle and
PCR footprints. RNA2′O adducts/biotin and primer spacers are not copied as DNA bases.
Actual interrupted circularssDNA with residual linear/original classes entersPCR;
full first-cycle/loaded-primer geometry remains bounded.

🟢 Step68 permits75ntsingle-end and directs omission of standard6/8nt index
reads because identifiers are inline. SourceStep49 gives1µl1µM P3 in50µl but20mM
in its final-concentration column; those volumes imply20nM. The existing public
unit-discrepancy notice remains, with no assigned corrected concentration.

Deferred: delegated RNeasy midi workup details, full native circle/PCR/run-primer
assembly, class-specific residual recoveries and source unit resolution. DMSO
controls use their distinct biotinylatedadapter and are not synthesized by splitting
the selected NAI-N3 route. No accepted absence or review-status upgrade.


Primary protocol: Flynn *et al.*, *Nature Protocols* (2016), [10.1038/nprot.2016.011](https://doi.org/10.1038/nprot.2016.011) ([open author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC4896316/)). Defining application: Spitale *et al.*, *Nature* (2015), [10.1038/nature14263](https://doi.org/10.1038/nature14263).

## 1. What it is

In vivo click selective 2′-hydroxyl acylation and profiling experiment (icSHAPE) turns RNA flexibility into enriched reverse-transcription stops. NAI-N3 acylates accessible ribose 2′-hydroxyls and also supplies an azide for copper-free attachment of biotin.

## Sources read

- 🟢 The full protocol was read through reagent lists, steps 18–68, anticipated results and sequencing instructions.
- The source fetch command is `python3 tools/get_sources.py --doi 10.1038/nprot.2016.011`; publisher material remains external.

## Key oligos

- 🟢 Treated-sample 3′ adapter as printed: `/5rApp/AGATCGGAAGAGCGGTTCAG/3ddC/`. The protocol uses high-concentration T4 RNA ligase 1 to ligate this blocked, preadenylated adapter to repaired RNA 3′ ends.
- 🟢 The parallel DMSO-background 3′ adapter has the same bases with a
  different 3′ block: `/5rApp/AGATCGGAAGAGCGGTTCAG/3Biotin/`. The
  protocol's reagent list prints both; the modification difference must not
  be collapsed into a single generic adapter.
- 🟢 RT-primer-1 as printed: `/5phos/DDDNNAACCNNNNAGATCGGAAGAGCGTCGTGGA/iSp18/GGATCC/iSp18/TACTGAACCGC`.
- 🟢 The two random regions total 9 nt; `AACC` is the experimental barcode. The primer architecture supports later intramolecular cDNA circularization.
- 🟢 The same reagent list prints the P5-Solexa PCR primer
  `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT`
  and P3-Solexa PCR primer
  `CAAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTG CTGAACCGCTC TTCCGATCT`
  (source grouping spaces retained). These are full ordered PCR oligos, not
  merely kit role names.

## Construct-changing steps

1. 🟢 Modify living-cell RNA with NAI-N3; process a DMSO background in parallel.
2. 🟢 Click DIBO-biotin to the azide, fragment RNA to roughly 50–100 nt and repair its 3′ ends with T4 PNK.
3. 🟢 Ligate the 3′ RNA adapter, size-select, then reverse-transcribe with the barcoded RT primer.
4. 🟢 Streptavidin selection occurs after RT. RNases release cDNA from selected RNA–cDNA hybrids.
5. 🟢 Size-select cDNA, circularize it with CircLigase II, and PCR-amplify with Solexa primers.

## Final library and read layout

- 🟢 Standard single-end Illumina conditions are used; 75 bases suffice, and the normal external 6/8-base index read is omitted because the experimental barcode is inline.
- 🟢 The first 13 read bases are the 4-base experimental barcode plus 9 random bases. After trimming, the first mapped transcript base marks the RT stop; analysis shifts one nucleotide to identify the modified base.
- 🟡 The fully drawn P5/P3 library is one read-supported product under
  the C18-stop model. The ordered reaction mixture can also contain
  products outside that model.

## Bounded curation checkpoint, 2026-10-16

The defining original, including reagent lines140–164/202–206 and procedure Steps26–57, was checked again after the oligo scraper. The graph now uses T4 RNA ligase1 and places RT before streptavidin selection, with the published RNase/DMSO-heat release before circularization. Its adapter and both whole PCR primers are source-positive inputs. Exact template geometry and full gel/column recovery remain unassembled; the cap does not establish source absence.

**Published unit discrepancy:** in Step49's RNase elution table, the P3 primer row lists1µl of1µM stock in50µl total, while the final-concentration column says20mM. Dilution of the listed stock/volumes gives20nM. The page displays this internal inconsistency; the intended value remains unresolved and no corrected concentration is assigned.

## RNA isolation before poly(A) selection

Flynn et al. Procedure steps 4–9 specify TRIzol LS extraction, aqueous-phase transfer, and RNeasy midi cleanup. The graph shows these as consecutive operations on the treated RNA. The referenced RNeasy midi RNA Cleanup instructions and the study’s separate quality checks are outside this diagram segment.

### Published readout and barcode coordinates

The [publisher-formatted protocol](https://www.encodeproject.org/documents/8d2af6e5-2104-44c8-abd3-9ffc1894b621/%40%40download/attachment/nprot.2016.011.pdf)
prints the complete P5 and P3 primers and both non-nucleotide spacers
in the RT primer. The ordered `DDDNN–AACC–NNNN` stock is written in
the RT-primer direction. Its predicted Read 1 prefix, in the opposite
direction, is `NNNN–GGTT–NNHHH` (H = A/C/T).

The original protocol links a [Nanog demonstration FASTQ](https://raw.githubusercontent.com/qczhang/icSHAPE/175bd97170287d8a34901c85e4e85eaf38754271/data/test/hiseq.nanog.fastq).
I inspected the first 4,096 complete records from its first 1 MiB.
All 4,096 records have 100 bases and `GGTT` at one-based bases 5–8.
At bases 11–13, 4,052 reads match `HHH`. The 37-base legacy Illumina
opposite arm occurs in 2,470 reads. In 18 reads, the entire arm is
immediately followed by the full 24-base P7 complement. These are
counts in the inspected prefix of the example file.

The observed `GGTT` makes the example consistent with the DMSO barcode
listed in Step 70. This page instead shows the in-vivo NAI-N3 example
that Step 70 associates with read barcode `ACCT`. Its sample
barcode is inferred to be `AGGT` in the same RT-primer orientation.
The example read evidence establishes the prefix order and barcode
positions. The selected NAI-N3 stock order was not independently
listed. The author wrapper passes `5:4` to a compiled demultiplexer.
The observed FASTQ positions agree with the reported read location
without establishing the binary’s coordinate convention.
[Author demultiplexing wrapper](https://github.com/qczhang/icSHAPE/blob/175bd97170287d8a34901c85e4e85eaf38754271/scripts/splitFastq.pl) ·
[Author trim configuration](https://github.com/qczhang/icSHAPE/blob/175bd97170287d8a34901c85e4e85eaf38754271/configure)

### Circular template and final DNA

The model computes the longest matching 3′ RT-primer suffix on the
RNA adapter and the adapter-derived bases copied into cDNA. It
keeps both C18 chemical spacers in the real circular template.
The inferred founding P5 extension pairs through 19 bases of the RT
handle, copies across closure and stops before the second C18 linker.
The resulting continuous DNA provides the P3 contact across the
copied adapter and RT tail. Reciprocal extensions then recover the
full P5 and P3 termini in the candidate library. The source does
not measure spacer traversal or exclude competing products.

The standard Read 1 footprint on the modeled P5 arm reaches four
random bases, `ACCT`, five further identifier bases and then the RNA
sequence at the RT stop. The protocol recommends 75-base single-end
sequencing and omits the standard index read. The separate 100-base
Nanog demonstration is direct evidence of read orientation and
adapter sequence.

## Unresolved-primer round, 2026-12-20

The queue flagged the input label "P3 primer aliquot in the source elution mix; concentration
discrepancy unresolved". The P3-Solexa sequence was already modelled from the printed primer;
the label now names the primer only. The Step 49 concentration conflict stays declared as a
source discrepancy on the page. Reaction temperatures and times were moved out of the catalyst
labels (end repair, RNA ligation, RT, streptavidin capture, RNase release, CircLigase, click)
into separate condition inputs.
