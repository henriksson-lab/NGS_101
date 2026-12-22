# Oxford Nanopore Rapid Sequencing V14 (SQK-RAD114)

## 1. What it is

SQK-RAD114 is Oxford Nanopore's PCR-free rapid genomic-DNA workflow: a fragmentation mix prepares DNA for rapid-adapter attachment immediately before loading.

## 2. Sources read

- 🟢 Oxford Nanopore Technologies, *Rapid Sequencing Kit V14 — gDNA (SQK-RAD114)*,
  RSE_9177_v114 Rev Q, 12 December 2025.
- 🟢 Oxford Nanopore Technologies, *Chemistry Technical Document*, CHTD_500 v1 rev AV
  (24 July 2026), rapid-based sequencing section 4, section 15 adapter sequences and
  section 16 kit reagents.

Bounded re-read 2026-10-17 (round breadth-first-14): protocol text lines 164–515
(identity, workflow, input DNA, library preparation) and CHTD lines 248–251, 379–417,
2068–2087 and 2120–2126. The same guide’s section 4 (lines 520–690) supplies the priming and library loading steps. The priming mixture enters through the priming port, and the separately prepared 75 µL library mixture enters through SpotON after priming is complete.

## 3. Molecular steps

1. 🟢 Fragmentation Mix (1 µl FRA) tagmentates 100–150 ng high-molecular-weight genomic
   DNA in 10 µl water for 2 min at 30 °C, followed by 2 min at 80 °C and brief cooling on
   ice (protocol section 3; the input-DNA section recommends ~100 ng).
2. 🟢 The transposase simultaneously cuts the DNA and installs transposase adapter
   sequences on the resulting ends (Chemistry Technical Document section 4 and the FRA
   reagent entry in section 16).
3. 🟢 Rapid Adapter is diluted {{= rapid_v14.RA_DILUTION_UL[0] }} µl RA +
   {{= rapid_v14.RA_DILUTION_UL[1] }} µl Adapter Buffer (ADB); 1 µl of this dilution is
   added to the 11 µl tagmented DNA and attaches to the tags for 5 min at room
   temperature in an enzyme-free reaction.
4. 🟢 There is no purification step: the library is stored on ice and mixed directly
   with Sequencing Buffer and Library Beads (or Library Solution) for loading. The
   Chemistry Technical Document attributes reduced output to the lack of purification
   and the presence of transposases. 🟡 The model therefore keeps candidate
   tagmentation products without a productive attachment end as an unresolved carried
   class in the loading mixture, with its abundance and sequencing competence unresolved.
5. 🟢 A motor protein on the sequencing adapter controls passage of the attached strand
   through the pore. No synthesis sequencing primer is used.

## 4. Evidence boundary

🟢 The Chemistry Technical Document publishes the Rapid Adapter strand as
`CCTGTACTTCGTTCAGTTACGTATTGCT`.

The Fragmentation Mix tag, complete motor-bearing assembly, attachment chemistry and
exact motor-bearing strand are not assembled in the current model. These are open
molecular questions; the old audit row named desired component information rather
than an identified inaccessible document. This is not a confirmed publication-absence
claim.

The attachment step displays the source-printed RA strand within the
adapted library component view. The tagged genomic fragment is drawn in
its own row, without a bond or pairing assignment at the junction.
The RA-specific entry of the chemistry document, rather than a sequence
match to another kit's oligo, supplies the depicted strand.

## 5. Final library and read entry

The sequencing adapter attaches to the FRA-derived tag and its motor
controls DNA passage through the pore. The library view displays the
known RA strand beside the tagged genomic DNA. The exact attachment
junction and motor-bearing strand remain open.

## 6. Linked QC and readout sources

The linked Input DNA/RNA QC, Flow Cell Check, Flow Cell Wash Kit, MinKNOW and
Data Analysis originals have been read separately. Their roles remain distinct:
input measurement, available-pore checks, removal of a previous library,
acquisition settings and conversion of current signal into basecalls. The
wash know-how document explicitly describes a nuclease digesting the existing
DNA library and its sequencing adapters. That wash is outside the construction
of the incoming SQK-RAD114 library. Its barcoded demonstration does not assign
barcodes to this unbarcoded protocol.

The original [Dorado read-trimming documentation](https://software-docs.nanoporetech.com/dorado/latest/basecaller/read_trimming/)
describes kit-aware removal of adapter or primer sequences from basecalled
reads. Its primer-based orientation and UMI features apply to specified primer
contexts; they do not provide a physical sequencing primer or UMI for
SQK-RAD114. The [basecalling overview](https://software-docs.nanoporetech.com/dorado/latest/basecaller/basecall_overview/)
also separates raw-signal processing from sequence processing. These software
snapshots describe processing capabilities; the graph does not choose a Dorado
version, trimming setting or analysis model.

The displayed RA strand documents the sequencing adapter. Retained
basecall ends depend on processing. No public sequencing reads were examined. The [BAM](https://software-docs.nanoporetech.com/output-specifications/latest/read_formats/bam/)
and [POD5](https://software-docs.nanoporetech.com/output-specifications/latest/read_formats/pod5/)
specifications describe output records and raw-signal containers, respectively;
they are separate from the unresolved physical adapter assembly.

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 The FRA tag is drawn as `GCTTGGGTGTTTAACC` + the 50-nt MuA transposon end, the sequence ONT's Dorado v0.7.0 searches for directly after the adapter in RAD114/ULK114 reads (class b; `AdapterDetector.cpp` l.66; same bases in the CHTD rapid-barcode flank, class a). The MuA identity (US9834811B2 SEQ ID NO:1) and the 3′-CA transfer to genomic DNA are inferred (class d). The printed RA top strand stays as class a.

🔴 Still not published by ONT (class e): the chemistry joining the Rapid Adapter to the tag, which bases meet at that joint, the tag's complementary strand, the adapter bottom strand and the motor. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
