# Oxford Nanopore Native Barcoding V14

## 1. What it is

The SQK-NBD114.24 workflow repairs and dA-tails genomic DNA, ligates a different
dT-tailed native barcode adapter to each sample, pools the samples, and ligates the
motor-bearing Native Adapter through the barcode adapter's cohesive end. It is PCR-free
and retains native base modifications.

Commercial defining source: Oxford Nanopore, “Ligation sequencing gDNA — Native
Barcoding Kit 24 V14 (SQK-NBD114.24),” **NBE_9169_v114_revX_15Jul2026** (the
revision read on 2026-10-17).

## 2. Sources read

- The genomic DNA protocol NBE_9169_v114_revX_15Jul2026 gives the end prep,
  barcode ligation, pooling, Native Adapter ligation and loading. It publishes
  all 24 barcode members and permits omission of the optional DNA control
  with the volume replaced by sample DNA.
  [Official SQK-NBD114.24 protocol](https://nanoporetech.com/document/ligation-sequencing-gdna-native-barcoding-v14-sqk-nbd114-24)
- The exact v14 product page describes an insert-facing dT end and a
  separate cohesive hook on each native barcode adapter. Its workflow
  figure depicts both genomic ends ligated to the barcode and then to
  the motor-bearing Native Adapter.
  [V14 product page](https://store.nanoporetech.com/native-barcoding-kit-24-v14.html)
  [V14 workflow figure](https://a.storyblok.com/f/196663/09b9f4ca67/nbd114_genomic_dna_workflow-4ujn7jlsr5zxyosetdkkst-4bf582be8a3ba234c4a7e4d91a8c5185.svg)
- The Chemistry Technical Document CHTD_500 v1 rev AV, §§14–16, prints
  both native-barcode analysis contexts, both Native Adapter DNA strands,
  and the association of the motor with the Native Adapter.
  [Oxford Nanopore Chemistry Technical Document](https://nanoporetech.com/document/chemistry-technical-document)

## 3. Molecular steps

🟢 FFPE repair and Ultra II end prep run together for 5 min at 20 °C and 5 min at
65 °C, yielding dA-tailed duplexes (400 ng per sample for more than four barcodes,
1000 ng for four or fewer). The selected endogenous DNA route fills the optional control volume with sample DNA. Each reaction is cleaned with
15 µl AMPure XP and 80% ethanol washes, eluted in water and quantified, and an
**equimolar mass of each sample** is taken into barcode ligation. A unique Native Barcode
is ligated to each sample with NEB Blunt/TA Ligase Master Mix for 20 min at room
temperature; EDTA stops each reaction; the **entire volume of every barcoded sample is
pooled** and cleaned with 0.4X AMPure XP, Short Fragment Buffer washes and water elution at
37 °C. Native Adapter is then ligated with NEBNext Quick Ligation Reaction Buffer and
Quick T4 DNA Ligase for 20 min at room temperature, followed by AMPure XP cleanup with Long
or Short Fragment Buffer washes (ethanol is prohibited because it denatures the motor) and
Elution Buffer at 37 °C.

🟡 Model correction (2026-10-17): the earlier model placed equimolar normalisation after
barcode ligation and omitted the EDTA stop and all three bead cleanups. The graph now
follows revision X: cleanup → equimolar sampling → barcode ligation → EDTA → pool →
cleanup → Native Adapter ligation → cleanup.

🟢 The kit description states that each native barcode adapter has a dT overhang for the
dA-tailed template and a cohesive end that hooks the sequencing adapter. The public
24-nt NB01 sequence is `CACAAAGACACCGACAACTTTCTT`; all 24 sequences are published in
the protocol.

🟢 The current Native Adapter top strand is `CCTGTACTTCGTTCAGTTACGTATTGCT`; its
published bottom strand is `ACGTAACTGAACGAAGTACAGG`.

🟢 The Chemistry Technical Document prints barcode flanking sequences “which add an
extra level of context during analysis”: forward `5′-AAGGTTAA-barcode-CAGCACCT-3′`,
reverse `5′-GGTGCTG-barcode-TTAACCTTAGCAAT-3′`.

## 4. Inferred fully adapted NB01 fragment

The current v14 figure places two native barcode adapters on a dA-tailed
fragment and shows Native Adapter ligation at both exposed hooks. In the
example, the printed NB01 forward and reverse contexts pair in one register,
leaving a 3′ dT at the insert-facing end and a six-base 3′ `AGCAAT` hook at
the other end. The dT pairs with the insert's 3′ dA. The `AGCAAT` hook pairs
with the `ATTGCT` overhang left by the two printed Native Adapter strands.
Those two contacts explain the fully ligated DNA duplex shown through
cleanup and loading. Exact manufacturing labels and the fraction of
molecules ligated at both sites remain open.

| DNA component | Sequence, 5′→3′ |
|---|---|
| Native Adapter top | `CCTGTACTTCGTTCAGTTACGTATTGCT` |
| Native Adapter bottom | `ACGTAACTGAACGAAGTACAGG` |
| Inferred forward NB01 arm | `AAGGTTAACACAAAGACACCGACAACTTTCTTCAGCACCT` |
| Inferred reverse NB01 arm | `GGTGCTGAAGAAAGTTGTCGGTGTCTTTGTGTTAACCTTAGCAAT` |

On one continuous strand the long Native Adapter DNA arm leads into NB01
and the genomic insert. The same strand continues into reverse NB01 and
the short arm of the opposite Native Adapter. The two terminal Native
Adapter sequences are present in this selected duplex model. The raw read
is variable in length; a read can end before the opposite barcode. The
exact motor position and raw/basecalled clipping boundaries remain open.
[Current vendor physical workflow and chemistry](https://store.nanoporetech.com/native-barcoding-kit-24-v14.html)

## 5. Final handling

The pooled ligation retains independent sample populations. Cleanup removes
the supernatant and washes, while individual end-class recovery remains open.
The 15 µL final eluate supplies a 1 µL Qubit sample before the amount of DNA
is selected by fragment length. Elution Buffer brings the chosen loading
contribution to 12 µL before Sequencing Buffer and Library Beads or Library
Solution are added. The flow cell is primed separately.
[Rev X end of library preparation and MinION/GridION loading](https://nanoporetech.com/document/ligation-sequencing-gdna-native-barcoding-v14-sqk-nbd114-24)
