# PacBio SMRTbell prep kit 3.0

## 1. What it is

PacBio's PCR-free WGS and metagenome preparation caps both ends of a repaired long DNA
duplex with hairpin adapters. The resulting SMRTbell is chemically one covalently closed
single strand folded into a dumbbell, allowing a polymerase to traverse both insert strands
repeatedly.

Commercial defining source: PacBio, “Preparing whole genome and metagenome libraries using
SMRTbell prep kit 3.0,” procedure **102-166-600 REV09 AUG2026**.

## 2. Sources read

- 🟢 PacBio procedure 102-166-600 Rev09, August 2026.
- 🟢 PacBio SMRTbell prep kit 3.0 training, 102-390-900 Rev03, November 2025.
- 🟢 Travers *et al.*, “A flexible and efficient template format for circular consensus
  sequencing and SNP detection,” *Nucleic Acids Research* (2010),
  doi:[10.1093/nar/gkq543](https://doi.org/10.1093/nar/gkq543), for the published SMRTbell
  topology and polymerase path.

## 3. Insert preparation

🟢 The WGS workflow recommends shearing to 15–20 kb (optionally after Short Read
Eliminator on gDNA), followed by a 1X SMRTbell bead cleanup. Repair buffer (8 µL), End
repair mix (4 µL) and DNA repair mix (2 µL) act for 30 min at 37 °C and 5 min at 65 °C
("Repair and A-tailing", procedure section 4). Training p. 6 draws a 3′ A on both insert
strands.

🟡 5′ phosphorylation is inferred from ligation competence; the procedure says only that
the step "repairs sites of DNA damage and prepares the sheared DNA for ligation".

## 4. Dumbbell formation and selection

🟢 The SMRTbell adapter (or, optionally, 4 µL of an adapter from SMRTbell adapter index
plate 96A, replacing it) is ligated with Ligation mix and Ligation enhancer for 30 min at
20 °C (section 5). The ligation is purified with 95 µL (1X) SMRTbell cleanup beads
(steps 5.9–5.22). Nuclease treatment (Nuclease buffer + Nuclease mix, 37 °C for 15 min,
section 6) "removes unligated DNA fragments and leftover SMRTbell adapter". A 3.1X
(155 µL) cleanup with 35% v/v AMPure PB beads then removes the nucleases and progressively
depletes fragments shorter than 5 kb (section 7, step 6.8); libraries <10 kb use a 1X
SMRTbell bead cleanup instead.

🟢 Rev09 step 5.1 substitutes a selected plate 96A indexed adapter for the standard adapter. The [plate 96A insert](https://www.pacb.com/wp-content/uploads/Insert-SMRTbell-adapter-index-plate-96A.pdf), p. 1, names bc2002 as a member of product 102-009-200. PacBio’s [103-418-100 Rev01 technical overview](https://www.pacb.com/wp-content/uploads/Technical-overview-PureTarget-repeat-expansion-panel-library-preparation-using-PureTarget-kit.pdf#page=39), p. 39, recites the SMRTbell index reference `bc2002 = TGCATGTCATGAGTAT` and places the same selected core in both terminal adapters. The ligation diagram uses bc2002 as a representative choice for this optional route, with precise core placement within the hairpin and the remaining sequence unresolved.

🟡 The adapter's 3′ T is inferred: the procedure and training establish a dA-tailed
insert and name the adapter design "Overhang" (training, Revio/Vega application table),
but neither prints the adapter terminal base. Fully closed SMRTbells survive nuclease
treatment because they have no free DNA ends (derived from the topology).

**Model correction (2026-10-17).** The graph previously went directly from ligation to
nuclease and called the nuclease product the final library. It now draws the post-ligation
1X SMRTbell bead cleanup and the post-nuclease 3.1X 35% AMPure PB size selection, and
labels the adapter T as inferred rather than source-stated.

🟡 `Dumbbell` makes the topology an invariant: top insert → right hairpin → reverse
complement insert → left hairpin → origin. Forward and reverse-complement passes and the
covalently closed path are derived from the one insert rather than entered separately.

## 5. Primer, polymerase and repeated passes

🟢 In anneal/bind/cleanup (ABC, section 8, Revio/Vega), the standard sequencing primer is
annealed for 15 min at room temperature, followed by sequencing polymerase for 15 min and
a 100 µL SMRTbell bead cleanup; Sequel II/e libraries go to SMRT Link Sample Setup. Both hairpin adapters carry
primer-binding sites. One productive polymerase follows the closed template through one
insert strand, the opposite hairpin, the other insert strand in reverse-complement
orientation, and back through the first hairpin for another circuit.

The full current adapter, standard sequencing primer, enzyme mix and polymerase compositions remain open. The schematic shows the primer-binding roles and polymerase path.

## 6. Open questions

- Adapter terminal base, complete indexed and nonindexed hairpin sequences, and standard sequencing-primer bases.
- Optional gel-based size selection, <10 kb 1X cleanup and Short Read Eliminator branches
  are described but not drawn in the graph.

The 2026-12-03 recheck compared the defining Rev09 adapter-ligation section with the cached 96A insert and the named-index reference on p. 39. The indexed subroute uses that shared commercial reagent only. No public sequencing reads were analyzed.

### Retained indexed adapter interval

The selected illustration uses the Rev09 indexed option with a plate
96A bc2002 adapter. The published local index interval follows the
closed molecules through bead purification, nuclease treatment, size
selection and Revio preparation. The vendor-order barcode is shown
as a regional view of each hairpin class, with its position and direction
around the complete circle unassigned.
[PacBio procedure 102-166-600 Rev09](https://www.pacb.com/wp-content/uploads/Procedure-checklist-Preparing-whole-genome-and-metagenome-libraries-using-SMRTbell-prep-kit-3.0.pdf)
