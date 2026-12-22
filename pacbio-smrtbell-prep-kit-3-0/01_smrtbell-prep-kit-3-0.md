# PacBio SMRTbell prep kit 3.0

## 1. What it is

The selected PCR-free human WGS preparation caps both ends of a repaired long DNA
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

🟢 Rev09 step 5.1 substitutes a selected plate 96A indexed adapter for the standard adapter. The 96A insert places bc2002 at well B1 of product 102-009-200. The same product is drawn in WGS training Rev03 p. 24 with a 10-base duplex barcode, a 5-base duplex pad nearer the insert and a single 3′ dT. The linked FASTA identifies the 3′ arm of bc2002 as `5′-TGCATGTCAT GAGTA T-3′`. Reverse complementation gives the opposite paired arm toward the loop as `5′-TACTC ATGACATGCA-3′`. The same commercial plate number 102-009-200 appears on the 2021 PacBio comparison, p. 14, with its exact loop and bordering C/G pair. Combining that figure with the official bc2002 stem and overhang reconstructs the complete base order `5′-TACTCATGACATGCAC TTTTCCTCCTCCTCCGTTGTTGTTGTT G TGCATGTCAT GAGTA T-3′`. The 27-base loop is bracketed by the labeled C/G pair. [PacBio 101-742-600 Version 04, p. 14](https://web.archive.org/web/20240423100327id_/http://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Multiplexed-Microbial-Library-Prep-Customer-Training.pdf#page=14) [96A insert](https://www.pacb.com/wp-content/uploads/Insert-SMRTbell-adapter-index-plate-96A.pdf) [WGS training p. 24](https://www.pacb.com/wp-content/uploads/Whole-genome-and-metagenome-library-preparation-using-SMRTbell-prep-kit-3.0-training.pdf#page=24) [Plate-index FASTA](https://www.pacb.com/wp-content/uploads/SMRTbell_adapter_indexes.fasta_.zip)

The 3′ dT pairs with the insert 3′ dA during ligation. The closed model preserves these two bases as part of the continuous circuit at each cap. The same indexed adapter is used at both insert ends. This diagram is scoped to the named plate 96A option of SMRTbell prep kit 3.0, with Revio SPRQ downstream. The separate HiFi prep kit 96 can use the same plate and has its own preparation procedure.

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
a 100 µL SMRTbell bead cleanup; Sequel II/e libraries go to SMRT Link Sample Setup. The Standard sequencing primer anneals at an adapter. One productive polymerase follows the closed template through one
insert strand, the opposite hairpin, the other insert strand in reverse-complement
orientation, and back through the first hairpin for another circuit. The post-binding Qubit measurement uses a separate 1 µL aliquot. The remaining library is diluted for the sequencing reagent plate using SMRT Link.

The selected Revio SPRQ bundle uses Standard sequencing primer 102-797-700 according to its kit insert. The 2021 plate comparison shows a compatible historical primer on the same loop. The sources keep the ordered bases and occupied register of the current Revio Standard stock open. [PacBio Revio SPRQ polymerase kit insert](https://www.pacb.com/wp-content/uploads/Insert-Revio-SPRQ-polymerase-kit.pdf)

## 6. Open questions

- Exact Revio Standard sequencing primer, occupied contact register and first copied base.
- Optional gel-based size selection, <10 kb 1X cleanup and Short Read Eliminator branches
  are described but not drawn in the graph.

The 2026-12-03 recheck compared the defining Rev09 adapter-ligation section with the cached 96A insert and the named-index reference on p. 39. The indexed subroute uses that shared commercial reagent only. No public sequencing reads were analyzed.

### Retained indexed adapter interval

The selected illustration uses the Rev09 indexed option with a plate
96A bc2002 adapter. The published local index interval follows the
closed molecules through bead purification, nuclease treatment, size
selection and Revio preparation. The two terminal stems are placed in
the published orientation. The first copied base for the selected Revio
Standard primer remains unassigned.
[PacBio procedure 102-166-600 Rev09](https://www.pacb.com/wp-content/uploads/Procedure-checklist-Preparing-whole-genome-and-metagenome-libraries-using-SMRTbell-prep-kit-3.0.pdf)
