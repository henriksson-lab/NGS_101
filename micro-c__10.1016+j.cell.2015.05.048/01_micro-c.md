# Micro-C

Hsieh T-HS, Fudenberg G, Goloborodko A, Rando OJ. “Mapping Nucleosome Resolution
Chromosome Folding in Yeast by Micro-C.” *Cell* 162, 108–119 (2015).
doi:[10.1016/j.cell.2015.05.048](https://doi.org/10.1016/j.cell.2015.05.048).

Evidence: 🟢 stated by the defining paper · 🟡 computed molecular consequence · 🔴 unknown.

## 1. What it is

Micro-C is a chromosome-conformation library protocol in which MNase replaces the
restriction enzyme used by Hi-C. Crosslinked chromatin is digested mostly to
mononucleosomes, the heterogeneous DNA ends are repaired and biotin-labelled, and nearby
nucleosomes are proximity-ligated. Paired reads from the two genomic ends identify a
contact at nucleosome-scale resolution. 🟢

This page models the original budding-yeast Micro-C protocol. Micro-C XL adds an extended
protein–protein crosslinker and is a separate 2016 variant.

## 2. Sources read

- 🟢 The open primary article, PMCID **PMC4509605**, including Methods sections
  “Chromatin digestion and end repair,” “Proximity ligation,” and “Library preparation
  and sequencing.”
- 🟢 The paper’s Figure 1 overview and description of the two-stage ligation-product
  purification.
- 🟢 [Published Supplemental Experimental Procedures](https://ars.els-cdn.com/content/image/1-s2.0-S0092867415006388-mmc1.pdf)
  §§3B, 6C, 6E and 7 identify T4 PNK, the 3-base inline barcode, PE1.0/PE2.0
  for PCR and the PE-50 recipe.
- 🟡 [Illumina Adapter Sequences v22](https://support-docs.illumina.com/SHARE/AdapterSequences/1000000002694_22_ilmn-adapter-sequences.pdf)
  p. 100 supplies the orders for the named obsolete PE primers and the PE
  Adapters `5′ P-GATCGGAAGAGCGGTTCAGCAGGAATGCCGAG` and
  `5′ ACACTCTTTCCCTACACGACGCTCTTCCGATCT`. The model uses them for the
  inferred barcoded adapter and PCR contributions (section 5).

## 3. Workflow

1. 🟢 Fix budding yeast with **3% formaldehyde for 15 min**, quench with 125 mM glycine,
   spheroplast, and digest with MNase to **>95% mononucleosomes**.
2. 🟢 Stop MNase, concentrate the chromatin and dephosphorylate with Antarctic phosphatase.
3. 🟢 Treat crosslinked chromatin with **T4 DNA polymerase, PNK and ATP** to leave phosphorylated 5′
   single-stranded termini. MNase is sequence-independent, so these are heterogeneous;
   Micro-C has no fixed restriction-junction motif.
4. 🟢 Add **biotin-dCTP, biotin-dATP, dTTP and dGTP** to make biotinylated blunt dsDNA.
   🟡 Which positions acquire biotin is determined by each genomic overhang; the shared
   end-repair function derives those positions rather than assigning a fixed motif.
5. 🟢 Dilute 0.5–1 µg crosslinked chromatin to 10 mL and proximity-ligate with T4 DNA
   ligase. Contact products contain an internal, biotin-labelled blunt ligation boundary.
6. 🟢 Heat-inactivate ligase, reconcentrate, then treat with **100 U exonuclease III for
   5 min**. This eliminates labelled ends of unligated DNA while internal junctions are
   protected.
7. 🟢 Reverse crosslinks overnight with proteinase K, purify DNA, treat with RNase A and
   gel-select **250–350 bp** products.
8. 🟢 End-repair with End-It, dA-tail with exonuclease-minus Klenow and ligate
   the inline-barcoded adapter with Fast-link DNA ligase.
9. 🟢 Capture adapter-ligated DNA on streptavidin beads. This second selection separates
   biotin-bearing ligation products from undigested dinucleosomal DNA.
10. 🟢 PCR-amplify on beads for approximately **12–15 cycles** using Phusion and the
    named paired-end primers. The detailed protocol gives Illumina PE-50.

## 4. Molecular distinctions from restriction Hi-C

- Micro-C fragmentation is by MNase around protected nucleosomes, not by a sequence-
  specific restriction enzyme.
- T4 DNA polymerase first resects ends to 5′ overhangs and then fills them to blunt ends.
- Both dATP and dCTP are biotinylated; there is no invariant `GATCGATC`-like junction.
- Specificity comes from two selections: exonuclease III against unligated terminal
  labels, then streptavidin capture of internal labelled junctions after adapter ligation.

## 5. Final library and sequencing

🟡 Barcoded adapter (2026-12-20). Supplement §6C ligates a “3bp In-Line
barcoded adapter” and §6E amplifies with PE1.0/PE2.0. The model draws a
barcoded Illumina PE Y adapter, marked inferred. Adapter A is the full PE
adapter A, the barcode and a 3′ dT. Adapter B is 5′-P, the barcode
complement, one A, then the full PE adapter B. Placing the barcode between
the complete arms and the insert lets both PE primers pair over their full
arms, whose 3′ ends are …CCGATCT. Any position inside the arms would put
mismatches under those primers. A bounded read check supports the placement.
The check sampled the first 100,000 spots of SRR1980064 (GSE68016, BY4741_rep11,
ENA fastq), a PE-50 run deposited as 47-nt mates. Both mates begin with T in
95% of reads (position 2 W-rich), consistent with a removed 3-nt barcode
followed by the adapter dT. The first 20,000 spots of SRR1980064's sibling
run SRR1980054 (BY4741_rep3-1, 2×100) show neither a fixed first T nor a
barcode before the read-through adapter. That run shows insert–A–GATCGGAAGAGCGG
in Read 1 and insert–A–GATCGGAAGAGCGTCG in Read 2, i.e. plain PE adapter
arms. It therefore appears to come from an unbarcoded or differently
processed library and does not contradict the arms. The barcode sequences
themselves are not printed (placeholder NNN). Reads are kept under
`$CHEM_DATA/reads/micro-c__10.1016+j.cell.2015.05.048/`.

```
PE1.0-derived end · NNN · T · nucleosome A DNA · variable ligation junction · nucleosome B DNA · A · nnn · PE2.0-derived end
```

Read 1 and Read 2 begin at opposite genomic ends. They are mapped separately to recover
the contacting nucleosomes; the variable proximity junction generally lies inside the
insert rather than defining either read start. 🟢

## Bounded primary-source check (2026-10-16)

Inspected: Original PMC4509605 JATS115–150, especially119–135.

Added Antarctic phosphatase before T4-polymerase resection and paired 50-base reads. MNase and exonuclease products remain unresolved molecular products rather than presumed physically discarded molecules.

Deferred: Original NIHMS694804 supplement1 DOCX and remaining supplements; exact adapter choice; full terminal chemistry. This is a capped check, not a full source audit or confirmation of missing information.

The workflow now draws the opposed dA tails and representative sealed
A/T junctions before bead capture. The dT donor end is inferred from the
source dA-tail route. Since 2026-12-20 the arms and primer sites are drawn
from the inferred barcoded PE adapter (section 5).

The original yeast “Chromatin digestion and end repair” Methods
describe T4 DNA polymerase treatment with ATP before supplementation
with biotin-dATP, biotin-dCTP, dTTP and dGTP. The graph now shows
those nucleotides as the molecular inputs for fill-in and keeps the
earlier ATP input attached to end processing.

## Recovered publisher supplement

The supplemental method includes PNK in §3B. The selected model follows
one phosphorylated 5′ end through fill-in. Section 6 names the inline
adapter and PCR stocks. Section 7 documents the PE-50 recipe, while the
article’s mapping section describes extracting 50 bases from each mate.
Any separate index acquisition remains unresolved.

The defining article gives a 125 mM glycine quench. Supplemental §1 gives
250 mM as the final concentration and lists a 2.5 mM stock. The preparation
of crosslinked input therefore retains a source discrepancy.

[Original Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4509605/)
