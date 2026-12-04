# Telo-seq

## 1. What it is

Telo-seq selectively places an Oxford Nanopore motor adapter at the native human telomere end, so reads begin on the telomeric C-rich strand and proceed toward the subtelomere.

## 2. Sources read

- 🟢 Schmidt et al. (2024), *Nat. Commun.* 15:5149, [doi:10.1038/s41467-024-48917-7](https://doi.org/10.1038/s41467-024-48917-7): published PMC11189484 JATS (`s41467-024-48917-7_PMC11189484.xml.txt`) Results line 61 and Methods "Telo-seq library preparation" line 169; Supplementary Information (`..._MOESM1_ESM.pdf.txt`) Supplementary Table 7, lines 1780–1796. The bioRxiv preprint 10.1101/2023.11.28.569082 is superseded and not used.
- 🟢 Lai et al. (2017), [doi:10.1038/s41467-017-01291-z](https://doi.org/10.1038/s41467-017-01291-z), Methods “TeSLA for TL measurement” (published article, p. 12). Reference 24 supplies the original T4 ligation approach on undigested DNA. Telo-seq specifies its own telorettes, reaction composition, and downstream EcoRV route.
- 🟢 Oxford Nanopore, [TELO-seq requirements](https://nanoporetech.com/document/requirements/TELO-seq), current commercial implementation (additional, not defining).
- 🟡 Makarova et al. (2025), [doi:10.3389/fmolb.2025.1725112](https://doi.org/10.3389/fmolb.2025.1725112), comparative review.

## 3. Oligos and reaction order

🟢 Six 5′-phosphorylated telorettes share `AGCAATACGTAACTGAACGAAGT` and carry the six phases of an 18-nt telomere-complement arm. S1 is `ACTTCGTTCAGTTACGTATTGCTAGCAAT`.

The published Supplementary Table 7 (`MOESM1_ESM.pdf.txt`, lines 1780–1796) labels its third and fourth distinct telorette sequences both `T3`, then continues with `T5` and `T6`; there is no `T4` row. The Methods (JATS `.xml.txt`, line 169) say six phased adapters. The model keeps the fourth printed sequence as the fourth member because it supplies a distinct phase; whether the authors intended the label `T4` is unconfirmed. 🟢 (printed labels and sequences) / 🟡 (ordinal assignment)

🟡 Derived with the model: the first {{= len(teloseq.CORE) }} nt of S1 are the reverse complement of the telorette core (model check `S1 prefix == revcomp(core)`: {{= teloseq.S1_CORE_PAIRING }}), leaving a 3′ extension `{{= teloseq.S1_EXTENSION }}`. Figure 1A depicts this exposed part of S1 pairing to the complementary AMII cohesive end. The model derives the matching AMII tip from S1. The source does not print the complete AMII strand orders.

Reaction order and conditions (🟢 Methods line 169):

1. 🟢 15 µg genomic DNA + 20 µL telorette pre-mix (six oligos in equal parts, 1 µM) with 10,000 U T4 DNA ligase (NEB M0202) in 200 µL 1x rCutSmart + 0.4 mM ATP, 35 °C 16 h, then 65 °C 10 min. Telorettes anneal to the G-overhang and are ligated to the C-strand (Results line 61).
2. 🟢 80 U EcoRV-HF (NEB R3195), 37 °C 30 min; 65 °C 20 min.
3. 🟢 45 U Klenow Fragment (3′→5′ exo−) (NEB E6053) in 250 µL 1x NEBNext dA-tailing buffer, split into five 50 µL aliquots, 37 °C 30 min. The dA-tail on the blunt ends reduces concatemer ligation (Results line 61).
4. 🟢 1x v/v AMPure XP; elution in 190 µL water, 37 °C 15 min.
5. 🟢 Anneal S1 (100 nM) in 50 mM NaCl, 50 °C 1 h. The reaction view shows the telorette-core region with S1 annealed and its 3′ extension unpaired before adding AMII.
6. 🟢 0.5x v/v AMPure XP; elution in 30 µL water, 37 °C 15 min.
7. 🟢 From the sequencing-adapter ligation step onward, follow the ONT Native Barcoding Kit (SQK-NBD111) instructions with the AMII adapter. The historical kit guide remains unread. Its revision and ligation reagents remain open.

## 4. Final library and sequencing

There is no sequencing primer. The telomere-side motor controls entry of the C-rich strand, producing a telomere-to-subtelomere read. 🟢 GridION, R9.4.1 flow cells, one flow cell per library; basecalling with a customized Bonito (0.6.2) telomere model (Methods lines 169, 173).

## 5. Open questions

- The fourth telorette's intended label (printed `T3`, no `T4`).
- SQK-NBD111 kit document (AMII adapter assembly, ligation reagents and conditions): not inspected in round 2026-10-17-breadth-first-20.
- Complete commercial AMII strands beyond the inferred cohesive tip.
- The ONT TELO-seq requirements page is a later commercial implementation, not the defining protocol.

The ligation drawings show one compatible representative G-overhang phase and its sealed telorette-to-chromosome nick. The later ligation view uses the two nicks shown in Figure 1A, with the AMII tip abutting the telorette 5′ phosphate on one strand and the S1 3′ end abutting the opposing AMII 5′ phosphate. The paired local product marks both sealed junctions. The full adapter and historical kit formulation remain unresolved. [Published Figure 1A](https://pmc.ncbi.nlm.nih.gov/articles/PMC11189484/)

The workflow shows the distal end separately from the telorette end. The
representative EcoRV half-site ends in a blunt duplex. After Klenow adds
terminal 3′ dA, the opposite 5′ end is recessed by one base. That local opposite-end view is
carried through S1 annealing to the AMII ligation input. This represents one
retained distal end, with variable genomic sequence beyond the EcoRV
half-site. [Schmidt et al., Fig. 1a and Telo-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11189484/)

The published Telo-seq Methods heat-inactivate EcoRV-HF before
the Klenow dA-tailing reaction. The schematic now shows the
inactivation as a separate step, carrying the blunt distal
fragment ends into tailing. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11189484/)
