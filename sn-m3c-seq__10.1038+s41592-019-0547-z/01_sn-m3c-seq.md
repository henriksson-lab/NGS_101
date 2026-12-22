# sn-m3C-seq — contact and methylome

## Source scope and representative library, 2026-12-19

This schematic follows endogenous contact DNA in one sorted nucleus. Lee’s
Methods explicitly delegates the single-nucleus methylome route to Luo’s
2018 snmC-seq2 Supplementary Methods on the Tecan platform. Lee’s
cultured-cell libraries used MiSeq or HiSeq 4000, and human cortex libraries
used HiSeq 4000 or NovaSeq 6000. Both use a reported PE150 layout.
[Lee associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765423/)
[Luo original supplementary methods and Table 2](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-018-06355-2/MediaObjects/41467_2018_6355_MOESM1_ESM.pdf)

1. DpnII creates cohesive GATC ends that can be joined directly by T4
   ligase. The separate conventional-library QC aliquot branches before
   single-nucleus sorting. The selected nucleus supplies contact DNA
   for bisulfite conversion. One illustrative unmethylated junction
   cytosine is converted to U, so the local site changes from `GATC`
   to `GATU`. The unconverted example and methylated alternatives
   retain the corresponding C.
2. The inherited blocked RP-H primer copies the converted strand using
   Klenow exo-minus. Its example uses the ordered P5L_AD002_H
   `/5SpC3/TTCCCTACACGACGCTCTTCCGATCTCGATGT(H1:33340033)(H1)(H1)(H1)(H1)(H1)(H1)(H1)(H1)`.
   It contributes the six-base inline nucleus barcode and the H9 priming
   region. The copied local junction is `AATC` in the illustrated
   opposing orientation. Unused primer treatment and pooled SPRI
   cleanup precede denaturation for Adaptase.
3. The original Luo procedure names Swift Accel-NGS Adaptase 330384 and
   its G1–G5 reagents. The later IDT xGen guide RUO21-0434_002, March 2022,
   describes the module family as 3′ tailing followed by ligation of a
   P7-side stub on the single-strand copy. The guide provides the order
   of molecular parts. Neither Luo 2018, the Lee sources nor the IDT
   guide prints the R2 stubby adapter. 🟡 The model infers it as the
   TruSeq Read 2 arm `AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC` (round
   2026-12-20). The printed P7L primer 3′ arm `GTGACTGGAGTTCAGACGTGTGCTCTT`
   must pair with its 3′ 27 bases. The libraries were read PE150 on
   MiSeq, HiSeq 4000 and NovaSeq without a stated custom primer, so
   standard TruSeq Read 2 needs the seven further bases `AGATCGG`. The
   tail between copy and stub varies in length and composition (Luo 2018
   Results: two nucleotides, average 8 bp); it stays symbolic.
   [IDT successor guide, overview and Appendix A](https://sfvideo.blob.core.windows.net/sitefinity/docs/default-source/protocol/xgen-adaptase-module-protocol.pdf)
4. The inherited indexing PCR uses a paired P5/P7 family. A productive
   first copy from the Adaptase side incorporates the complete ordered
   P7 primer. Its copied RP-H region gives the reciprocal P5 primer an
   18-base footprint. The terminal strand drawn from this copy uses
   the complete Luo Table 2 pair 1, with source index codes `ACGATCAGAC`
   and `CATTGCCTAT`. The actual pair and RP-H member in any selected Lee
   nucleus remain open. The recovered pool retains both ordered terminal
   regions, with possible co-carried original and blocked molecules
   shown separately in the full preparation.

The paired-end readout has a compatible full Read 1 entry at the RP-H
side. 🟡 Read 2 enters at the inferred TruSeq Read 2 site on the Adaptase
stub and reads the tail before the insert. Both
mates contribute to contact and methylation analysis. The source aligns
Read 1 in the complementary orientation and Read 2 in the original
orientation. Trimming 25 bases from the start and three from the end of
each mate is a computational step. The two outer code widths are Table 2
sequence annotations. The source does not report index read cycles.

The publisher Methods confirm the separate shallow MiSeq QC aliquot, the
Luo methylome preparation and 150-base paired-end sequencing of the
single-nucleus libraries. Cultured-cell libraries used MiSeq and HiSeq 4000,
and human cortex libraries used HiSeq 4000 and NovaSeq 6000.
[Publisher PDF](https://link.springer.com/content/pdf/10.1038/s41592-019-0547-z.pdf)

Lee’s recovered Protocol Exchange v1 describes a tissue preparation using
NlaIII and 20 minutes of heat inactivation. The selected DpnII example
uses the defining Methods’ 10 minutes. The companion procedure identifies
Proteinase K after FANS. Its specific incubation and lambda conversion
control belong to that tissue example. It confirms RP-H copying,
Exonuclease I and rSAP treatment, eight-way pooling, Adaptase, dual-index
PCR, three cleanups and normalization. It prints the representative
P5L_AD002_H order above. It does not print the individual Lee nucleus
assignments or the Adaptase stub sequence.
[Lee Protocol Exchange v1, original attachment, pp. 12–20](https://content.protocols.io/files/szrpcicn7.pdf#page=12)

The v1 bisulfite cleanup step 45 points to step 7, which is an earlier
tissue-handling step in that document. In the cited Luo protocol, cleanup
step 8 repeats its immediately preceding M-Wash step 7. The graph follows
the documented binding, desulphonation and wash sequence without assigning
an exact Lee wash count.
[Lee Protocol Exchange v1, p. 15](https://content.protocols.io/files/szrpcicn7.pdf#page=15) ·
[Luo Supplementary Methods, steps 7–8](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-018-06355-2/MediaObjects/41467_2018_6355_MOESM1_ESM.pdf)

## Earlier native curation



The capped 2026-10-18 migration read Published PMC6765423 SupplementalMethods Hi-C/3C, FANS, methylome library preparation and DataProcessing (text130–150); directly cited published PMC6147798 Methods149–153 and original2018 MOESM1 SupplementaryMethods RP-H/pooling/Adaptase/PCR/recovery and Table2, already read for snmC-seq2 in this batch and applied only to explicitly inherited post-bisulfite finishing.

## Native declarations

Owned DpnII overnight digestion,62°C10min inactivation, no biotin fill-in/capture,4h room-temperature ligation,10% conventional-library MiSeq QC aliquot and FANS lineage. Removed shared ContactWorkflow/snmc2_core endpoint recipes and legacy rendering constraints. Actual converted contact strands contain physical U; native original/copy mixtures, ss Adaptase inputs, RP-H lineage/dual-index meaning and inherited recovery order remain explicit. PE150 and25/3 computational trims are source-declared and do not assign chemical adapter lengths.

🟢 The unconverted example contact junction derives from DpnII cohesive-site geometry, without a fill-in duplication. That expected local junction does not prove a complete ligation reaction or identify genomic loci. After bisulfite conversion, original unmethylated contact cytosines are physical U; the unconverted GATC drawing is not reused as the PCR substrate.

🟢 The Methods explicitly cites2018 snmC-seq2 for methylome finishing. That scoped inheritance covers native RP-H random copying, ExoI/rSAP, pooled SPRI recovery, Adaptase, indexed PCR and final recoveries. Native contact-DNA substrates and sample-specific members are declared locally. No lambda spike-in or source-default genomic substrate is silently imported.

🟢 PE150 acquisition uses MiSeq/HiSeq4000 for cultured-cell samples and HiSeq4000/NovaSeq6000 for human cortex. Both reads are computationally trimmed by25upstream and3downstream bases. These values are processing parameters, not proof of chemical primer/tail lengths; native index acquisition remains unassigned.

Deferred in that pass: Own published MOESM1 and additional chemistry-relevant supplemental content not newly inspected; native sample-specific RP/index members and Adaptase guide/geometry; Detailed sorted-nucleus release conditions and any contact-context changes to inherited finishing; no full source review or absence gate accepted. This capped pass does not establish complete source review or publication-wide absence.

The PCR output and all subsequent cleanup drawings explicitly retain possible co-carried original DNA and blocked native template lineages, with integrity/abundance/partition unassigned. The expected amplified library is a separate molecule population in that same state. Cleanup fractions therefore do not silently assert physical elimination of originals or native precursor templates.

The local DpnII-cut scene draws both opposed5′ GATC cohesive ends, with cleavage-derived5′ phosphate/3′ hydroxyl groups at the cut termini. Outer flank end chemistry and sequence/length remain unassigned. Heat inactivation preserves that same cut state; it does not revert to an uncut chromatin drawing.

### Material inherited during plate consolidation

The cited Luo et al. protocol combines corresponding PCR wells from four
plates into two, then combines corresponding first-cleanup eluates into a
single plate. The column pool also receives recovered eluates from its other
wells. The mixture views preserve each contribution as an independent
indexed library class. Exact index members and residual-material recovery
remain open.
[Lee et al. library preparation](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765423/)
· [Luo et al. Supplementary Methods, steps 17–23](https://doi.org/10.1038/s41467-018-06355-2)
