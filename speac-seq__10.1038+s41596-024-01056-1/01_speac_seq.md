# SPEAC-seq

**Defining source:** doi:10.1038/s41596-024-01056-1 — Faust Akl et al., *Nature
Protocols* (2024), read as the PMC author manuscript PMC11805652 (JATS XML; local
`.txt` twin). Sections inspected: Materials → Oligonucleotides (extracted lines
153–175), droplet breakage and gRNA amplification (lines 636–689, including the PCR
mix table at 649–665 and the cycling table at 671–683), library preparation,
sequencing and analysis (lines 691–705), data availability (line 753). Supporting
original: Wheeler et al., *Science* 2023 (doi:10.1126/science.abq4822; PMC10066924),
its supplementary Materials and Methods PDF (NIHMS1883502 Supplement) and Data S1–S17.
Delegated method original: Broad GPP "PCR of sgRNAs for Illumina sequencing" (Addgene
mirror, cached in the crispr-mip source bundle). Vector: deposited lentiCRISPRv2 map,
Addgene 52961 (full sequence 244694).

## Molecular boundary

🟢 One CRISPR-perturbed cell and one fluorescent reporter cell are co-cultured per droplet; responsive droplets are sorted and their integrated guide cassettes PCR-amplified.

🟢 Droplets are frozen at −80 °C, thawed, broken with 1 mL of 20% (vol/vol) PFO in
HFE-7500 and spun at 1,000*g* for 30 s; the aqueous layer goes into the Qiagen Blood
and Tissue kit (two 200 µL elutions), is concentrated on AMPure XP beads at 2×
beads-to-sample into 40 µL, and is used whole as the template of one 100 µL ExTaq PCR
(95 °C 1 min; 28–35 × 95 °C 30 s / 53 °C 30 s / 72 °C 30 s; 72 °C 10 min). Samples
from fewer than 2,000 sorted droplets were amplified at 35 cycles. The product is
purified again on AMPure XP at 2×.

🟢 There is no ligation and no second indexing PCR: that single PCR installs both
Illumina ends onto the integrated lentiCRISPRv2 cassette.

## Oligos (verbatim, Oligonucleotides list, lines 153–175)

🟢 P5 staggered primer mix for Illumina sequencing (IDT), nine species, pooled,
100 µM stock, 0.5 µM final:

- 0 nt stagger — 5′-AT GATACGGCGACCACCGAGAT CTACACT CTTT CCCTACACGACGCT CTT CCGAT CT GAT GT CCACGAGGT CT CT-3′ (spacing as printed)
- 1 nt stagger — 5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTCGATGTCCACGAGGTCTCT-3′
- 2 nt stagger — 5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTGCGATGTCCACGAGGTCTCT-3′
- 3 nt stagger — 5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTAGCGATGTCCACGAGGTCTCT-3′
- 4 nt stagger — 5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTCAACGATGTCCACGAGGTCTCT-3′
- 5 nt stagger — 5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTTGCACCGATGTCCACGAGGTCTCT-3′
- 6 nt stagger — 5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTACGCAACGATGTCCACGAGGTCTCT-3′
- 7 nt stagger — 5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTGAAGACCCGATGTCCACGAGGTCTCT-3′
- 8 nt stagger — 5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTGAAGACCCTTGTGGAAAGGACGAAACACCG-3′

🟢 P7 index primer for lentiCRISPRv2 (unique per reaction, 0.5 µM final):
5′-CAAGCAGAAGACGGCATACGAGAT**NNNNNNNN**GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTCCAATTCCCACTCCTTTCAAGACCT-3′

🟡 Derived: every species carries P5 + the TruSeq Read 1 sequence
(…CTTCCGATCT) followed by a stagger window and a vector-annealing 3′ end, so the
mix offsets the gRNA position between clusters on this low-diversity amplicon; it is
a phasing device and carries no identifier. The eight N of the P7 primer are the only
sample index in the library, which the model keeps as an unassigned sample-index
feature.

## Published discrepancies (shown on the schematic page)

🟢/🟡 Eight of nine printed P5 species cannot prime lentiCRISPRv2. Both the Nature
Protocols list and the Wheeler 2023 supplement ("Amplification and analysis of sgRNA
sequences from sorted droplets") print the same nine species. The species labelled
0–7 nt carry staggers of 0, C, GC, AGC, CAA, TGCACC, ACGCAA and GAAGACCC and then end
in GATGTCCACGAGGTCTCT; only the "8 nt" species ends in TTGTGGAAAGGACGAAACACCG. The
Broad GPP protocol that both papers say they follow lists eight P5 species with the
same staggers, all ending in TTGTGGAAAGGACGAAACACCG (the hU6 3′ end through the +1 G).
🟡 Computed on the deposited lentiCRISPRv2 map: TTGTGGAAAGGACGAAACACCG occurs once
(positions 2218–2239); GATGTCCACGAGGTCTCT occurs on neither strand. The "0 nt" row
also lacks the first A of P5 in both SPEAC sources (spaced in the author manuscript).
The printed labels 0–8 do not equal the stagger lengths. The model draws the library
from the "8 nt" species and keeps all nine as printed in the primer mix; whether the
divergent rows were ordered as printed, and the origin of GATGTCCACGAGGTCTCT, remain
unresolved.

🟢 PCR table arithmetic. The P7 row prints a "5 mM" stock with 10 µL per 100 µL for
a 0.5 µM final (line 659), which would require a 5 µM stock; the P5 row (line 657)
is internally consistent, and the Broad protocol lists "10 µL of P7 primer 5 µM".
The model keeps the stated 0.5 µM working concentration and leaves the stock
unassigned.

## Evidence boundary

🟢 This is a pooled functional screen. Sequencing measures guide enrichment by sorted fraction, not a cell-resolved transcriptome.

🟢 Libraries are sized on a Bioanalyzer high-sensitivity chip (the lentiCRISPRv2
Brie library averages 285 bp), quantified with a KAPA library quantification kit,
pooled at 4 nM each and sequenced to at least 100 reads per gRNA (sorted droplet).
Reads are trimmed with Cutadapt between the anchors ACACCG … GTTTTAG and counted
with MAGeCK.

🟡 Library ends (2026-12-20). Both primer sites are computed on the deposited
lentiCRISPRv2 backbone: the "8 nt" species anneals over the hU6 3′ end through the
+1 G, and the P7 primer's 3′ CCAATTCCCACTCCTTTCAAGACCT anneals 19 bp beyond the
76-nt scaffold (its complement at map positions 4215–4239). The drawn amplicon is
P5 – TruSeq Read 1 – GAAGACCC stagger – TTGTGGAAAGGACGAAACACCG – 20-nt guide –
scaffold – TTTTTTGAATTCGCTAGCT – AGGTCTTGAAAGGAGTGGGAATTGG – TruSeq Read 2
(complement) – i7 N8 – P7 (complement). The interior vector bases and the cloned
hU6–guide–scaffold junction are inferred from the backbone map because the Brie
member map (Addgene 73632) was not read; with no stagger this amplicon is 286 bp,
consistent with the 285 bp stated by both the protocol and the Broad table.

🟢 Read layout. The protocol names no run; the Wheeler 2023 supplement states 1×75 bp
on a MiSeq Micro or NextSeq 550. 🟡 Read 1 (TruSeq Read 1, standard Illumina primer,
marked inferred) reads the stagger and 22 nt of hU6 before the guide, matching the
Cutadapt ACACCG … GTTTTAG anchors. An i7 index read is implied by pooling uniquely
indexed libraries but is not stated, so it stays unassigned.

The 2026-12-03 recheck compared the defining Oligonucleotides list and PCR/sequencing sections with the original Science study’s sorted-droplet readout. The terminal region comes from the explicit Nature Protocols primer order. No public reads were analyzed.

## Open questions

- The Brie member map (Addgene #73632) would confirm the cloned guide junction; the
  backbone map (52961) was used instead.
- Whether the eight printed P5 species with the GATGTCCACGAGGTCTCT 3′ end were ordered
  as printed (they have no lentiCRISPRv2 site) and where that sequence comes from.
- Index read acquisition and length.
- The publisher's typeset *Nature Protocols* version (and PMC
  NIHMS2026815-supplement Supp_Data_1/2, both behind a PMC download gate) could
  settle the stagger-label and "5 mM" questions.
- GSE200457 raw reads could support an inference of the invariant amplicon flanks,
  but cannot establish ordered oligo identity.

## Local chemistry ownership migration — 2026-10-18

The protocol now owns its endpoint and identifier declarations. The guide is
the recovered biological sgRNA insert; no synthetic guide-barcode feature is
added. Only the source P7 N8 region is a sample index. The variable phasing
stagger remains non-identifying. The PCR geometry boundary now refers to the
actual recovered gDNA substrate, not the output library. Its linked vector map
is still an uninspected source target. Both sorted response fractions and
physical extraction/AMPure fractions are retained; unpaired droplets are not
physically discarded merely by the partitioning step.

Re-reading the PCR table exposed another unit ambiguity now shown on the
public page: ExTaq is printed as 5 U/mL stock, 75 mU under “Final concentration”
and 1.5 µL in 100 µL. The stock/volume would provide 7.5 mU total, while bare mU
does not specify a concentration. The previous model's 75 mU total per100 µL
is therefore unsupported. The model retains enzyme identity and cycling while
leaving the intended dose/stock unresolved, without repairing the original.
Prior printed-stagger and P7-stock discrepancy notices remain.

Re-read one original: PMC11805652 Oligonucleotides lines 151–175 and PCR/cleanup
lines 647–687. The bundle scraper was run and source sequences checked. This
ownership migration does not establish publication-wide sequence absence.

## Library-ends repair — 2026-12-20

Read the newly recovered Wheeler 2023 supplementary Materials and Methods (sections
"Genome-scale CRISPR/Cas9 library production" and "Amplification and analysis of sgRNA
sequences from sorted droplets", extracted lines 264–443), the Data S1–S17 workbooks
(all 17 sheets: expression, screen ranking and pathway tables; no oligo sequences, the
scraper found none) and the delegated Broad GPP sequencing protocol (full text,
including its PCR primers and P7 index table). The Science supplement repeats the
Nature Protocols primer list, so the stagger discrepancy is present in both. Both
library ends are now drawn and the PCR uses exact geometry with the "8 nt" species and
the P7 index primer on the lentiCRISPRv2 backbone. The cycle program is now a reaction
condition input instead of part of reagent labels. No public reads were analyzed.
