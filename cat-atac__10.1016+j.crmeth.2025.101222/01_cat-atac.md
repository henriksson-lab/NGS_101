# CAT-ATAC

[Published defining article](https://doi.org/10.1016/j.crmeth.2025.101222), Shevade et al., *Simultaneous capture of single cell RNA-seq, ATAC-seq, and CRISPR perturbation enables multiomic screens to identify gene regulatory relationships*, Cell Reports Methods 5, 101222 (2025), [PMC12859477](https://pmc.ncbi.nlm.nih.gov/articles/PMC12859477/).

## Sources read

- 🟢 Published article (PMC JATS and PDF): Results line 122 (capture design, ligation before 53 °C RT), Figure 1A (rendered; capture, RT/template switching, PCR), Key resources oligonucleotides, Methods gRNA cloning insert with CS1, library preparation and sequencing.
- 🟢 Document S1, Methods S1 steps 1–8 and further notes 1–5 (GEM mix, incubation, modified SPRI, guide library PCRs, oligo and index tables, clashing ATAC indexes, recommended run).
- 🟢 10x CG000338 Rev B (Multiome ATAC + GEX), delegated by Methods S1 steps 2, 3, 6 and 7: Appendix p. 80 sequences, step 4.3 allocation, steps 5–7. The study names kit 1000283 but no guide revision; standard 10x parts are drawn as inferred (2026-12-20 rule).
- 🟢 Catalogue-linked 10x appendices: CG000331 Rev E (cDNA primers), CG000315 Rev E (adaptor, TT Set A), CG000168 Rev A (SI-PCR Primer B), CG000183 Rev A (3′ TSO), CG000496 Rev A (N Set A i7 primer).
- Not drawn: IDT annealing and 10x nuclei-isolation procedures (standard, no drawn chemistry); Addgene 188320 backbone (second-guide scaffold variant); Replogle 2022 (vector design only). Reasons are in `catalogue/source_reviews/`.

## What is new

A pre-annealed duplex of a 5′-phosphorylated RT primer and an LNA splint is spiked into the 10x Multiome GEM reaction, with Hi-T4 DNA ligase. The splint pairs with the first 15 RT-primer bases and with the 8-base spacer at the 3′ end of the Multiome ATAC bead oligo, so the RT primer is ligated onto the bead and the guide cDNA carries the ATAC cell barcode. A first 25 °C step ligates ATAC fragments before RT at 53 °C (Results line 122).

## Oligos (verbatim)

- 🟢 Oligo 1, RT primer CS1_12bp UMI: `{{= chem.RT_ORDERING }}`
- 🟢 Oligo 2, splint with LNA: `{{= chem.SPLINT_ORDERING }}`
- 🟢 Oligo 5, R2-TSO primer: `{{= chem.R2_TSO }}`
- 🟢 Oligo 8, partial P5 forward: `{{= chem.PARTIAL_P5 }}` (identical to 10x SI-PCR Primer B)
- 🟢 Oligos 6a–f, P7-i7-R2: `caagcagaagacggcatacgagat`-i7-`gtgactggagttcagacgtgtgctcttccgatct`, i7 = TTCGCAGT, CGAGACTA, ACAGCTCA, AAGTGTCG, AGTAAACC, CCGTTTAG (sample sheet: their reverse complements).
- 🟢 CS1 `{{= chem.CS1 }}` in the guide-1 constant region of the cloning insert.

## How they interlock (computed)

- 🟢 Splint bases 1–15 are the reverse complement of RT-primer bases 1–15 (`{{= chem.nx.READ1_PRIMER[:15] }}`); splint bases 16–23 are the reverse complement of the Multiome ATAC bead spacer `CGCGTCTG` (🟡 vendor part).
- 🟢 The RT primer's 3′ 22 bases are the CS1 complement and prime on the guide RNA.
- 🟢 The 3′ 22 bases of oligo 5 equal the template-switch handle; oligo 8 is the first 22 bases of the bead P5.
- 🟢 Each oligo 6 primer carries the full Read 2 sequence that oligo 5 adds.

## Step by step (guide library)

1. 🟢 Pre-anneal oligos 1 and 2 (IDT protocol). Isolate nuclei and tagment (10x).
2. 🟢 GEMs with 64 µl mix including 1 µl RT splint duplex (0.5 µM) and 3 µl Hi-T4 ligase; 25 °C 30 min, 53 °C 45 min, 25 °C 30 min, 4 °C.
3. 🟡 Drawn: the splint-bridged nick between bead spacer and RT primer is sealed; the primer copies the guide from CS1 to its 5′ end; the 10x TSO adds the template-switch handle. The 10x TSO (PN-3000228) is not printed; the 3′ v3 TSO is drawn, and oligo 5 confirms its handle.
4. 🟢 10x recovery, then 3.2× SPRI + 1.8× isopropanol to keep single-stranded guide cDNA; 10x pre-amplification (🟡 Pre-Amp primer bases not printed by 10x).
5. 🟢 40 µl pre-amp product, diluted to 100 µl, 0.6×/1.0× double-sided selection, Feature PCR (oligos 8 + 5, 10 cycles), cleanup, Sample Index PCR (oligos 8 + 6a–f, 9 cycles), 0.7×/0.8× double-sided selection.
6. 🟢 Pool with the ATAC library at 5:1.

## Final libraries and read layout

- Guide library (🟡 vendor arms): P5–cell barcode (16)–spacer CGCGTCTG–Nextera Read 1–UMI (12)–CS1 complement–constant region copy–protospacer copy–TSO copy–Read 2–i7 (8)–P7.
- 🟢 Pool run: NovaSeq X 151/8/24/151 (Methods S1 recommends 100/8/24/100, ≥75 for Read 2). Index 2 reads spacer + cell barcode, Read 1 the UMI then CS1 complement, Read 2 the TSO then protospacer.
- 🟢 GEX library sequenced separately, 28/10/10/90. Host ATAC and GEX libraries follow the 10x Multiome layouts (🟡 inferred).
- Deposits: GEX run SRR32265752 (GSM8780566, two 101-base fields); ATAC run SRR32265760 (GSM8780558, 100/24/100). No reads sampled.

## Open questions

- 🟡 The scaffold start `GTTTC` is taken from the insert's lower-case flank; whether the BsmBI overhang bases `agag` also persist between protospacer and scaffold is not stated.
- 🔴 10x Pre-Amp primer bases and the reagent that joins ATAC fragments to the bead oligo are not disclosed (proprietary components, not a missing paper).
- 🔴 The basis of the 5:1 pool ratio and the index choice for each sample are not stated.
- 🟡 CG000338 Rev B prints a shortened P5 in its GEX layout (declared discrepancy; the model uses the full P5). CG000315 Rev E prints the TT i7 arm one base shorter than CG000399 Rev B; both anneal to Read 2.
