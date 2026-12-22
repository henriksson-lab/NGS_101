# Tri-C — research notes

## Sequencing boundary review — 2026-12-19

The 2018 detailed protocol names E7335/E7500 oligo sets independently of
its E6040/E7370 DNA-preparation-mix discrepancy. NEB’s February 2013
E7335 Set 1 manual, Fig. 1 and pp. 5–9, shows ligation of the dA-tailed
fragment to the hairpin, opening by USER at the loop dU, and the E7336A
universal and single-index primer orders. The E7500 component table
corroborates the shared universal primer and adaptor and a six-base
sample-index family with two additional member-dependent bases between P7
and the six-base index. The depicted primer uses the E7335 Set 1 register.
The graph shows the compatible double-hairpin
intermediate, the opened product, and the indexed amplicon before
capture. Individual index bases and index acquisition remain open.
[NEB E7335 period manual](https://www.yumpu.com/en/document/view/11511029/manual-nebnext-multiplex-oligos-for-illumina-new-england-biolabs)
[NEB E7500 manufacturer manual](https://www.neb.com/-/media/nebus/files/manuals/manuale7500.pdf?hash=6A4D762CFCA8D4B0FD04BEA9B53D7E45&rev=e52f8e4dfbeb4136a6a4adc16fc48391)

The Roche SeqCap EZ Library SR v5.4 guide, Chapter 7, corroborates the
named accessory kit’s combined Post-LM-PCR oligos and the two bead
aliquots. The Roche TruSeq technical note prints TS-PCR 21-mers. Their
relationship to the distinct Accessory Kit v2 Post-LM stock remains
unverified. Both rounds of capture therefore have unresolved PCR
termini and the open sequenced endpoint retains that limitation.
No public reads were sampled.
[Roche guide v5.4](https://manualzz.com/doc/55429624/roche-06588786001-sequencing-solutions-seqcap-ez-library-...)

## Active native migration, 2026-10-18

Three originals inspected: published PMC6265079 Methods167–179; ProtocolExchange original **v1**, printed2018-11-01, DOI10.1038/protex.2018.113, hash305eb587-1929-4194-ae08-2f671e6ca7b6, pp5–8/Tables3,5; original **v2**, printed2019-05-22, DOI10.21203/rs.2.1650/v2, hash4775ee2d-6cce-43f0-bc35-b2c0f1eb2bf9, title/revision/materials/kit-option and stock contexts. Revision identities remain separate; the2019 method is not substituted for2018 chemistry. Superseded-preprint numerical comparison is historical, not an active published discrepancy.

The selected NlaIII branch has opposed3′CATG cohesive ends before T4ligase multiway contacts. DpnII/nanopore is a separate comparison. Fixed chromatin topology is unassigned, not a pre-existing three-fragment concatemer. ProteinaseK/RNase and phenol/chloroform/ethanol recovery precede Covaris450bp fragmentation. Native ligation-ready dA and USER-opened adapter footprints are source-qualified roles. Seven-cycle Herculase indexing and each on-bead postcapture KAPA PCR use actual native precursors; capture probes remain independent, with possible carried templates/probes retained. Genomic sonication endpoints are structured physical-coordinate identifiers used for computational deduplication, not synthesized UMI bases. Exact native adapter/index/probe sequences and index acquisition remain unassigned.

Published discrepancies remain public: article0.7× postsonication cleanup versus detailed v1~1.8×/all-cleanups1.8×; article2.9nM total probe versus detailed per-oligo2.9nM; v1E6040 materials versus E7370 heading and v2E7645 later option;10nmol/3.46µl mathematically2.9mM versus printed2.9µM stock. No source value is silently repaired into the model. Two viewpoint captures retain DNA on streptavidin beads for PCR; exact uninspected postcapture cleanup details remain deferred. MiSeqPE250 and NextSeqPE150 are source-positive distinct experiments, not inferred index cycles.

Mandatory scraper6hits/3files, used as pointers only. Exact capture Table5 oligo bases and selected index members, native USER topology and remaining detailed cleanup/readout assignments remain deferred. No source expansion after three-original cap; no accepted absence claim or historical status upgrade.


## Citation

Oudelaar AM et al. *Single-allele chromatin interactions identify regulatory hubs in dynamic compartmentalized domains.* Nature Genetics 50, 1744–1751 (2018). [doi:10.1038/s41588-018-0253-2](https://doi.org/10.1038/s41588-018-0253-2)

## Sources read

- 🟢 The defining author manuscript and Methods in [PMC6265079](https://pmc.ncbi.nlm.nih.gov/articles/PMC6265079/).
- 🟢 The later Capture-C protocol's Tri-C module in [PMC7613269](https://pmc.ncbi.nlm.nih.gov/articles/PMC7613269/), used as corroboration.
- 🟢 The defining paper's Supplementary Tables 5 and 7 (publisher supplementary PDF), its PMC supplementary figure/table files, and the earlier bioRxiv version were checked for oligos. The cited [NG Capture-C predecessor](https://doi.org/10.1038/nmeth.3664) was checked for inherited library construction.
- 🟢 The defining article also cites the author's [2018 Tri-C Protocol Exchange method](https://doi.org/10.1038/protex.2018.113); its [2019 revision](https://doi.org/10.21203/rs.2.1650/v2) was checked independently for reagent identity and reaction order.

## 1. What it is

🟢 Tri-C targets multiway rather than only pairwise chromatin contacts. A single physical 3C concatemer must retain the viewpoint and at least two reporter fragments, so its two proximity-ligation junctions represent a concurrent single-allele contact.

## 2. Construct-changing steps

Article = defining Online Methods, "Tri-C – Experimental procedure" (PMC JATS lines 169–179). ProtEx = directly cited 2018 Protocol Exchange v1 (doi:10.1038/protex.2018.113), pp. 5–8 and rendered Tables 3 and 5 (pp. 10–11). The article says 3C libraries and capture followed its ref. 41 (NG Capture-C) "as previously described"; no step below is taken from that predecessor's own text.

1. 🟢 (Article) Fix about 10<sup>7</sup> cells in 2% formaldehyde for 10 min, quench with glycine, lyse, Dounce-homogenize, treat with 0.28% SDS then 1.67% Triton X-100.
2. 🟢 (Article) Digest with NlaIII, three 600-U additions over 16–24 h at 37 °C; heat-inactivate at 65 °C for 20 min. NlaIII was chosen because the four viewpoints lie on small NlaIII fragments (Supplementary Table 5).
3. 🟢 (Article) Proximity-ligate with 720 U T4 DNA ligase overnight at 16 °C; de-crosslink with Proteinase K overnight at 65 °C; RNase, phenol-chloroform extraction and ethanol precipitation.
4. 🟢 (Article) Covaris S220 sonication to ~450 bp to retain multiple junctions; AMPure XP clean-up and size selection at 0.7:1.
5. 🟢 (ProtEx pp. 5–6) NEBNext end repair (20 °C 30 min), dA-tailing with Klenow (37 °C 30 min), Quick T4 ligation of the kit adaptor (20 °C 15 min), then 3 µl USER enzyme added to the ligation (37 °C 15 min). The article states that the adaptors are Illumina TruSeq and that clean-ups use AMPure XP at 1.8:1. 🔴 The adaptor strands and the uracil targeted by USER are not printed in the inspected sources.
6. 🟢 (Article; ProtEx Table 3) Seven-cycle Herculase II indexing PCR with "NEB Universal primer" and "NEB Index primer" (Table 3: one pass plus "go to step 2, 6 cycles").
7. 🟢 (Article) Pool 1.5 µg of each indexed library into one multiplexed capture. (ProtEx gives 1–2 µg.)
8. 🟢 (ProtEx pp. 7–8) Round-1 capture: COT DNA plus TS-HE Universal and TS-HE Index blocking oligos; denature at 95 °C; hybridize with the biotinylated probe pool at 47 °C for 64–72 h; bind to M-270 streptavidin beads; wash, including two stringent washes at 47 °C. DNA is not eluted: 20 µl of bead suspension per reaction is amplified with KAPA HiFi HotStart ReadyMix and "POST-LM_PCR Oligo 1&2" (Table 5: 98/60/72 °C, "go to step 2, 14 cycles"). 🟡 Read in the same way as Table 3, this is 15 cycles.
9. 🟢 (ProtEx p. 8) Round-2 capture uses all amplified material (up to 2 µg), a 24-h hybridization, the same washes and the same post-capture PCR. The method states that the second capture improves enrichment 100–1000-fold.

🟡 **Published bead-ratio discrepancy.** The article prints a 0.7:1 AMPure clean-up and size selection after sonication. ProtEx step I.3 (p. 5) adds 220 µl beads to the 120-µl sonicate, about 1.8×; its note E says that all clean-ups use 1.8 volumes and that size selection is unnecessary. The graph uses the article's ratio for the published experiment, and the public page shows both values.

Each capture round uses two portions of the bead-bound library. The cited
protocol describes amplifying each portion separately, purifying each PCR
product with AMPure, then pooling the recovered replicates. The graph follows
that preparation through the second capture and into sequencing. The native
Post-LM-PCR primer-binding footprints remain open.

## 3. Final library and reads

🟢 The first erythroid experiment was sequenced on a MiSeq (v2, 250-bp paired-end reads); the second multiplexed experiment was sequenced on a NextSeq (v2, 150-bp paired-end reads). ProtEx recommends at least 300 paired-end cycles. 🔴 The index-read cycles are not stated. The molecular unit is viewpoint–reporter 1–reporter 2 (or more), not three independently observed pairwise reads.

🟢 Random sonication ends serve as unique molecular identifiers for PCR duplicate removal.

🟡 Capture-probe bases are locus-specific and therefore remain role tokens on the generic page.

🟢 Published Supplementary Table 5 supplies the genomic coordinates and 120-bp length of four Tri-C capture oligos, but does not print their base strings. Supplementary Table 7 prints two PCR primers for the separate C-Trap Nanopore validation assay; they are not Tri-C library or capture primers. The preprint numbers these as Supplementary Tables 3 and 5.

🔴 The selected 2018 TruSeq/NEBNext adapter product and sample-index pair, and the exact adapter-end ligation geometry, still need a matching historical vendor guide. The linked NG Capture-C method gives the reagent families and end-repair/dA-tailing order, but does not identify a unique Tri-C lot or index pair.

🟢 The 2018 Protocol Exchange method specifies NEBNext E6040S/L, indexed oligo sets E7500S/L and E7335S/L, end repair, dA-tailing, adapter ligation, USER treatment, then Herculase II indexing PCR. These kit identities narrow the missing vendor evidence but do not disclose the selected index oligo in each experimental library or the adapter duplex bases. The later revision repeats these reagent families and introduces Ultra II as a low-input alternative; that alternative is not evidence for the original experiment.

🟡 **Published probe-concentration discrepancy.** The 2018 Nature Genetics Methods (Tri-C experimental procedure) states 2.9 nM for the *total* equimolar pool; its directly cited 2018 Protocol Exchange method (Capture enrichment, “Biotinylated capture oligonucleotides”) specifies a working solution with *each individual oligonucleotide* at 2.9 nM. The earlier bioRxiv v1 Methods instead calls the pool 13 fmol. The latter is an amount, so it cannot be compared with concentration without the volume and number of probes. The 2019 revised method also says 2.9 nM per oligo. The model uses no concentration; the 2018 experiment's exact mixture remains uncertain.

🟡 **Published kit and dilution discrepancies.** The 2018 Protocol Exchange materials list (p. 2; extracted line 50) specifies NEBNext E6040S/L, while its library-preparation heading (p. 5; line 135) calls the procedure E7370. The 2019 revision's materials list (p. 3; line 71) and procedure heading (p. 9; lines 223–227) both specify E6040; it separately offers E7645 Ultra II for limited input (p. 9; lines 230–235). We use the 2019 revision to identify the internally consistent E6040 procedure, without assuming that every 2018 library used one kit lot. Both protocol versions also say that dissolving 10 nmol of probe in 3.46 µl yields 2.9 µM (2018 p. 7; lines 228–233; 2019 p. 14; lines 383–389). That recipe computes to about 2.9 mM, a thousandfold higher concentration. No numeric probe concentration is used in the model pending clarification.

## Bounded pass 2026-10-17 (round 5)

This was a capped pass over three originals: the article JATS Methods (lines 169–179), Protocol Exchange v1 text pp. 4–9 (extracted lines 130–325), and rendered Tables 3 and 5 (pp. 10–11). The scraper found only the C-Trap primers again.

Corrections made: added post-capture KAPA HiFi/Post-LM-PCR amplification after each capture round; separated heat inactivation, extraction, USER treatment, the AMPure clean-ups and multiplex pooling; added the hybridization blockers and conditions; named T4 ligase and Herculase II; corrected the read layout to MiSeq 250 / NextSeq 150 paired-end; added the 0.7× versus 1.8× bead discrepancy.

Deferred:
- the Protocol Exchange `supplement0.docx`;
- the NimbleGen SeqCap EZ and NEBNext historical guides, which would supply the Post-LM-PCR, blocking and adaptor bases;
- ProtEx v2 detail beyond the earlier passes;
- the Davies 2015 predecessor;
- the exact cycle-count reading;
- the index-read cycles.

## Bounded ligating-end review — 2026-12-03

The defining Methods names Illumina adaptors, and the directly cited 2018
Protocol Exchange pp. 5–6 specify ligation to the dA-tailed DNA followed by
USER treatment. NEB's E6040 procedure for the named E7335/E7500 oligo
families likewise uses its adaptor on dA-tailed DNA before USER. This
supports an inferred 3′ dT ligating end. The graph shows the source
3′ dA substrate ends and the inferred local A/T junctions. Its model
leaves whole adapter and index strands, the exact 2018 kit, and the USER
cleavage site unresolved. The E6040/E7370 source discrepancy remains live.
[2018 Protocol Exchange](https://doi.org/10.1038/protex.2018.113)
[NEB E6040 procedure](https://www.neb.com/en-fr/protocols/protocol-e6040-for-use-with-nebnext-singleplex-e7350-or-multiplex-e7335-e7500-oligos-for-illumina)

No public reads were sampled.

## R2 viewpoint in the NlaIII digest

The digest illustrates one of the source's four named viewpoints. The
reference window at mm9 chr11:32150965–32150988 lies within the R2
interval in published Supplementary Table 5. The diagram shows it in
the duplex, with the remaining flanks abbreviated. The reference
window identifies a genomic target and leaves capture-oligo polarity
and exact physical sequence open.
[UCSC mm9 R2 interval](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm9&position=chr11%3A32150965-32151084)

The cited Davies et al. Online Methods, under “Oligonucleotide
capture”, corroborate the separate hybridization, bead washes and
post-capture amplification. The model uses the 2018 Tri-C Protocol
Exchange v1 assignments for those operations. The exact study
adapter and primer strands, selected indexes, USER cleavage site
and index acquisition remain open.
[NG Capture-C](https://doi.org/10.1038/nmeth.3664)

## Sequencing arms after the second capture

The diagram follows the endogenous mouse chromatin route. The directly cited
2018 Protocol Exchange v1 names Roche SeqCap EZ Accessory Kit v2
(07145594001), its two Post-LM-PCR oligos and the two independent bead-bound
PCR portions in each capture. The manufacturer’s SeqCap EZ Library SR v5.4
guide, chapter 7, corroborates the combined primer supply.
[Tri-C Protocol Exchange v1](https://doi.org/10.1038/protex.2018.113)
[Roche SeqCap EZ Library SR v5.4](https://manualzz.com/doc/55429624/roche-06588786001-sequencing-solutions-seqcap-ez-library-...)

Schreiber et al. (2019), printed p. 9, identify the same Accessory Kit v2 and
print forward `5′-AATGATACGGCGACCACCGAGA-3′` and reverse
`5′-CAAGCAGAAGACGGCATACGAG-3′` in “Sample library preparation”. In
“Washing”, they reuse those primers on the bead-bound post-capture material.
Their orders support compatible primer contacts for the Tri-C reagent.
The historical Tri-C kit lot remains unassigned.
[Schreiber et al., published article](https://doi.org/10.1186/s13007-019-0486-9)

The 21-base candidate primers bind at the outer edges of the NEBNext arms
in opposite orientations. The computed sites preserve both physical ends,
the sequencing arms, the i7 register and the intervening genomic
concatemer through each bead-bound PCR, cleanup and pooling step. The
readout shows the resulting representative duplex and the inferred Read 1
and Read 2 primer contacts.

Appendix II of the recovered v1 supplement lists both NEB six-base index
sets and the corresponding Roche HE-oligo compatibility groups. It
provides no per-sample assignment. The i7 member and the technical index
cycle mask remain open. The study distinguishes its first erythroid MiSeq
PE250 experiment from its second multiplexed NextSeq PE150 experiment.
No raw reads were sampled in this bounded pass.
[Protocol Exchange v1 original appendix](https://assets-eu.researchsquare.com/files/nprot-7047/v1/supplement_0.docx)

## Preparation kit named in the 2018 heading

The period E7370 Version 3.0 (August 2015) guide combines end preparation
in §1.1 and uses the Blunt/TA Ligase Master Mix and Ligation Enhancer in
§1.2. In that guide §1.3 describes cleanup of adaptor-ligated DNA and
§1.5 describes post-PCR cleanup. The 2018 Tri-C protocol uses the
E6040 section numbering. It separates end repair, intermediate bead
cleanup, Klenow dA-tailing and Quick Ligation/T4 DNA ligase. Its ligation
recipe matches NEB’s E6040 multiplex-oligo workflow. The E7370 heading
remains an original source discrepancy, and the historical prep lot is
unassigned. The v1 materials also transpose the E7335 and E7500 kit
numbers. The vendor names and Appendix II identify E7335 as Set 1 and
E7500 as Set 2.
[Period E7370 v3 manual](https://web.archive.org/web/20151001044847id_/https://www.neb.com/~/media/Catalog/All-Products/23EF8BC783C749D9B664D90C8C72FA73/Datacards%20or%20Manuals/manualE7370.pdf)
[NEB E6040 protocol](https://www.neb.com/en/protocols/protocol-for-use-with-nebnext-dna-library-prep-master-mix-set-for-illumina-e60401)
