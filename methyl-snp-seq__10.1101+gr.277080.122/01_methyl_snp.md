# Methyl-SNP-seq

Yan et al.2022, DOI https://doi.org/10.1101/gr.277080.122 . Private source-qualified capped review; no finished schematic or accepted absence claim.

🟢 Published PMC9808626 main Methods148–164, published Supplemental Materials protocol steps1–7 and Supplemental Tables workbook selected inventory read. The original main PDF p2088 and SI p8 were rendered to verify names: main prints EndoVI (M0304); SI prints Endo IV (M0304). The selected explicit SI procedure controls the local model, with the NEB M0304 catalogue corroborating the Endonuclease IV identity. Source text also names methylated adapter E7536 in main versus E7165/E7140 in SI; no historical edition equivalence inferred.

🟢 Hairpins close both fragment ends; uracil excision/incision generates nicks. PolI translation with 5-methyl-dCTP replaces one original strand with a protected sequence copy, while displaced DNA products remain in the reaction until cleanup. Original-strand methylation and synthetic copy methylation have distinct meanings; the opposite original strand's methylation is not retained as an independently measured original methylome. Physical bisulfite uracil is distinct from amplified/read T. Source-known operations continue through PCR, optional target enrichment and sequencing; full hairpin/Y adapter/cycle geometry remains unassembled.

## Oligo and workflow

🟢 Main p2088 custom hairpin as written:

```
5′-(p)CCACGACGACGACGACGAGCGTTAGGCTCGTCGTCGTCGTCGUGGT-3′
```

The sequence is retained with5′phosphate and internal uracil in a DNA-oligo context. Bare U is not used to assert RNA sugar. Exact intramolecular stem/loop/nick and Y junction geometry remains unassembled; no source-unverified hairpin fold is drawn.

🟢 Human DNA is Covaris fragmented (WGS250bp; exome400–500bp), end-repaired/dA-tailed with historical NEB E7546, column recovered, hairpin ligated and0.9x SPRI recovered. ExoIII/ExoVII digest incompletely protected classes before another column recovery. UDG/printed SI EndoIV incision, PolI translation and Taq/dATP tailing occur by direct additions without intervening purification. Digestion/translation fragments remain until the actual column cleanup. Methylated adapter ligation and0.8x SPRI precede Fast Bisulfite conversion (SI95°C25min) and Q5U amplification (SI8cycles). The graph carries unknown kit/primer geometry explicitly through these operations.

🟢 Optional target enrichment starts with the indexed library pool, uses Twist Human Core Exome102025 and then NEBNext Q5 M0544/E7603 PCR. Q5 enrichment is distinct from the preceding Q5U conversion-library PCR. Human WGS/exome acquisition is NovaSeq6000 PE100; source bacterial comparison uses NextSeq550 PE150. The local default is the human WGS branch; target capture is a branch, not another method entry. The independent EM-seq validation recipe is not imported.

🟢 Additional printed catalogue boundary: main names Abcam ab117127, SI p8 prints ab11727; both are preserved pending historical vendor identity review. Main methylated adapterE7536 versus SI E7165/E7140 similarly remains unresolved as a supplier/revision issue. These differences do not justify inventing a resolved reagent identity. No publication-wide chemical error is inferred from catalogue-number similarity.


### Native amplification templates

🟡 Main Fig. 1A and Supplemental Fig. 1A draw the selected bisulfite-opened
molecule as a single strand. The original, converted genomic interval and the
protected copy remain physically connected by the retained hairpin-derived
junction. They are flanked by the P5-side and P7-side regions of the ligated
adapter. The model now follows this topology into the Q5U PCR, keeping U in
the original DNA distinct from bases encoded in the amplified descendants.
The optional exome route enters its separate PCR after capture of the
already-indexed DNA library. The view tracks one covalent indexed strand
while leaving the native post-capture strand configuration open.

The [NEB M0597 reaction setup](https://www.neb.com/protocols/reaction-setup-nebnext-q5u-master-mix-m0597)
confirms that primer pairs are supplied separately from the master mix.
It covers compatible methylation library mixtures and does not resolve the
E7536 versus E7165/E7140 identity printed in the paper and supplement.
The exact adapter-derived sites, physical index oligos and E7603 primer
footprints remain unassigned.

## Physical and computational limits

The selected `OriginalCopyPair` relation accepts an explicit original sequence and selected original5mC positions. Its newly copied opposite strand has synthetic5mC at every copiedC; its original-strand bisulfite product contains physicalU at unprotectedC. Its complementary DNA descendant is a distinct object. Synthetic test strings are expectations for this relation, not study DNA sequences or assembled sequencing libraries. No exact per-cycle pairing or hairpin orientation is inferred from matching primer motifs.

Source processing discards poor-quality cycle100 computationally; joint original/protected-copy observations support methylation and variant calls. Those readout operations do not erase DNA and do not restore the replaced original opposite strand's methylation. Historical NEB/Abcam/Twist guides and linked Read_Processing/README.pdf remain deferred within the cap; available Supplemental Tables were selected-inventory read, not fully numerical reviewed. Full source checklist/ref manifest records all scope limits. No source information is declared confirmed absent.


## Bounded publication follow-up (2026-10-30)

Two actual SIsonication contributions (each2ugDNA+1nglambda/50ul) remain distinct before the100ulfragmentedDNA endprep interface; biological/technicalreplicate mapping beyond that selected source recipe is unassembled. Hairpin20uM preparation follows source80C2min/cool25C.1C/s without inventing a fold; actual4ulpreparedadapter is selected with retained stock remainder and original5P/uracilbody. The actual39ulfrom40ulDNAeluate nicking contribution retains its remainder. Named source enzyme/mix components, PolI d(A,G,T)TP/5-mdCTP and TaqdATP are physical contributors from actual added supply groups; no duplicate fresh catalyst is generated from a condition label. Direct UDG/EndoIV→PolI→Taq continuity remains, with all reaction companions until actual column cleanup. The SI adds3ulTaq/dATP after its50ulPolImix but then names50ulcleanup and2mMdATP: both printed conventions remain unassembled, without a silent correctedvolume or publication-error claim. Q5U and separate optional Q5mastermix components and actual primer classes remain source-qualified. Optional capture has selected200–300ngown indexed stock plus other real indexed library contributions; E7603primer functions are copresent components of that actual source mixture. Bisulfite reagent is molecular,20ul→5ul evaporation is not DNA discard, and final loading retains source stock. Named historicalNEB/Abcam/Twist and fullhairpin/Yprimer/read obligations remain uncovered. No public promotion.

The source 46-base hairpin order supports a representative 20-base stem,
five-base loop and unpaired 3′ dT. The private page shows the folded
ends beside the dA-tailed genomic substrate and follows the selected
two-hairpin product into bead recovery. Annealing and ligation occupancy
remain unassigned. The uracil stays on the DNA oligo.

## Recovery after bisulfite treatment

Supplemental Step 6 delegates the kit workup and specifies the study's
concentration and heating adjustments. The private workflows now show
spin-column capture, desulfonation, and wash and elution before Q5U PCR.
The main Methods name Abcam ab117127, while the supplement prints ab11727.
The ab117127 booklet matches the named Fast Bisulfite Conversion Kit
and supplies the conditional workup. The study revision remains open.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC9808626/),
[Abcam ab117127 booklet](https://www.abcam.com/ps/products/117/ab117127/documents/ab117127%20Fast%20Bisulfite%20Conversion%20Kit%20%28website%29.pdf#page=10)

## Open duplex end before Y-adapter ligation

The selected half-dumbbell has one open duplex end after nick
translation. The model shows that region as blunt before Taq treatment
and with one 3′ dA afterward. The hairpin is outside this regional view.
Supplemental Step 5 identifies the added adapter as E7165 from E7140,
which the NEB specification confirms is the EM-seq adapter. The main
Methods name E7536, which NEB lists in its older E7535 kit with a
USER-cleavable hairpin. The schematic follows the supplementary
procedure and leaves the adapter contact and exact junction open.
[Published article and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC9808626/),
[NEB E7140 product specification](https://www.neb.com/en/-/media/catalog/specifications/e/7/e7140s_v1.pdf),
[NEB E7535 manual](https://www.neb.com/-/media/nebus/files/manuals/manuale7535.pdf)

The human workflow cools the dA-tailed half-dumbbell before column purification and Tris elution. The methylated Y-adapter ligation then receives a volume adjustment before SPRI cleanup, with the LowTE eluate feeding bisulfite preparation. The historical adapter geometry and the printed recipe-volume discrepancy remain unresolved. [Published Supplemental Protocol, Steps 4–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC9808626/).

The published hairpin order places the sole dU opposite A in the representative fold. Supplemental Protocol Step 4 and the NEB M0304 catalogue support a local incision product with a loop-side 3′ hydroxyl and a genomic-side 5′ deoxyribose phosphate. The schematic computes the paired stem intervals on both sides of that site. The study-wide occupancy and the methylated Y-adapter and indexing-primer junctions remain open. [Published Supplemental Protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC9808626/) · [NEB Endonuclease IV technical catalogue, p. 120](https://www.neb.com/-/media/nebus/files/catalogs/us_neb_catalog_technicalreference_2023_24.pdf?rev=6dcf66d74d5143bf95a30392599457b3#page=120).

### Hairpin interval in the published mate-trimming design

Supplemental Protocol Step 3 gives the 46-base synthetic hairpin
order. The journal's Supplemental Code, `Read_Processing/TrimRead.py`,
provides two reverse-complementary 47-base trimming motifs for the
paired reads. A conditional copy of the complete hairpin after
bisulfite conversion and PCR matches 46 bases of both motifs, with
one additional terminal base in each motif. The private page shows
the matched 46-base interval. This evidence describes the analysis
design. It leaves the extra base's molecular origin, observed
occupancy and the native Y-adapter and primer junctions open.
[Published supplemental materials and code](https://pmc.ncbi.nlm.nih.gov/articles/PMC9808626/)

## Library sizing for the untargeted route

Published Supplemental Figure 5A shows the 250 bp-sonication Methyl-SNP-seq library on Agilent High Sensitivity DNA ScreenTape. The model keeps its sizing aliquot separate from the retained amplified library used for acquisition. Figure 5B is the separate NEB Ultra II comparison preparation. The sizing trace does not assign an adapter sequence, sample index, or sequencing primer. [Published supplemental materials](https://pmc-oa-opendata.s3.amazonaws.com/PMC9808626.1/supp_gr.277080.122_Supplemental_Materials.pdf).

## Source follow-up

The published code archive’s Read_Processing/TrimRead.py, Trim() paired Cutadapt invocation, confirms that the two trimming motifs already represented in the private PCR view are processing settings. This confirms the role of the conditional hairpin-copy interval. The study oligo contacts and exact read-primer landing remain open. The code was inspected as text.

## Source follow-up

NEB’s Library Quant Kit documentation assigns one primer class to P5 and the other to P7. The Methyl-SNP-seq Methods name the E7603 primer stock for post-capture amplification with a separate Q5 mix. These two functional primer classes share a stock and are distinct from the initial conversion-library PCR. The actual primer polymers and occupied sites remain unresolved. [NEB Experimental Considerations](https://www.neb.com/en-us/protocols/experimental-considerations-e7630).

### Checkpoint 3960 source follow-up

The published analysis archive carries distinct trim motifs for mate 1 and mate 2 in the same handling call. The private readout now identifies mate-specific hairpin trimming before alignment, while the separate conditional PCR view retains the shared physical hairpin interval. The study index, native sequencer primer contacts and other libraries’ trimming remain open. [Published supplemental materials and code](https://pmc.ncbi.nlm.nih.gov/articles/PMC9808626/)

## Separate measured ScreenTape profile from loading stock

The published Supplemental Figure 5A identifies the High Sensitivity
DNA ScreenTape observation for the selected 250 bp sonication
preparation. The graph takes a separate aliquot into the measured
profile and carries the retained library into loading. The schematic
does not impose a new cutoff or infer the native adapter, index or
primer occupancy from that measurement.

## Archived human whole-genome lane and reported identifier

NA12878 whole-genome replicate 1 lane 1 (GSM6248710, SRX15765509) is
SRR19719032. RunInfo identifies paired-end NovaSeq 6000 and reports 845,885,408
paired spots and 169,177,081,600 bases. SRA `Statistics/Read` reports both
mates at 100 bases with zero length standard deviation, matching the
two 100-base mates in the Methods.
Supplemental Materials, deconvoluted-read mapping and BAM header example,
prints the sequence-like identifier ATTACTCGCCTATCCT for the same lane
in the PU value. The identifier can be reported as written. The header
leaves its component index positions, cycle counts and physical strand
orientation open. The separate targeted GSM6248714 library is outside
this assignment. No reads were sampled.
[Defining article and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC9808626/)
[Official RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=GSE206253)
[Official SRR19719032 archive XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR19719032&rettype=full&retmode=xml)

The private graph accounts for the WGS-specific fragmentation and
stock split, named end preparation and D4060 recovery, hairpin
preparation and ligation, exonuclease treatment, and steps 5–6
against the published supplement (pp. 7–8). Coverage describes the
reported additions and handoffs. The exact kit internals, occupied
adapter junction and indexing primer orders remain open.

## Wave-4 review: standard adapter and index chemistry (2026-12-21)

🟢 The PMC Cloud listing of PMC9808626.1 shows that the DC1 html is only a
landing index; its attachments are the Supplemental Materials PDF, the
Supplemental Tables workbook and the Supplementary Code archive, all on disk.
The archive's `Read_Processing/README.pdf` and `TrimRead.py` were read:
Trim Galore first removes the standard Illumina adapter (`--illumina`,
AGATCGGAAGAGC) and then the two hairpin motifs.

🟢 NEB PS-E7140S v1.0 lists the kit components as EM-seq Index Primers 1–24
(E7141–E7164) and the NEBNext EM-seq Adaptor (E7165).

🟡 Under the 2026-12-20 user rule for standard vendor chemistry, the page draws the
methylated adapter with standard TruSeq-type NEBNext arms, and the indexing PCR
primers as the standard P5–i5–Read 1 and P7–i7–Read 2 family. The final library
reads 5′-P5–i5–Read 1 arm–converted original–hairpin junction–protected copy–Read 2
arm–i7–P7-3′. Read 1 therefore starts in the converted original strand and Read 2
in the protected copy, which matches the main text's statement of the two reads.
NEB does not print the E7165 oligos, the loop or fork joining the arms, or their
cytosine modification state, so the first PCR contacts on the converted strand
are not drawn. The study names neither index primer and does not report index
read lengths.

🟡 The lane identifier ATTACTCGCCTATCCT printed in the supplement for SRR19719032
splits into ATTACTCG and CCTATCCT, the index reads of the NEBNext i701 and i503
primers (computed from `lib/illumina.py`). This supports standard 8-base dual
indexes; it does not name the primer product used.

Published discrepancies, now declared in the graph and shown on the page:

| Item | Main Methods (line 156) | Supplemental Protocol | Model |
|---|---|---|---|
| Methylated adapter | E7536 | E7165 from E7140 (Step 5) | Step 5; standard arms |
| Uracil-site endonuclease | EndoVI (M0304) | Endonuclease IV (M0304) (Step 4) | Endonuclease IV |
| Bisulfite kit | ab117127 | ab11727 (Step 6) | ab117127 |
