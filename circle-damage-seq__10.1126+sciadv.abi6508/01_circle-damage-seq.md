# Circle-damage-seq

The major mechanism of melanoma mutations is based on deamination of cytosine in pyrimidine dimers as determined by circle damage sequencing. Science Advances (2021), [doi:10.1126/sciadv.abi6508](https://doi.org/10.1126/sciadv.abi6508).

Source scope: 🟢 published main article PMC8324051, Methods text139–185, including genomic CPD, deaminated-CPD and separate E. coli DpnI pilot; adapter spelling checked in original PDF p11. The scope also includes Figure 1 and the PCR-enrichment notes of the [NEB E7645/E7103 manual, v6.1 (May 2020)](https://www.neb.com/-/media/nebus/files/manuals/manuale7645.pdf?rev=8b4c7f67ccca4b4a805ceed982ef49b6). That figure supports the hairpin-to-open-adapter role of USER. The manual lists several oligo kits separately from the library-prep kit, so it leaves the study selection open. Mandatory scraper reviewed (7 candidates from PDF/XML representations of the same article). The EuropePMC supplementary ZIP contains main-article figure JPG/GIF files, not the cited supplementary text. No inference of supplementary absence follows. The schematic follows the selected genomic CPD route; the two other routes remain explicitly separate. No complete linked-source or absence audit.

🟢 Genomic DNA is circularized before lesion-directed opening. This is not ordinary linear CPD mapping and not a general inverse-PCR library. Fibroblast CPD libraries use UVB1000J/m² and immediate extraction; deaminated-CPD libraries use4000J/m² and24or48h at37°C. QuickDNA MiniprepPlus supplies isolated DNA. CovarisE220 generates300–400bp fragments at4°C; DCC5 cleanup elutes42µl. A50µl repair reaction contains1µgDNA, RNaseH2U, T4DNApolymerase3U, T4PNK10U and dNTPs,24°C30min/70°C20min; DCC5 elutes100µl and NanoDrop provides separate QC. Blunt1µgDNA is circularized using1600UT4ligase in200µl16°Covernight. After DCC5 cleanup, PlasmidSafe20U digests linear DNA37°C30min/70°C20min, then1.8×AMPure elutes35µl. Digestion products remain until cleanup; circularity or recovery is not assumed perfect.

🟢 CPD route: T4PDG10U+APE110U in40µlNEBuffer4/BSA37°C20min;1.8×cleanup/elute25µl; E.coliphrBphotolyase0.75µg in50µl under365nmUVA at15cm for90minRT;1.8×cleanup/elute32µl; S1nuclease5U in40µl for4minRT. EDTA/Tris quenches,70°C10min follows; source states1.8×AMPure72µl/elute48µl. Full lesion-specific cuts and off-products remain unassembled rather than assigning genomic coordinates.

🟢 Deaminated-CPD route instead applies photolyase first, cleans/elutes35µl, then UDG5U+APE110U in40µl37°C20min, cleans/elutes32µl and applies S1. It does not inherit T4PDG from the CPD branch. The separate E.coli pilot uses RsaI/AluI fragmentation and a USER-cleavable hairpin before circularization/DpnI opening and NextSeq500PE75; it is not incorporated into the genomic graph.

🟢 After S1: Klenowexo-minus10U/dATP0.2mM in55µl37°C30min/70°C30min. UltraIILigationMasterMix30µl+Enhancer1µl+1.5µMadapter3µl is added directly and incubated20°C15min; USER3U37°C20min follows. Source states93µl ligation, although listed55+30+1+3=89µl. Preserve this apparent volume discrepancy, with4µl unassigned. Cleanup is1×AMPure96µl followed by0.5×300–1000bp selection/elute25µl.

🟢 Adapter orderings are literal, including both terminal variants:

```
5'-phos-GATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCTACACGACGCTCTTCCGATC*T-3'
5'-phos-GATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCTACACGACGCTCTTCCGATC*C-3'
```

The 5′ phosphate, internal deoxyuridine and final phosphorothioate bond are retained. The source PDF prints the shorter right arm `ACACTCTTTCCT…`, where the commercial sequencing arm starts `ACACTCTTTCCCT…`.

🟡 The diagram follows one inferred ligatable class bearing the printed T-ended adapter at both ends. The 12-base stems pair as printed, and each T overhang can pair with a dA-tailed end. USER removes the two inner dU bases and opens the hairpins into Y ends. Both opened arms remain in the model. The printed C-ended stock is a separate input whose pairing and contribution remain open. The drawing leaves the mix of unsealed and differently adapted molecules open.

### Fixed-arm inference for the indexed product

The original Methods list separate 10 µM NEBNext i5 and i7 primers. The study-period NEB E7645/E7103 guide v6.1 (May 2020) lists the separate dual-index option E7600. The official [E7600 Set 1 manual v6.0](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7600.pdf) and [E7780 Set 2 manual v3.0](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7780.pdf), both June 2024, print 10 µM separate primers with the same fixed P5 and P7 ends and fixed 3′ adapter-priming sequences. The index varies between members. These orders support the displayed common family for the reported preparation. Its exact study kit, historical revision, members and index sequences remain open.

The i7 arm pairs across the printed left flank and junction dA on the separated USER-opened strand. Copying produces the complement of the printed shorter right arm at the opposite end. The terminal matching suffix of the i5 primer pairs to that copy beyond the C difference. Its complete primer order supplies the longer canonical Read 1 arm to the next copy without changing what the paper printed for the native adapter. This gives fixed P5 and reverse-complement P7 outer ends and standard mate primer contacts for the modeled product. Treatment of the C-ended variant and the distribution of founding PCR geometries remain open.

🟢 PCR lists25µllibrary+25µlQ5+2.5µli5+2.5µli7 but calls this50µl; listed sum55µl is a second apparent source volume discrepancy. Initial98°C30s,12cycles98°C10s/65°C75s,65°C5min;1×AMPure50µl/elute20µl. Qubit3/Bioanalyzer/KAPAlibraryquantification are distinct analytical QC allocations. HiSeq2500PE150 is acquisition; later2×80 hard clipping/divergent alignments are computational. Their selected cut interpretation is not an assertion of universal perfect lesion specificity.

Open scope: exact study primer members, index reads and the distribution of products incorporating the alternate printed C-ended oligo. Official PMC Cloud and BioStudies list the article and main-figure material without providing the linked supplemental original. The AAAS supplement was recovered and read on 2026-12-20 (section below); it delegates no further procedural source. No reads were sampled.

### Post-USER DNA recovery

The published Adapter ligation Methods describe a 96 µl (1×) AMPure XP cleanup followed by a separate 0.5-volume AMPure selection for 300–1000 bp DNA. The 25 µl Tris-HCl eluate is the retained input to library amplification. The source does not assign individual bead and supernatant transfers or a quantitative size recovery.

## (2026-12-20) recovered source: AAAS Supplementary Materials

Read: Jin et al., Sci. Adv. 7, eabi6508, Supplementary Materials PDF (`sciadv.abi6508_sm.pdf`,
9 pp), all pages. The rendered Fig. S1 and Fig. S2 pages were inspected. The oligo scraper
returned four hits, all axis labels of nucleotide-context plots.

- 🟢 The title page lists "Figs. S1 to S8" only. The supplement has no supplementary
  methods, oligo table, adapter order, PCR primer member, index sequence or acquisition
  setting. It therefore does not cover the two printed adapter variants (`…GATC*T` and
  `…GATC*C`) or the final NEBNext i5/i7 indexing. The main-article Methods remain the only
  study source for both, and the existing inference for the indexed product is unchanged.
- 🟢 Fig. S2 legend, for the endogenous fibroblast library: "Divergent reads … with single
  nucleotide gaps indicate the positions of UVB-induced CPDs … The base in the gap between
  divergent reads is the 5’ base of the CPD." Some gaps reflect CPDs on the opposite strand.
  Panels B–E show read stacks along fibroblast genes. This agrees with the modelled readout.
- 🟢 Fig. S1B outlines the separate E. coli pilot: circularization, a DpnI break at
  G6mATC, adaptor ligation and sequencing, then divergent paired reads at the cut site. The
  pilot stays outside the genomic graph.

No discrepancy with the main article was found. Still open: which variant, or mixture, of
the printed adapter stock was ligated; the study's NEBNext primer kit revision, members
and index bases; and index acquisition. The supplement does not resolve these, so only raw
reads (GSE159807) could narrow the adapter-variant question.
