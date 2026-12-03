# NAD captureSeq — bounded component evidence

🟢 Cahová et al., [defining Nature2015 article](https://doi.org/10.1038/nature14020). Its published Supplementary Table1 opening was read in extracted text. The later same-method [Winz et al., Nature Protocols12,122–149(2017)](https://doi.org/10.1038/nprot.2016.163) has available published SI; Fig1/3 component benchmarks and the test-PCR calculation note were read. The publisher’s Extended Data Figure 2 also supports the post-PCR selection described below.

**This note covers library-preparation components, not a reconstructed2015 NAD capture recipe.** The full defining chemistry Methods and2017 detailed main remain inaccessible via standard routes. The main article's abstract is not substituted for preparation evidence. The2017 component demonstrations are version-qualified and do not prove recipe equivalence to2015.

🟢 The2015 table explicitly prints a preadenylated C3-blocked DNA adapterA (the source notation is `rAp-5′-5′-pCTGTAGGCACCATCAAT-spacer C3`) and adapterB with an `N5` region. Exact displayed N5 meaning, complete table styling, sample barcode assignments and full adapter junctions are not curated here. These entries are not adopted as complete molecular inputs.

🟢 **2017 SI Fig1 actual RNA ligation benchmark:**5pmol pooled5′-phosphorylated random21mer RNA is first dephosphorylated with FastAP in10µl containing2×standard ligation buffer/2-ME/BSA and no DMSO; the reaction is heat-inactivated. Water, phosphorylated and preadenylated17nt DNA adapters with3′C3 blocks, DMSO and RNL1, RNL2truncated or both are then added. Twelve-percent denaturing PAGE/SYBR Gold/Typhoon analysis compares physical ligation products and residual RNA. This is a component benchmark, not a total-RNA NAD enrichment preparation.

🟢 **2017 SI Fig3 actual cDNA-tail/anchor benchmarks:** TdT tailing compares CTP/GTP concentration ranges on specified single- and double-stranded DNA substrates, and separately varies terminal DNA base and NTP. Fig3d/e ligates source5′-phosphorylated,3′C3-blocked cDNA anchor plus its complementary strand with2/3nt overhangs to tailed random21mer DNA. Fig3f uses a2ntG-overhang anchor after TdT/CTP treatment (0.5µM DNA,125µM CTP,10min), measured by radiolabel/PAGE. RNA nucleotide addition to DNA by TdT is preserved as stated; no generic dC-tail recipe is substituted. These local experiments establish actual downstream chemical components.

The Fig2 caption merely identifies an ADPRC-product/Azide-PEG3-biotin CuAAC product; the original structure and central NAD reaction procedure were **not** inspected. It cannot support a source-read NAD conversion path. The supplementary PCR note describes analytical dilution and estimating final cycle reduction; it does not independently supply the missing whole library recipe. A private complete NGS graph is therefore deferred. No whole-method source review, accepted absence or public schematic is claimed.

## 2015 amplified cDNA handoff to sequencing

🟢 Extended Data Figure 2b,c identifies agarose gel selection on **PCR-amplified cDNA** from the laboratory strains JM109 and K-12. For JM109, the control A1 and captured sample B1 both used the 120–160 bp window. The corresponding K-12 control A2 and captured sample B2 used the same window. In the separate JM109 comparison, the control A3 and captured sample B3 both used the broader 50–300 bp window. The selected amplified DNA feeds the corresponding sequencing library. The three paired comparisons stay separate. These are gel windows on amplified DNA, so the numbers cannot be used directly as RNA insert lengths.

The full 2015 Methods remain open for adapter pairing, PCR conditions, and final library geometry. The separate 2017 protocol does not establish those settings for the 2015 library.
