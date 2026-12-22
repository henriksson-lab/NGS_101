# NAD captureSeq — bounded component evidence

🟢 Cahová et al., [defining Nature2015 article](https://doi.org/10.1038/nature14020). Its published Supplementary Table1 opening was read in extracted text. The later same-method [Winz et al., Nature Protocols12,122–149(2017)](https://doi.org/10.1038/nprot.2016.163) has available published SI; Fig1/3 component benchmarks and the test-PCR calculation note were read. The publisher’s Extended Data Figure 2 also supports the post-PCR selection described below.

**This note covers library-preparation components, not a reconstructed2015 NAD capture recipe.** The full defining chemistry Methods remain inaccessible via the checked routes. The [2017 article mirror](https://www.researchgate.net/publication/311646218_Capture_and_sequencing_of_NAD-capped_RNA_sequences_with_NAD_captureSeq) provides the later protocol text. Its preparation discussion describes design changes to the first adapter and compares bead supports, and its size-selection section offers native PAGE alongside the earlier agarose route. These choices belong to the 2017 workflow. The 2015 oligo table and figures govern the historical reconstruction.

## 2015 oligo contacts and JM109 sample barcodes

🟢 Supplementary Table 1, page 1, prints AdaptorA as `3′ rAp-5′-5′-pCTGTAGGCACCATCAAT-spacer C3 3′` and AdaptorB as `3′ rAp-5′-5′-pCNNNNNGCTGTTCGTCAGGAGAGG-spacer C3 3′`. Preserve the source's five unspecified nucleotides in AdaptorB. Their experimental purpose and individual sequences remain open.

🟡 The table's RTprimerA (`ATTGATGGTGCCTACAG`) is the reverse complement of all 17 DNA bases in AdaptorA. RTprimerB (`CCTCTCCTGACGAACAGC`) is the reverse complement of the 18 known bases immediately 3′ of the AdaptorB N5 tract. At the second contact, the RT primer’s 3′ end would extend toward the N5 tract. These contacts follow from the listed oligos. The full Methods are still needed to place them on the actual RNA–DNA intermediates.

🟢 The original PDF underlines the six 5′ bases of each barcoded primer. For the matched JM109 comparison in Extended Data Fig. 2b, the table assigns Fwd-BC1 (`AACTTG`) and Rev-BC2 (`CCACGC`) to A1, and Fwd-BC3 and Rev-BC4 (both `GCTCCA`) to B1. The forward primers share the 3′ suffix `GTCCTTGGTGCCCGAGTG`, which is reverse-complementary to phosphorylated, 3′-C3-blocked AnchorA (`pCACTCGGGCACCAAGGAC-spacer C3`). The reverse primer suffix is identical to RTprimerA in both samples. These sequence relations constrain the candidate PCR contacts. The complete precursor, exact junctions, final sequencing adapters and read layout remain open.

🟢 **2017 SI Fig1 actual RNA ligation benchmark:**5pmol pooled5′-phosphorylated random21mer RNA is first dephosphorylated with FastAP in10µl containing2×standard ligation buffer/2-ME/BSA and no DMSO; the reaction is heat-inactivated. Water, phosphorylated and preadenylated17nt DNA adapters with3′C3 blocks, DMSO and RNL1, RNL2truncated or both are then added. Twelve-percent denaturing PAGE/SYBR Gold/Typhoon analysis compares physical ligation products and residual RNA. This is a component benchmark, not a total-RNA NAD enrichment preparation.

🟢 **2017 SI Fig3 actual cDNA-tail/anchor benchmarks:** TdT tailing compares CTP/GTP concentration ranges on specified single- and double-stranded DNA substrates, and separately varies terminal DNA base and NTP. Fig3d/e ligates source5′-phosphorylated,3′C3-blocked cDNA anchor plus its complementary strand with2/3nt overhangs to tailed random21mer DNA. Fig3f uses a2ntG-overhang anchor after TdT/CTP treatment (0.5µM DNA,125µM CTP,10min), measured by radiolabel/PAGE. RNA nucleotide addition to DNA by TdT is preserved as stated; no generic dC-tail recipe is substituted. These local experiments establish actual downstream chemical components.

The 2017 supplementary PCR note describes analytical dilution and
estimating final cycle reduction. The defining 2015 workflow is described
below from the published figure. The full Methods and settings remain open.

## 2015 amplified cDNA handoff to sequencing

🟢 Extended Data Figure 2b,c identifies agarose gel selection on **PCR-amplified cDNA** from the laboratory strains JM109 and K-12. For JM109, the control A1 and captured sample B1 both used the 120–160 bp window. The corresponding K-12 control A2 and captured sample B2 used the same window. In the separate JM109 comparison, the control A3 and captured sample B3 both used the broader 50–300 bp window. The selected amplified DNA feeds the corresponding sequencing library. The three paired comparisons stay separate. These are gel windows on amplified DNA, so the numbers cannot be used directly as RNA insert lengths.

The full 2015 Methods remain open for adapter pairing, PCR conditions, and final library geometry. The separate 2017 protocol does not establish those settings for the 2015 library.

## 2015 library order from the defining figure

The original publisher slide for Figure 1 shows all of these stages for
total RNA. The NAD-linked end is modified, biotinylated and captured on
streptavidin beads. The first adapter joins the opposite RNA end while
the RNA remains bead-bound. Reverse transcription then produces the
first cDNA. It carries the RT primer at its 5′ end and the tail at its
3′ end. The figure places the second-adapter ligation at that tail and
then sends the resulting DNA into PCR and sequencing. The illustrated
CCC/GGG contact does not establish the polymer chemistry of each base,
the distribution of tail lengths, or the exact occupied register.
[Publisher Figure 1 slide](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature14020/MediaObjects/41586_2015_BFnature14020_MOESM17_ESM.ppt)

For the matched laboratory JM109 A1/B1 comparison, the Figure 1
orientation and Table 1 orders give a conditional PCR path. The shared
forward-primer 3′ arm can bind AnchorA on the first cDNA. A copy made
from that contact can then expose the complement of RTprimerA for the
reverse primer. This places the A1 and B1 barcodes at distinct primer
ends without assigning a complete native duplex or full sequencing
adapter. No sequencing reads were examined.

## Private AdaptorA and first-cDNA schematic

The local schematic models the first adaptor ligation and reverse
transcription reported in Figure 1. It starts at bead-associated RNA.
The ligation view shows the selected 3′ hydroxyl meeting the preadenylated
5′ end of AdaptorA and retains the distal C3 spacer. RTprimerA pairs
across the whole AdaptorA body with its 3′ end facing the RNA. The cDNA
retains that primer sequence, with the extent of RNA copying unspecified.
The full native route still requires the 2015 Methods, particularly for
the capture workup, cDNA tail chemistry, and final library preparation and
read geometry. [Figure 1](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature14020/MediaObjects/41586_2015_BFnature14020_MOESM17_ESM.ppt) · [Supplementary Table 1](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature14020/MediaObjects/41586_2015_BFnature14020_MOESM24_ESM.pdf)

## Conditional cDNA recovery, tail and anchor contact

Supplementary Table 1 gives the two 2015 anchor orders. AnchorA
pairs to AnchorB while leaving two 3′ G bases on AnchorB. The
private schematic shows the resulting contact with a representative
cDNA 3′ C tail. The authors' later procedural reference supports
alkaline release, recovery before tailing, and use of terminal
transferase and CTP in its own two-G anchor workflow. The 2015
tail chemistry, length distribution, anchor occupancy and sequencing
setup remain open.
[2015 article and Supplementary Table 1](https://www.nature.com/articles/nature14020),
[2017 detailed protocol, steps 82–92](https://doi.org/10.1038/nprot.2016.163)

## Source follow-up

The 2015 oligo table supplies the AnchorA and AnchorB orders. The later Winz et al. protocol’s Supplementary Figure 2d–e reports ligation with the same phosphorylated C3-blocked AnchorA and a complementary support strand. The private graph shows a conditional selected C-tailed cDNA and AnchorA product with the join marked. The actual 2015 substrate occupancy, sealing and sequencing-library continuation remain open.

## Source follow-up

The selected B1 laboratory JM109 preparation uses Fwd-BC3 and Rev-BC4 in Supplementary Table 1. The graph derives conditional successive copies from their complete printed orders. The first copies from the AnchorA-derived region, and the second copies from the newly exposed complement of RTprimerA. The original C3 spacer remains on the template, and each inline barcode is preserved as the corresponding primer’s feature. The complete native library and read configuration remain open.


### Selected B1 library handoff

Extended Data Figure 2 identifies the B1 library and its 120–160 bp PCR cDNA input. A1 is the independently prepared control. For data set 1, Supplementary Data 1 presents separate processed annotation counts for the forward and reverse strands of B1 and A1. The two inline barcodes shown in the cDNA schematic come from the selected PCR primers. Sequencing-library assembly, acquired read roles and sequencer index roles remain open. [Published article, Extended Data Figure 2](https://www.nature.com/articles/nature14020) · [Supplementary Data 1](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature14020/MediaObjects/41586_2015_BFnature14020_MOESM25_ESM.xlsx)

The article lists GeneProf submissions gpXP_001108, gpXP_001123, and gpXP_001153. The GeneProf site could not be reached during this check. No reads were sampled while the original preparation Methods remain unread. [Published data deposition statement](https://www.nature.com/articles/nature14020)

## Access check (2026-12-20)

The defining publisher article was requested again from nature.com (HTML and
PDF routes). Both returned the subscription page without Methods, and Europe
PMC has no open full text. The source hold therefore stays and the protocol
remains disabled. An interactive institutional browser download of the
published Methods would unblock the next review.

## 2026-12-21 published Methods (supersedes the “Methods inaccessible” statements above)

The user supplied the published Nature PDF and Supplementary Table 1 (browser download 2026-12-21,
`user_nad_*` in the source directory; the table is byte-identical to MOESM24). The published Methods
now govern the 2015 reconstruction; the 2017 protocol is no longer needed for any drawn step.

🟢 **Capture.** Total RNA (100 µg) is treated with ADPRC and 4-pentyn-1-ol (fully treated sample;
the minus-ADPRC control omits the enzyme), CuAAC-coupled to biotin-PEG3-azide and bound to
streptavidin agarose in Mobicol columns, with 8 M urea washes.

🟢 **Ligation and amplification protocol.** On the beads: adenylated 3′-adaptor (AdaptorA or B,
5 µM) with T4 RNA ligase and truncated T4 RNA ligase 2 in buffer with 15% DMSO, 16 h at 4 °C;
SuperScript II RT from RTprimerA (5 µM), 60 min at 37 °C; Exonuclease I to remove free
single-stranded primers; RNA hydrolysis in 0.15 M NaOH, 25 min at 55 °C, and recovery of the cDNA
from the column flow-through by ethanol precipitation; TdT tailing with 1.25 mM **CTP** (30 min,
37 °C; 70 °C 10 min); then ligation of the annealed AnchorA/AnchorB anchor with T4 DNA ligase
(10 mM ATP, 16 h at 4 °C). The pre-adenylated adaptor follows the cited Hafner et al. (2008)
synthesis (ref. 32; read in PMC2847350), which only concerns adaptor preparation.

🟢 **NGS.** The cDNA was PCR amplified; the 120–160 bp region (sets 1 and 2) or 50–300 bp (set 3)
was cut from a 2% agarose gel and either amplified again or directly barcoded by PCR with the
Supplementary Table 1 barcoding primers. The core facility made libraries with the NEB gDNA kit and
TruSeq adaptors from the TruSeq RNA kit and sequenced HiSeq 2000, 100 bp single end. RobiNA
demultiplexed by barcode and split forward from reverse reads by the adaptor sequence at the read
5′ end; leading tail-derived Gs were trimmed from forward reads and reverse reads were
reverse-complemented.

🟡 **Inferences in the schematic.** The Methods do not name the primers of the first PCR. Supplementary
Table 1 lists one non-barcoded “Primer fwd” (`GTCCTTGGTGCCCGAGTG`, the reverse complement of AnchorA);
RTprimerA is drawn as the reverse primer because it is the only listed oligo for that end. Whether B1
was re-amplified before barcoding is not stated; the schematic shows direct barcoding. The tail is
drawn as the CC window that pairs with AnchorB's GG overhang; its length is open. The NEB end
repair/dA-tailing, the TruSeq single-index Y-adapter and the P5/P7 enrichment PCR are standard vendor
chemistry drawn from `lib/illumina` under the 2026-12-20 rule; the adapter index member and any index
read are not reported. Ligation is non-directional, so Read 1 starts at either barcoded end, matching
the forward/reverse split in the analysis.

No published error or conflict was found between the Methods, Figure 1, Extended Data Figure 2 and
Supplementary Table 1. The `defining_methods` hold is covered and the page carries the graph-complete
marker.
