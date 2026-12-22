# CATS: tailing and switching for RNA or DNA

Turchinovich et al. (2014), **Capture and Amplification by Tailing and Switching (CATS)**. [Defining DOI](https://doi.org/10.4161/rna.29304). PublishedPMC4179956 main68–82/154–166 and publishedSI FigS1–S4/whole selected oligo patterns read; two originals. Mandatory scraper31candidates/three text files (PDF/XML main are the same original). Superseded vendor implementations are not imported.

🟢 CATS tails short RNA with E.coliPAP/ATP (37°C10min;65°C20min inactivation), or short DNA with TdT/dATP (37°C30min;70°C10min). These are alternative inputs to one method, not simultaneous multiomics or additional protocol counts. Native circulating/bisulfite DNA is95°C5min-denatured before tailing. Conditional10min T4PNK pretreatment is distinct from the synthetic-control default and was beneficial for plasma/Mg-fragmented RNA. No inferred ATP-free condition or temperature is supplied.

🟢 One microliter tailed template,2.5ul RTbuffer containing20%DMSO and1ul anchored primer are72°C2min/42°C1min-treated **before** enzyme master mix. SmartScribe then copies RNA (RT) or DNA (DNA extension) for15min42°C. Add1ul10uM TSO8 only afterwards; incubate another15min42°C and70°C10min-inactivate. The original SmartScribe addition is tracked as a co-retained same-tube component at switching, not another fresh enzyme addition. Non-templated terminal bases are predominantlyC, not an established fixedCCC tail or guaranteed switching product.

🟢 Primer sequences5′→3′: RT primer `AGACGTGTGCTCTTCCGATCT(T)30V`; selected TSO8 `Biotin-GTTCAGAGTTCTACAGTCCGACGATCrGrGrG`. The5′biotin block and three3′RNA guanosines are retained; other TSO controls, including G-Ab-Ab-Ab and TSO8ACA, are not substituted. PCR forward `CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT`; reverse `AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA`. CGTGAT is a fixed sample index; no molecule UMI is assigned.

🟢 Take1or10ul RT product into100ul QiagenTaq PCR with250nM each primer, retaining unused RT stock. Actual sample-specific cycle programme remains unassigned here. QIAquick column cleanup precedes **preparative4%agarose/PureLink gel extraction** for NGS; Bioanalyzer is a separate analytical allocation. Empty/concatemer products are not declared perfectly absent. MiSeq loading uses5nM library/0.2NNaOH5min then11pM. Source custom sequencing primer is `GTTCAGAGTTCTACAGTCCGACGATCGGG` (SI FigS4). A50-cycle reagent kit was run for77cycles; this is not relabelled77bpRead1 without a mask.

🟢 Figure 2A (printed p. 820) labels the P5-arm primer forward and the P7-arm primer reverse. The Methods use the opposite labels for the same oligos. The model names the P5 and P7 arms and retains the Methods labels on their stocks.

🟡 For the cel-miR-39 control in Figure 2, the graph derives a representative first cDNA with the primer-derived dT tract and the depicted three-base switching junction. The P5-arm primer lands on the copied TSO site and makes a second cDNA. The P7-arm primer lands on the copied RT handle and installs the index. Copying that indexed strand yields the duplex with both full sites for repeated amplification. These copies occur in one PCR and do not imply intervening transfers. The full reaction mixture includes the other source templates and products.

The graph defaults to the R10 poly(A)-enriched U2OS RNA library.
The synthetic RNA and DNA preparations have separate graph branches.
Native template ends, tail lengths, switching-junction distribution
and exact read masks remain open.

The defining Methods report endogenous U2OS poly(A)-enriched RNA and
bisulfite-treated DNA alongside the synthetic control. The model carries
the selected control's PCR product sequence through column and gel recovery,
QC and loading. The full Figure S4 primer pairs on this representative
library across the copied TSO and three-base switching region. The
acquisition mask remains unspecified. The R10 model starts from the
fragmented, poly(A)-enriched stock described by the authors. Exact
historical guide revisions for its upstream enrichment and fragmentation
remain open. The QIAamp and EpiTect preparations belong to the separate
bisulfite-treated DNA route.

### RNA-control sequencing recovery

The published Materials and Methods separate column recovery of amplified cDNA from preparative 4% agarose extraction and Bioanalyzer analysis. The private preview follows the selected gel fraction through PureLink extraction, analytical QC, alkaline denaturation, and MiSeq loading. Supplementary Figure 4 supplies the custom sequencing primer shown on a representative product. The exact gel interval and allocation of the 77 cycles between read and index acquisition remain open.

### First-strand preincubation

The optimized Materials and Methods first heat the tailed substrate
with anchored poly(dT) in DMSO-containing buffer. The resulting
primer–template preparation receives the SmartScribe master mix at
the next step. The schematic now shows the two operations and carries
the same primer forward without assigning its occupied binding fraction.
[Published article, Materials and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4179956/)

### Synthetic control before reverse transcription

Figure 2 and the Results on Illumina library construction identify the
full-length synthetic cel-miR-39 RNA and DNA controls. Materials and
Methods specify E. coli PAP with ATP on RNA and TdT with dATP on DNA.
Both private branches now show the matched control before and after
adding a variable 3′ poly(A) tract. The known target is visible while
tail length and exact primer register stay open. The drawing follows
the full-length control class and does not assign that sequence to the
shorter RNA species described in the Results.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC4179956/)

## Source follow-up

The published optimized-library Materials and Methods (PMC4179956 JATS line 162) distinguish PAP, ATP, PAP buffer and recombinant RNase inhibitor for the RNA control, and TdT, dATP and TdT buffer for the DNA control. The graph exposes those physical contributors and terminates the tailing enzyme with the branch-specific source heat treatment before RT priming. Native tail lengths and the MiSeq cycle split remain open.

## Source follow-up

The optimized-library Methods (PMC4179956 JATS line 162) name a single Qiagen Taq PCR master mix. Its enzyme, nucleotide and buffer contributions now feed the three representative copies and subsequent cycling within the same reaction. The native template population and index acquisition remain open.

### Selected control sequencing pool

The Results describe the cel-miR-39 RNA control sequenced with R10,
and the DNA control with the circulating DNA libraries. The graph shows
the selected control contribution entering its documented pool, then
the MiSeq handoff with the custom primer from Supplementary Figure S4,
option 1. Read 1 is declared for that primer. The split of the reported
77 overall cycles and the exact gel size interval remain open. A search
by article title, DOI and control name did not identify a matching
public deposit for checking the read mask.


### Endogenous human RNA library branch

The paper prepared R10 and R5 from fragmented, poly(A)-enriched U2OS
RNA and reports T4 PNK treatment before in vitro poly(A) tailing.
R10 entered a MiSeq pool together with the separate synthetic control
library. The shared acquisition does not assign the control’s insert,
native terminal bases or exact occupied primer contacts to the human
RNA library. The circulating RNA branch is a separate preparation.
[Published article, biological-sample libraries](https://pmc.ncbi.nlm.nih.gov/articles/PMC4179956/)


## Selected RNA-control gel recovery

Supplementary Figure S5A shows the C39R band just below the 200 bp marker in the preparative 4% gel and a separate Bioanalyzer profile after gel extraction. The graph identifies this retained class and its post-extraction assessment. The exact excision boundaries remain open. The 3% comparison in Figure 2B applies to the separate analytical route. The remaining acquisition question is how the reported 77 MiSeq cycles were allocated to Read 1 and any other reads. A bounded archive search did not locate a matching study run. [Published article and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC4179956/)

## Lower bound from the R10 run profile

Figure 3A plots nucleotide content by position for the R10 pool that the
Results identify as containing the synthetic C39R library. The plot has
data in its labeled 70–74 position bin. This supports a conservative
minimum of 70 bases for the custom-primed Read 1 of the pooled run.
The plot summarizes the pool. It leaves individual control-read lengths
open. Deep Sequencing reports 77 run cycles with a nominal 50-cycle MiSeq
kit and does not specify their allocation. Exact Read 1 cycles and any
Read 2 or index sequencing still require that run's metadata. No reads
were sampled.
[Published article, Figure 3A and Deep Sequencing](https://pmc.ncbi.nlm.nih.gov/articles/PMC4179956/)

## Historical 50-cycle MiSeq kit comparison

Illumina MiSeq System User Guide 15027617 Rev. H (March 2013),
printed pp. 10–11, identifies the 50-cycle v2 kit MS-102-2001 and
lists 75 cycles of sequencing capacity for that reagent kit. The paper
reports 77 cycles and leaves the kit revision unassigned. The capacity
comparison cannot identify the original revision, the run mask, or
the number of cycles spent on individual template and index reads.
[Illumina MiSeq System User Guide, reagent kit sizes](https://genecenter.ru/resources/miseq_system.pdf#page=18)

## Selected R10 library and acquisition

The primary schematic follows fragmented, poly(A)-enriched U2OS RNA
through PNK pretreatment, tailing, anchored cDNA synthesis, template
switching, PCR and library recovery. The authors explicitly apply the
synthetic RNA method to this cellular sample and name the local PNK
step. Supplementary Figure S5A (PDF p. 9) shows an R10 lane at 19 PCR
cycles, preparative 4% agarose gel recovery and a post-extraction sizing
profile. The native 3′ end needed for tailing and the representative
switch junction are inferred. The native input sequence and PCR aliquot
volume remain open. The Results report the R10 library peak at
171 bp by Bioanalyzer. Exact gel excision limits remain open.

The open molecular route carries the representative PCR-derived ends
through PureLink gel recovery, 5 nM dilution, alkaline strand separation
and the final 11 pM dilution before MiSeq loading. The denatured strands
retain the ends shown in the readout. The pooled control is a separate
library. The Results report a 10% C39R contribution to R10 and leave the
exact mixing stage open. The Bioanalyzer checks a separate aliquot;
adapter and tail trimming occurs during read analysis.
[Defining paper, Results, Deep Sequencing and Data Analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC4179956/)

The study's custom Read 1 primer is printed in Supplementary Figure S4,
option 1. Its contact spans the copied switch interval of the candidate
duplex assembled from the two printed PCR primers. The physical library
contains the sample index from the PCR primer. The article reports
77 MiSeq cycles overall, and Figure 3A supports a minimum of 70 bases
in the R10 pool, which also contained the independently prepared C39R
control. The exact Read 1 length and any Read 2 or index acquisition
remain unassigned. Searches by title, DOI, author, R10 and C39R
returned no matched public run. No reads were sampled.

[Defining paper and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC4179956/)
