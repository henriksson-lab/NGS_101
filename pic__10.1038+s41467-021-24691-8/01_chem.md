# PIC: source-qualified eight-cage transcript preparation

Honda et al. (2021), **High-depth spatial transcriptome analysis by photo-isolation chemistry**. [Published DOI](https://doi.org/10.1038/s41467-021-24691-8). Source mainPMC8292322.1 overview56–66, Methods136–176; published MOESM1 supplementary tablep7, original rendered at `/tmp/pic24-table.png`. PubMed identity34285220 counts as an administrative original: the three-original cap is closed. Other supplements and later detailed protocols remain unread. Mandatory scraper11candidates/one sequence-positive file; literal rows and colour/modification keys were verified in the actual table.

🟢 Selected eight-cage RT oligo, as written5′→3′: `GCCGGTAATACGACTCACTATAGGGtttGAGttCtACAGTCCGACGATCNNNNNNTCGAAGttTTTTTTTTTTTTTTTTTTTTTTV`. Lowercase `t` means **NPOM-caged dT**, not ordinary lowercase DNA. Six Ns are a molecular UMI and the red `TCGAAG` is a selected six-base inline sample barcode. The model retains exact caged positions as a local source property and on the corresponding segments. It does not replace the reagent with an uncaged canonical oligo. Other cage-count optimization controls are separate cases.

🟢 Fix3.7%formaldehyde10min,5%Triton3min,0.1NHCl5min,1MTris neutralization10min. Specimen65°C5min/cold rinse; primer mix65°C then4°C **before** addition of SSII/RNaseOut/DTT/buffer. RT42°C60min,70°CPBS10min. Optional immunostaining guides ROI selection;340–380nm15min uncages the selected material. Whole-specimen lysis0.1%Tween/ProteinaseK400ug/ml55°C30min retains unirradiated/background molecules; the graph does not predict a perfect molecular gate.

🟢 Pool lysates carrying distinct RT barcodes, MinElute-purify hybrids; take15ul for E.coli DNApolymerase/ligase/RNaseH second-strand synthesis16°C2h. AMPure cleanup; take6.4ul for MEGAscriptT7 transcription37°C17h. Then TURBODNase37°C15min, ExoSAP-IT37°C15min, magnesium-acetate fragmentation94°C3min/EDTAquench, RNACleanXP cleanup. These enzymatic products remain in the mixture until actual physical separation.

🟢 Take5ul aRNA for SSII/randomhexRT: `GCCTTGGCACCCGAGAATTCCANNNNNN`;65°C5min/cool beforeenzyme,25°C10min/42°C1h. Take9ul RT product for Phusion11cycles. Source RNA PCR1 is `AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA`; RNA PCR2 is `CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA`. The CGTGAT window is kept separately from the RT sample barcode. All four preparation aliquots preserve untransferred stock. AMPure selects250–500bp; Bioanalyzer and quantification are separate analytical allocations. HiSeq1500; main analysis extracts R1 pattern `NNNNNNCCCCCC` (UMI then RT sample label) and uses the paired read for gene alignment. Exact run/index-cycle settings and complete molecular landing geometry remain unassembled.

🟡 A PCR-eligible randomhexRT copy can retain a complementary interval from the uncaged first RT oligo. The model pairs the 16-base terminal interval of RNA PCR1 to that copy and pairs the 21-base terminal interval of RNA PCR2 to a complementary daughter interval of the randomhexRT handle. The contacts are conditional on retention and copying of the corresponding regions. The aRNA fragment boundaries and full amplicon remain open.

The main explicitly adapts CEL-seq2 amplification (overview56/64), but the graph declares its own source reagents/order and imports no whole CEL-seq2 constructor. Exact RNA, actual pooled specimen assignments and random aRNA fragment ends remain open. No complete chemical validation or source absence is claimed.

## Source-scope review (2026-12-20)

The pending “historical kit originals” hold was re-reviewed against the published Methods (PMC8292322, lines 136–176) and the MOESM1 Supplementary Table. The Methods give every library reagent, volume and program and do not delegate any step to CEL-seq2 or another procedure; CEL-seq2 (refs. 23/27/28 context, overview lines 56–64) is cited for comparison and design background, not as a procedural source. MOESM2 (reporting summary), MOESM3 (peer-review file) and MOESM4 (source data) contain no library chemistry. The named kits (SuperScript II, MinElute, MEGAscript T7, TURBO DNase, ExoSAP-IT, Phusion, AMPure XP, RNAClean XP, Clontech quantification) are used in their standard roles. The final P5/P7 arms are standard Illumina TruSeq Small RNA chemistry, with the study's own primer orders printed in the table, so no historical vendor manual revision is required under the 2026-12-20 rule. The hold is recorded as not applicable; sequencing-primer landing and the per-run index mask remain stated read limitations on the page rather than claims of source absence. Step labels now carry actions only; temperatures, times and amounts are condition inputs.


## Conditional indexed amplicon

The selected amplicon carries both published PCR primer arms,
the five bases between the forward contact and the first RT UMI,
and the two distinct sample identifiers. The same representative
duplex carries through sizing and analytical splits to the paired
read handoff. The transcript interval, exact fragment boundaries,
sequencing-primer contacts, and run and index cycle counts remain open.
[Published article and oligo table](https://pmc.ncbi.nlm.nih.gov/articles/PMC8292322/)

The published library preparation Methods describe high-sensitivity Bioanalyzer sizing and a separate Clontech quantification assay. The graph models each reported measurement on its analytical aliquot and passes the retained library to sequencing. The study does not assign a kit catalogue number or lot.


## Selected archive metadata

The dorsolateral mouse neural-tube replicate GSM4258767 (75DL-1) has a paired HiSeq 1500 run, SRR10867798. The XML lists corresponding original R1 and R2 files and fixes their stored lengths at 15 and 45 bases. The paper’s analysis assigns the UMI and sample barcode to Read 1 and maps Read 2. The instrument index schedule and assignment of the example primer barcodes to this replicate remain open. [NCBI run](https://www.ncbi.nlm.nih.gov/sra/SRR10867798)

The modeled selected cDNA carries both inline identifiers through the promoter-bearing duplex, amplified RNA and second reverse transcription. The two final PCR primer contacts are checked on that inherited interval. The full amplified RNA start and fragmentation endpoints remain open.

## RNA amplification and selected fragment

The published IVT method supplies nucleotide stocks and T7 polymerase
separately. The graph retains the parental promoter-bearing DNA after
transcription and carries it into the reported DNase treatment alongside
new amplified RNA. Fragmentation and bead recovery select a representative
identifier-bearing RNA interval before random-primed RT. The physical
fragment ends and occupied sequencing-primer positions remain open.
The final diagram distinguishes the inline RT barcode and UMI from the
separate PCR index. [Published PIC Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8292322/)
