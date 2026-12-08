# sci-L3-WGS

High-Throughput Single-Cell Sequencing with Linear Amplification. Molecular Cell (2019), [doi:10.1016/j.molcel.2019.08.002](https://doi.org/10.1016/j.molcel.2019.08.002).

🟢 Source: associated author manuscript PMC6874760, Methods276–298 and Fig1B/Fig2captions764/770. ONE original counted before opening; final published version, SI and TableS5 remain unreviewed. Mandatory scraper reviewed13hits from main, preserving RNA notation and phosphate ends. The selected cultured-cell DNA-only WGS route is separate from germ-cell-specific preparation, targeted PCR and RNA/DNA coassay. Positive associated-source preparation does not certify final-version equivalence.

🟢 Three combinatorial barcode rounds surround T7 linear amplification. Nucleosome depletion adapts SCI-seq xSDS (Vitak2017,10.1038/nmeth.4154); main278 explicitly modifies the buffer for LIANTI compatibility. Main284/288 describes LIANTI(10.1126/science.aak9787) as the looped-transposon/RT design influence. These support scoped component adaptation, not inherited complete recipes.

🟢 Cultured cells:1.5%formaldehydeRT10min, glycinequenchice5min, lysisbufferwash(60mMTrisAc8.3/2mMEDTA/15mMDTT).0.1%IGEPALice20min gives nuclei; pellet/washNEBuffer2.1. Nucleosome depletion0.3%SDS42°C30min/500rpm; add180µl10%TritonX42°C30min; wash2×lysisbuffer/resuspend20000nuclei/µl. Exact unrecovered fractions/crosslink products are not classified perfectly.

🟢 Both Tn5 oligo5′ ends are phosphorylated:

```
5'/Phos/CTGTCTCTTATACACATCT
5'/Phos/GTCTTG [8 nt bc1] AGATGTGTATAAGAGACAG
```

The accepted JATS loses the bc1 width as `xrefXX`. The [published STAR Methods](https://shendure-web.gs.washington.edu/documents/yin_mol_cell_2019.pdf) give eight positions in the oligo design and confirm 8 nt during demultiplexing. The exact Table S5 members remain open. Source duplex annealing95°C5min then−0.1°C/cycle/9s/cycle700cycles→25°C; diluted1.5µM. Equimolar assembly with LucigenTn5 atRT30min produces0.2µM transposome stocks; a0.1µM test dilution is a source alternative, not substituted universally.

🟢24first-round wells contain1.5µlnuclei/6.5µlwater/0.7µl50mMMgCl2/1.2µltransposome,55°C20min. Add5µl40mMEDTA/1mMspermidinestop, physicallypool, add1mllysisbuffer/pellet. Resuspend312µl dNTP/MgTrisbuffer/water/lysisbuffer and redistribute4.7µl into64second-round wells. Each receives0.8µl1.5µMhairpin plus1.18µlT4ligasemix/PEG4000,20°C30min. Source hairpin order:

```
CAAGAC [reverse complement bc2,7nt] CAGGAGCGAGCTGCATCCC AATTTAATACGACTCACTATA GGGATGCAGCTCGCTCCTG [bc2,7nt]
```

The T7 promoter is in the loop; both-sided, one-sided and failed ligations remain distinct unassembled classes. Stop4µl, pool~630µl, stainDAPI5µg/ml and sort100–300nuclei per new well into3µllysisbuffer. A chosen well and unresolved other wells/uncollected nuclei are explicit; this is not one nucleus per well.

🟢 Lysis75°C45min, Qiagenprotease2mg/ml55°C8h,75°C30min; optional−80°Cstorage. BstWarmStart2.0 gap extension68°C5min precedes20µlHiScribeT7IVT37°C10–16h. EDTA2.2µl0.5M stops transcription; RCC5/elute18µl0.1×TE. Add0.6µlRNAprimer, dNTP/RNaseinhibitor before70°C1min/90°C20s/ice. LiteralRNAordering is `rArGrArUrGrUrGrUrArUrArArGrArGrArCrArG`, retained asRNA rather than substitutedDNA. SSIV runs55°C15min/60°C10min/65°C12min/70°C8min/75°C5min/80°C10min. Foldback RNA priming is possible with both-ended ligation; added RNA primer supports one-ended templates. The graph tracks the added RNA primer as a co-retained same-tube component after annealing, consumed as a structural primer at RT without a second stock addition. Possible foldback substrate classes remain unassembled; no intramolecular primer geometry is asserted.

🟢 RNaseH/RNaseA37°C30min cleaves transcripts and freeRNAprimers before Q5 second-strand synthesis. SSSprimer `NNNN [UMI] ZZZZZZ [bc3] GGGATGCAGCTCGCTCCTG` adds4ntUMI to individual IVTtranscripts, not original genomic DNA, plus6ntthirdcellbarcode. DCC5 and historicalNEBNextUltraII finishing/minimal3PCRcycles make WGS library. Symmetric finishing permits eitherP5/P7orientation; targeted PCR and RNA/DNA coassay finishing are not inherited.

Two text-matching exceptions cover the numbered hairpin components and adjacent annotated UMI/bc3 windows. Raw source patterns/full fixed-base fixtures remain locally checked; they are not concrete study codes. Needed: associatedSI and actual TableS5 original `https://pmc.ncbi.nlm.nih.gov/articles/instance/6874760/bin/NIHMS1537467-supplement-5.xls`, final published version and historical finishing kit. Exact end/ligation/RT/read geometry remains unassembled. No absent-disclosure or complete validation claim.

## Local second-round ligation

The associated manuscript STAR Methods (JATS lines 282 and 288) and
Fig. 2B caption (line 770) identify complementary transposon sp1 and
hairpin overhangs. The model pairs those terminal windows and marks the
inferred bond from the hairpin 3′ end to the transposon 5′ phosphate.
The selected local product keeps both barcode regions. The complete
two-ended population, exact first barcode width and WGS adapter primer
geometry remain unresolved.

## Whole-genome library finishing

The published proof of concept mixes cultured mouse and human cells.
The private view represents an endogenous mouse-derived molecule
within that preparation. The associated manuscript's Figure 1B
shows A-tailing and ligation for whole-genome library finishing
and permits either P5/P7 orientation. Its STAR Methods place the
finishing steps after second-strand purification and report minimal
PCR amplification. The graph now draws a representative dA-tailed
duplex, then a separate adapter-bearing PCR precursor. The exact
adapter stock strands, sealed ends, annealing sites and worked
library read layout remain open.

The STAR Methods gives NEBNext Ultra II as an example of a suitable
library kit. The available E7645 version 6.1 guide postdates the
publication and does not establish historical stock identity. The
publisher's final Methods and the Table S5 workbook remain to be
verified. [Associated article, STAR Methods and Figure 1B](https://pmc.ncbi.nlm.nih.gov/articles/PMC6874760/)

## Physical second-round redistribution

The defining [STAR Methods, Methods and molecular design of sci-L3-WGS](https://pmc.ncbi.nlm.nih.gov/articles/PMC6874760/)
gives 4.7 µL per second-round well from the resuspended nuclei, and
specifies hairpin ligation in 64 wells. That partition is now an
explicit material transfer. The schematic follows one well to ligation
and leaves peer nuclei counts, remaining volume, exact oligo orders
and final publisher Table S5 unresolved.

## Local gap-extension product and sequencing handoff

The final Figure 2C and STAR Methods p. e6 show that Bst extension makes a duplex promoter at a successful hairpin ligation. The private graph carries that local DNA duplex into IVT. It derives the paired region from the printed T7 loop and leaves the rest of the molecule unresolved. One successful join supports one promoter-bearing end and two successful joins support both ends. The exact full product classes and their occupancy remain open. Figure 2E retains two candidate RT mechanisms, an inherited foldback for a two-end precursor and the supplied RNA primer for a one-end precursor. [Published Figure 2C/E and STAR Methods](https://shendure-web.gs.washington.edu/documents/yin_mol_cell_2019.pdf#page=22)

The three tags identify the cell in combination. The third-round primer also supplies an RNA-copy UMI. Analysis reorders mates before reading the barcode fields, leaving the instrument-side landing unresolved. Table S5 ordering members, historical WGS adapter ends and loaded primer sites remain open.

## First-round transposome assembly

The associated STAR Methods describe annealing the two ordered DNA strands before loading the duplex into Tn5. The graph pairs the mosaic ends and preserves the 5′ phosphate on each strand. The long strand's ligation pad and eight-base barcode form the 5′ overhang. The short-strand phosphate serves insertion, and the long-strand phosphate serves the later hairpin ligation. The loaded DNA and catalytic components enter tagmentation from the same transposome. This contact verifies the precursor duplex. The complete post-insertion intermediate and individual ordered members remain open. The PMC link for Table S5 still requires retrieval through its download gate. [Associated STAR Methods, Transposome design and assembly](https://pmc.ncbi.nlm.nih.gov/articles/PMC6874760/) [Table S5 download](https://pmc.ncbi.nlm.nih.gov/articles/instance/6874760/bin/NIHMS1537467-supplement-5.xls)
