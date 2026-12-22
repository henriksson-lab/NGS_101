# D-seq — reduced-dihydrouridine RT-stop libraries

Draycott et al. *Transcriptome-wide mapping reveals a diverse dihydrouridine landscape including mRNA*. PLOS Biology20:e3001622(2022). [Published article](https://doi.org/10.1371/journal.pbio.3001622).

## Source scope

Read the published main PMC9129914 Methods155/159–164, Results108 and actual Figure1 originalPDFp3, plus main supplemental-file identities. One original; PDF/XML are representations of that same article. Source investigation closed. Separate supplement originals, directly cited predecessors and vendor specifications remain unreviewed. Mandatory scraper ran; its18hits concern syntheticU/D RNAs and knockout-genotyping primers, which are not operational library adapters. Its default10MB limit skipped the32MB raw-image PDF; main identifies that file as uncropped Top7 SDS-PAGE/mRNA-gel data, but its original was not inspected. This is a positive capped preparation pass, not a full source or absence audit.

D-seq reduces D to tetrahydrouridine and selects RT-stop cDNA. It does not inherit Rho-seq's dye-derivatized substrate or recipe. WT/knockout conditions are controls, not separate protocol identities. The model covers one WT D-seq preparation; parallel RNA-seq controls omit NaBH4 and select full-length90–100nt cDNA, a separate source branch not merged here.

## Preparation

🟢 Source main155 describes two successive oligo-dT-cellulose poly(A) selections. The selected graph starts from that prepared mRNA stock; total-RNA extraction, culture/genotyping and initial8mg totalRNA stock are outside this graph. The >200nt cleanup in that paragraph applies to LC–MS analysis, not the modeled D-seq library.

🟢 Main159: fragment in10mMZnCl2,94°C1min, then precipitate. Add2µl10mg/ml NaBH4 in500mMTris pH7.5 stock to18µl RNA/water,0°C1h;500mM describes the added stock, not the final20µl reaction. Quench with4µl6N acetic acid and precipitate. D reduction and RT stopping are not assumed perfect or absolutely specific; source108 notes other modified nucleosides can also react.

🟢 CIP/PNK end processing precedes RNA size selection on8%urea-TBE PAGE. Their exact order, ATP conditions and full resulting end populations remain unassembled; two fresh serial additions and universal5′P/3′OH products are not invented. RNA is eluted overnight4°C in400µl300mMNaOAc pH5.5/1mMEDTA/100UmlRNasin and precipitated.

**Published-source discrepancy (declared on the page and in the register):** Fig1D labels RNA size selection100–120, while Methods159 specifies RNA fragments70–80nt. The model uses explicit Methods70–80nt. Whether the figure uses a different counting convention or represents another window is unresolved; no correction is asserted. Both source locations remain recorded in the model notice. Truncated cDNA50–80nt and control full-length90–100nt are distinct later selections.

🟢 Ligate a preadenylated IDT RNA3′adapter with sourceT4RNA ligase in ATP-free50mMTris7.8/10mMMgCl2/10mMDTT,22°C2.5h, then precipitate. The local end view shows source preactivation and an explicitly inferred ligation-compatible RNA3′OH class. Whole adapter body/blocking, actual complete substrate and sealed junction remain unassembled. First-ligation ligase isoform is unassigned and not borrowed from the second reaction.

🟢 RNA/RTprimer95°C5min then ice5min; add1µl10mMdNTPs,1µl0.1MDTT,1µlRNasin,3µl5×FirstStrandBuffer,1µlSSIII;50°C1h. The same annealed primer component enters RT without a second stock addition. Source RT stops are observed1nt3′ of D; the model retains stopped/full-length products and does not turn every RT stop into a specific D call or physically cleave RNA there.

🟢 Select50–80nt cDNA on8%urea-TBE PAGE; source400µl300mMNaCl/10mMTris pH8 overnight room-temperature gel elution/precipitation workup is retained as a compound physical operation. Transfer5µl actual eluate for the next reaction and retain the untransferred stock; no perfect400µl recovery or exact395µl remainder is claimed.

🟢 Mix0.8µl80µM IDT linker,1µlDMSO and5µl cDNA;75°C2min then ice2min. Add2µlRNA-ligase buffer,0.2µl0.1MATP,6.5µlPEG8000,3.6µlwater and0.5µlT4RNA ligase2,overnight22°C. The literal “5′adapter” name is preserved without automatically assigning it to the chemical cDNA5′end. Whole linker/end/junction geometry and exact ligase variant remain unassembled. MyOneSilane cleanup precedes Phusion PCR; primer bodies/cycles/index identities remain unassigned. Gel-purify, precipitate and physically pool PCR products, then sequence on HiSeq2500. Run/index cycles and whole sequencing-primer geometry remain unassembled.

## Remaining scope

The 2026-12-20 review rendered and read every published supplement: S1 Fig (borohydride and RT tests on synthetic RNA, Bioanalyzer traces), S2 and S3 Figs (score distributions, read-end tracks and uncropped gels), S1–S3 Tables (tRNA, snRNA and mRNA D-site calls) and S1 Raw images. None prints a library adapter, linker or PCR primer, and the library Methods cite no procedural source for those oligos. The scraper's only article hits remain the knockout-genotyping primers. NCBI SRA searches for GSE175549 and SAMN19337388 return no runs, so no reads could be sampled. The adapter, linker and PCR orders, PCR contacts and acquisition layout are therefore undisclosed study-specific values. The page shows the 2023 chapter intervals as labelled inferences and keeps the rest as placeholders. No missing-information claim is made.

## PCR substrate after stop-side ligation

Figure 1D depicts a linker added at the RT-stop end of truncated cDNA. The private model follows the representative strand from RT through gel selection, linker addition, and silane cleanup into PCR. The two terminal regions are symbolic. Their exact oligo orders and binding sites remain open.


## MyOne Silane cleanup before PCR

🟢 Published D-seq Methods delegate cleanup of the cDNA linker-ligation
reaction to the manufacturer’s Dynabeads MyOne Silane instructions. The
[MyOne Silane reagent guide, Rev. 001](https://tools.thermofisher.com/content/sfs/manuals/370.02D05D%20Dynabeads%20MyOne%20SILANE%20%28rev%20001%29.pdf)
identifies a silica-like magnetic surface that binds nucleic acid, with
washing and elution to recover isolated material. The model now follows
the ligated cDNA through binding, discard of unbound material, and recovery
into the PCR input. The guide’s sample-specific recipes leave the study’s
buffer composition, bead dose, cleanup recovery, and adapter and primer
orders open.


The BY4741 replicate 1 deposit identifies T4 RNA ligase I for the first
adapter ligation. Its extraction description puts borohydride treatment
before fragmentation. The article Methods give fragmentation first,
which is the order shown. The record gives adapter-trimming and UMI
processing details for the aligned tracks. RunInfo returned no matched
raw runs for the three BY4741 D-seq BioSamples checked.
[GEO sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5341468)
## Selected RT-stop junction and later adapter evidence

The published Methods support the route from the annealed primer to
truncated cDNA, its recovery and its ligation to the reported 5′ adapter.
The model carries the same cDNA parts through recovery and joins the
inferred 3′ hydroxyl to a compatible linker 5′ end. The later authors’
protocol describes a 5′-phosphorylated oWG920 linker with ten UMI
positions and a distal C3 spacer. Its oligo table prints the order
3′ to 5′. The drawing reverses the order for standard 5′ to 3′ display.
The original study uses a different RT program, so the complete 2023
order stays in a comparison panel.

The original BY4741 rep1 record identifies HiSeq 2500 and publishes
strand-specific processed tracks. The GEO sample relations and both
NCBI RunInfo and ENA sample lookup do not identify a matched primary run.
Its read layout and acquisition cycles remain open. No reads were
sampled. The depicted RT-stop library follows the fragmentation and
selection order in the 2022 paper.
[Original GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5341468) ·
[Authors’ 2023 methods chapter](https://austindraycott.com/wp-content/uploads/2023/11/Draycott_D-seq_MIE_2023.pdf)
## Cited poly(A) capture original

The 2022 source specifies two poly(A) selection rounds and delegates
their procedure to Carlile et al. 2015. That original explains the
reapplication of each first supernatant to its own RNA-bearing
oligo(dT) cellulose and how the first eluate pool is recovered and
applied to the same washed cellulose for the second selection. The
graph now follows both elutions and pools for each round, along with
the second filtrate and the recovered RNA entering D-seq
fragmentation. The shown poly(A) contact is a local representative
interval. Exact native library orders, primer contacts, and run layout
remain open. No reads were sampled.
[Cited procedure, §2.2](https://pmc.ncbi.nlm.nih.gov/articles/PMC7945874/)


## Inferred stop-side linker interval

The stop-side ligation in the published 2022 Methods matches the authors’ later oWG920 chapter for the cDNA and linker aliquots, DMSO, heating, ATP and PEG additions and overnight incubation. The chapter changes the RT program and gives NEB M0204S (T4 RNA ligase 1) for the stop-side ligation. The original describes T4 RNA ligase 2. The figure therefore uses the later constant body as an inferred interval. It leaves the original identifier position, distal block and PCR primer contacts open. The chapter prints the stop-side linker from 3′ to 5′, and the diagram shows the constant body from 5′ to 3′.

[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9129914/) · [Authors’ chapter](https://austindraycott.com/wp-content/uploads/2023/11/Draycott_D-seq_MIE_2023.pdf) · [NEB M0204](https://www.neb.com/products/m0204-t4-rna-ligase-1-ssrna-ligase)

## UMI processing in the selected D-seq deposit

The original GEO family record for BY4741 replicate 1 (GSM5341468)
describes adapter trimming, duplicate collapse and UMI trimming in that
order. The BBDuk `ftl=10` setting removes the first ten bases of the read
at that processing stage. The remaining strand-specific mapped ends
report RT stops. The sample links to BioSample SAMN19337388 and two
processed strand tracks. It leaves the original mate roles, instrument
cycles and physical UMI placement open.
[GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5341468) ·
[BBDuk parameter guide](https://bbmap.org/tools/bbduk)

## Inferred RNA-adapter and RT-primer contact

The 2022 library procedure and the authors’ 2023 chapter use a
preadenylated IDT adapter for ATP-free RNA 3′ ligation. The later
order table supplies the 20-base adapter body and one terminal
dideoxycytidine. The later oWG915 order is printed 3′ to 5′.
Reading that order from 5′ to 3′ gives a complete antiparallel
contact to the 21-base adapter, including its dideoxycytidine.
The conditional diagram preserves the bound primer in the
truncated cDNA and the representative PCR duplex. The later
chapter uses different ligation and RT conditions, so the exact
2022 stocks remain unassigned.

[Defining library Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9129914/) ·
[Authors’ 2023 chapter, Key resources and §§3.5–3.6](https://austindraycott.com/wp-content/uploads/2023/11/Draycott_D-seq_MIE_2023.pdf)

## BY4741 replicate 1 processed read evidence

GEO GSM5341468 records adapter trimming and duplicate collapse before
the first ten bases are removed as the UMI. This is a coordinate in the
processed read. The official archive lookups by GSM5341468 and BioSample
SAMN19337388 returned no run rows. The selected run, raw cycle layout
and physical UMI register therefore remain open. No reads were sampled.
[GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5341468)
