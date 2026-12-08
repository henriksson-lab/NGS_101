# RAP-RNA

Engreitz et al. (2014), *RNA-RNA Interactions Enable Specific Targeting of Noncoding RNAs to Nascent Pre-mRNAs and Chromatin Sites*. [Defining article](https://doi.org/10.1016/j.cell.2014.08.018)

## Selected native mouse U1 AMT preparation

The published Extended Experimental Procedures specify three
low-stringency washes followed by three high-stringency washes for
the AMT capture. RNase H then releases the captured RNA, which is
recovered on silane-coated beads. The reported RNA library route
prepares ends and starts with a 3′ adapter before reverse transcription.
Figure 1A explicitly retains the AMT crosslinks during reverse
transcription. Table S4 gives three separately ordered, 50-base
5′-biotinylated U1 probes. The probe inventory shows their complete
orders. The published Methods report nuclear enrichment before
TRIzol isolation. The exact enrichment conditions remain open.
[Published article, Figure 1A and Experimental Procedures](https://guttmanlab.caltech.edu/wp-content/uploads/2021/08/1-s2.0-S0092867414010502-main_Engreitz.pdf)
[Published Extended Experimental Procedures, pp. S1–S2](https://authors.library.caltech.edu/records/mkv0b-w5q77/files/mmc6.pdf?download=1)

GSM1348348 identifies the native U1 AMT sample. Its paired HiSeq 2500
run SRR1193456 contains 832,883,572 deposited bases across 13,433,606
spots, exactly 62 bases per spot in aggregate. The first 2,048 complete
FASTQ records from each ENA mate file contain 31 bases per mate, with
matching spot identifiers. The check used compressed bytes 0–1,048,575
of each file. The sampled record lengths leave original instrument
cycles open. The study uses the mapped 5′ end of Read 2 as the cDNA stop landmark.
Table S5 from the 2014 study supplies long-probe generation orders.
The selected short U1 route uses the directly ordered probes in Table S4.
[GEO GSM1348348](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1348348)
[ENA SRR1193456](https://www.ebi.ac.uk/ena/browser/view/SRR1193456)
[CaltechAUTHORS supplemental files](https://authors.library.caltech.edu/records/mkv0b-w5q77)

The cited 2013 procedure supplies the RiL-19 RNA adapter, the AR17
primer and AffinityScript for RT, and the 3Tr3 DNA adapter for the
stopped cDNA. AR17 has a 16-base exact contact on the RiL-19 body.
Its 5′ A remains unpaired next to the ddC. The inferred PCR product
follows the indexed primer on 3Tr3 and the universal primer on the
resulting daughter. The canonical Illumina Read 1 and Read 2 primers
pair in full on this modeled product. The selected native route
uses the local 2014 DNase/exonuclease workup for residual DNA probes.
The separate 2013 removal of biotinylated RNA probe hybrids belongs
to the earlier Xist preparation. The study index member and native
primer occupancy remain unassigned.
[2013 Supplementary Methods, p. 7](https://authors.library.caltech.edu/records/amcs7-wre05/files/Engreitz.SM.pdf?download=1)
[2013 Supplemental Table S5](https://authors.library.caltech.edu/records/amcs7-wre05/files/1237973s5.xlsx?download=1)

## Earlier source audits

🟢 Associated accepted manuscript PMC4177037 Methods137–163, overview69–91 and Fig1 caption403 read. Its manifest identifies the retrieved original as an author manuscript, not the final published original; complete final-version equivalence is unverified. Named Supplemental Experimental Procedures DOCX and tables are PMC-gated in the standard route. Mandatory scraper found zero exact oligos in retrieved text; this is not evidence of absence.

🟢 The source distinguishes AMT direct RNA–RNA crosslinks from FA and FA–DSG protein-mediated complexes. Biotin belongs to antisense DNA probes, not automatically to captured RNA. The AMT branch retains crosslinks during RT and captures RT termination with a cDNA3′ adapter; a cDNA stop does not physically truncate the RNA template. The FA branches release material with RNase H and remove protein before RNA/DNA sequencing; the AMT branch has a distinct prior TRIzol/DNA-digestion order. Full selected source scope and local incomplete graph follow without importing a RAP/CLIP family recipe.

## Selected source operations and branches

🟢 AMT: source0.5mg/ml AMT or PBS-minus-AMT control, long-wave UV7min; nuclear enrichment; TRIzol nucleic-acid recovery; RNA fragmentation to median100nt; residual-DNA digestion; source2µg resulting purified RNA/15pmol probe. Exact post-DNase recovery and AMT denaturing capture/wash/release chemistry are in gated detailed procedures and remain opaque. The no-AMT UV control does not assert absence of all photochemistry, only that AMT was not introduced.

🟢 FA:2%formaldehyde and stronger sonication produce approximately150nt fragments. FA–DSG:2mMDSG then3%formaldehyde, lighter sonication and DNaseI preserve larger RNA complexes. Source5million cells/50pmol ssDNA probe,37°C2h denaturing capture and six45°C washes precede RNaseH release, ProteinaseK and nucleic-acid isolation. Those FA release steps are not silently applied to AMT. The RNA versus DNA readout choice is explicit; this local method models RNA co-purification and does not fabricate a RAP-DNA library.

🟢 Short-RNA capture uses three to four purchased50nt5′biotin DNA probes; long-RNA probes have120nt target complementarity and are generated by specific amplification, IVT and RT with a5′biotin DNA primer. These are alternate probe-production branches. Exact probe pools/target assignments and printed sequences remain unreviewed behind source tables. Biotin remains a probe property. Bound RNA/probe/bead complexes and physically separate flowthrough are distinguished without claiming perfect specificity or knowing the final disposition of every fraction.

🟢 Fig1 caption states that RT proceeds without reversal of AMT crosslinks; cDNA terminates at or near a crosslink, and a second adapter is ligated to cDNA3′ for sequencing recovery. The original RNA is not physically shortened by this event. Source library completion is carried through an opaque final interface to paired-read acquisition, reported at10–50million read pairs. The unavailable full procedures do not justify assigning a modern kit, exact primer, RT enzyme, PCR recipe, instrument or run cycles.

🟡 `CrosslinkedRNA.selected_rt_copy()` tests a caller-chosen copied extent and retains the original RNA as an independent component. Its synthetic strings do not represent published target sequences or predict crosslink occupancy, RT kinetics or a fixed stop offset. Its incomplete Scene is a selected relation, not an assembled study library. The default graph is AMT; FA/FA–DSG, no-AMT and noncrosslinked controls remain branches of one method.

## Scope and deferred originals

One associated manuscript original was chemistry-read within the cap. Complete final-published applicability remains unverified. Actual named Supplemental Experimental Procedures DOCX, sequence tables and other SI links are recorded as gated originals in the review; no absent-oligo conclusion is made. The first pass deferred the authors’ cited RAP protocol and the Engreitz 2013 precursor. The follow-up below checked §§3.1–3.2 of the authors’ guide for long-probe precursor geometry. Other operations in the guide and the 2013 precursor remain open. Source guard can only evaluate represented exact molecules; these full probe/library polymers remain unassembled. No private schematic, finished-page marker or two-reader missing-information conclusion.

## Bounded unlinked-page adjudication (2026-10-30, batch24)

The graph now treats AMT/PBS, DSG, formaldehyde and TRIzol as physical molecular contributions, with operating environments separately declared. The source 2 µg purified RNA is allocated before capture; any untransferred stock has an unresolved amount and fate. This does not assert a known initial stock volume or recover a gated cleanup recipe. Source 15 pmol capture probes remain an unassembled pool. Positive RT and probe-PCR component classes come from aggregate actual supplies: the decomposition is bookkeeping, not evidence of one premixed stock, exact identities, quantities or an addition schedule. Original RNA and reaction companions remain present until physical workup.

The required `pending` source item is unchanged and uncovered: associated-manuscript applicability to the final publication, full procedures/probe tables, author protocol/predecessor and full library/read assembly remain unresolved. No public page or missing-information claim follows from these contributor corrections.

## Long-probe PCR precursor

🟢 The published *Probe Design and Generation* section confirms the study’s 120-nt target-complementary probe interval. The authors’ [141018 RAP protocol](https://guttmanlab.caltech.edu/wp-content/uploads/2021/07/RAPDNARNA.pdf), §§3.1–3.2, places a 20-base tag at either end of the ordered single-stranded oligo. The PCR input shows that arrangement for one antisense probe member, with the study-specific tags still unresolved. The guide distinguishes enrichment PCR from the later round that adds a T7 promoter. That later round and the library PCR remain outside this repair.
## Second adapter on the AMT cDNA

Figure 1A in the associated manuscript places second-adapter ligation
at the 3′ end of the cDNA after reverse transcription. The authors'
141018 RAP guide, §§8.1.1 and 8.1.4–8.1.6, identifies this adapter as
`/5Phos/AGATCGGAAGAGCACACGTCTG/3ddC/`. The guide puts excess-primer
digestion, probe removal and RNA hydrolysis before that ligation.
The model shows the guide-scoped workup and a selected junction
between the cDNA 3′ hydroxyl and the adapter 5′ phosphate. The terminal
ddC remains part of the ligated product. Study-specific recovery,
the RNA-first adapter and primer assignments, and the complete library
and run geometry remain open.
[Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC4177037/)
[Authors' RAP guide, pp. 29–31](https://guttmanlab.caltech.edu/wp-content/uploads/2021/07/RAPDNARNA.pdf)

### Guide-scoped AMT library finishing

The 141018 guide §§8.1.1 and 8.1.7 prints both PCR primers and describes
post-ligation recovery, PCR and two post-PCR bead cleanups. The 3′ arm of
the guide's example barcoded primer pairs to the disclosed 3Tr3 body on the
ligated cDNA. The schematic uses that local footprint and carries the
amplified cDNA through the reported recoveries. Exact native primer
occupancy, index member and full copied library remain open.
[Authors' guide, pp. 29 and 31–32](https://guttmanlab.caltech.edu/wp-content/uploads/2021/07/RAPDNARNA.pdf)

The 2014 article's “Analysis of 5′ Splice Sites” section uses the mapped
5′ base of the second mate to compare AMT-associated cDNA termination
with splice sites. [2014 published article mirror](https://guttmanlab.caltech.edu/wp-content/uploads/2021/08/1-s2.0-S0092867414010502-main_Engreitz.pdf)
