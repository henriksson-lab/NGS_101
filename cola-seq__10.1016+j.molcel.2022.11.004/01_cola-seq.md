# CoLa-seq: accepted-manuscript preparation and RNA lariat topology

Zeng et al., **Profiling lariat intermediates reveals genetic determinants of early and late co-transcriptional splicing**, [Molecular Cell, DOI10.1016/j.molcel.2022.11.004](https://doi.org/10.1016/j.molcel.2022.11.004).

## Source identity and closed investigation

🟢 The retrieved original is the **accepted author manuscript** NIHMS1854138/PMC10448999, not the definitive published body. Header, introduction line72, workflow lines90–94 and STAR Methods216–230 were inspected in its original JATS text. The definitive DOI route returned HTTP403. No complete final/accepted-version equivalence is established. The automatically retrieved2021preprint and its oligo workbook are superseded and excluded from chemistry authority.

The mandatory bundle scraper was run. The published Tables S4 and S5 have since been recovered. Their verified workbook identities and scope are recorded below.

The workflow shows the topology change from single-stranded
circular cDNA to a representative linear library duplex. The duplex
view carries through gel selection and into the sequencing aliquot.
The adapter and index positions, full amplicon, and contacts on the
circle remain unresolved. [Accepted STAR Methods, CoLa-seq library prep](https://pmc.ncbi.nlm.nih.gov/articles/PMC10448999/#S25)

## Evidence-supported preparation

🟢 K562 chromatin-associated RNA is isolated under cold conditions with EDTA and without added MgCl2 to suppress continued splicing. The fractionation reference uses50million cells, whereas the source library input is RNA from200million cells. Array multiplicity/scaling between these scopes is unassigned; the model must not invent four physical fractionation reactions or one unscaled reagent dose. The accepted JATS prints200mL NRB for the final chromatin-pellet resuspension; intended units remain unassigned without a publication-error claim.

The source retains roughly5% subcellular fractions for western/RNA QC, separates cytoplasmic and nucleoplasmic supernatants from chromatin pellets, extracts RNA using Trizol followed by phenol/chloroform/isopropanol, treats with Turbo DNase and repeats extraction. These physical fractions and actual production/QC stocks remain distinct.

For lariat enrichment, SPRI selection removes short RNA; Ribo-Zero depletes rRNA; biotinylated antisense probes from Table S4 bind abundant ncRNAs before C1-bead removal; RNA is kept from the **supernatant**. Following cleanup and Turbo DNase removal of excess probes, RppH decapping and **Terminator5′→3′ exonuclease** treatment remove susceptible linear RNA. This is not the RNase-R treatment of the separate lariat-seq validation branch. A second SPRI selection removes short material; enrichment is not perfect lariat specificity.

Approximately500ng enriched RNA enters the library route. A pre-adenylated adapter with a source-declared **six-base5′ UMI** is ligated with truncatedK227Q T4RNA ligase2 for3h at22°C. Source conditions are17.5%PEG8000,1x ligase buffer,1µM adapter and10U/µl ligase. Published Table S5 identifies the ordered phosphorylated adapter and its 3′ ddC. The accepted Methods specify the preadenylated donor used in the reaction. Excess adapter is removed by SPRI selection. The source RT primer and SuperscriptIII copy RNA for1h at50°C; ExoSAP-IT treatment is followed by EDTA/NaOH, cDNA cleanup, CircLigase circularization and15–18 cycles of Phusion PCR with Table S5 primers. Reverse PCR primers introduce sequencing indices. A6%TBE gel selects175–750bp DNA; the source reports3nM loading and HiSeq4000 paired-end100nt. Exact index assignment/acquisition, whole oligos and complete cDNA/circle/PCR products remain unassembled.

🟢 The Key Resources Table identifies ExoSAP-IT as Thermo Fisher catalogue 78250.40.UL. The vendor identifies the two activities in that stock as Exonuclease I digestion of unused single-stranded primers and shrimp alkaline phosphatase dephosphorylation of unused nucleotides. The accepted Methods apply this stock to the RT mixture to degrade excess RT primer, followed by the study’s EDTA and NaOH additions. Exact products and the phosphate fate on retained cDNA are unresolved; the vendor PCR cleanup schedule is outside this study step. [Thermo Fisher catalogue 78250.40.UL](https://www.thermofisher.com/order/catalog/product/78250.40.UL/faqs)

The accepted Methods place Zymo Oligo Clean & Concentrator cleanup after alkaline RNA hydrolysis and before CircLigase. The same-named D4060/D4061 guide describes binding first-strand cDNA to a spin-column matrix, washing and eluting it. Its post-RT appendix also describes neutralization by the binding buffer. This is a comparator for the cleanup mechanism. The accepted Key Resources Table prints “11–380” for this kit, so the exact historical configuration and study cleanup volumes remain open. [Zymo guide, DNA/RNA Clean-up and post-RT appendix](https://files.zymoresearch.com/protocols/_d4060_d4061_oligo_clean_concentrator.pdf#page=7)

## A lariat is a branched RNA

🟢 The introduction explicitly specifies a **2′–5′ phosphodiester bond** between the branch nucleotide's2′ oxygen and the intron's5′ splice-site phosphate. The ordinary3′–5′ backbone continues through the branch nucleotide into a free3′ tail. A nascent lariat tail may retain downstream exonic/intronic RNA; an excised lariat tail ends at an intron3′ splice site. These remain distinct biological classes.

The inspected source says RT stops at the2′–5′ linkage, and observed CoLa-seq read starts peak one nucleotide downstream of branch points. The source-specific copied interval therefore excludes the branch nucleotide. This readout rule is local; a generic topology helper does not predict RT behavior, enzyme resistance, splicing or folding.

[Illustrative lariat geometry](lariat_example.svg) is generated from a typed model. **Its short RNA sequence and branch coordinate are invented**, solely to demonstrate bond connectivity and the branch/tail distinction. They are not an actual K562 substrate, not a library oligo, and not a substitute for Table S5. The real preparation keeps unknown genomic lariat sequences and occupied products explicitly unassembled.

## Validation scope

The lariat constructor checks supplied RNA and branch coordinates, conserves each nucleotide once, retains distinct2′ and3′ backbone ports and rejects invalid references. Its geometry must not display a free5′ terminus at the covalently joined splice site. A narrow material-consistency claim checks declared backbone connectivity; it does not establish that splicing occurred or validate the library reaction. The protocol graph separately retains source inventories, biological fractions, aliquots and unassembled molecular transitions. A matching topology is not whole chemical validation.

## Source-qualified preparation page

The public page now uses a validated protocol graph with explicit reviewed source inventories and physical-fate typing. Its workflow is expanded by default and shows the regional adapter-ligated RNA diagram. Whole experimental molecules and source-unassigned read geometry are not supplied by defaults. The preparation remains accepted-manuscript-qualified. The invented lariat reference is not drawn or used as a real genomic input on this page.

The accepted STAR Methods and Key Resources Table identify CircLigase CL4115K.
Epicentre EPILIT222 Rev. A, §§1 and 4, supports direct intramolecular closure of
the ligatable cDNA class. Its 5′ phosphate and 3′ hydroxyl follow the enzyme
requirements. The exact study manual revision and circle junction bases remain open.
[CircLigase manual](https://biosearchtech.a.bigcontent.io/v1/static/manual_NXGENZ-002_circligase-ssdna-ligase)

## Published Tables S4–S6 retrieval, 2026-12-04

The publisher workbook for Table S5 is now available. Its identity is verified by the worksheet title, “Primer sequences used in library preparation, related to STAR methods.” The earlier dissertation-based adapter inference is superseded by the Table S5 ordering string. This does not resolve final article and accepted-manuscript equivalence for the whole method. [Published Table S5](https://ars.els-cdn.com/content/image/1-s2.0-S1097276522010668-mmc6.xlsx)

Table S5 prints the adapter order as `/5Phos/NNNNNNAGATCGGAAGAGCACACGTCTGAA/3ddC/`. The accepted STAR Methods specify the preadenylated donor actually ligated, so the model keeps the ordered phosphate and reaction App states distinct. The V3 RT primer is `/5Phos/AGATCGGAAGAGCGTCGTGTA/iSp18/TTCAGACGTGTGCTC`. The latter 15 bases pair to the adapter’s 3′ end. The iSp18 remains an internal non-nucleotide spacer, and the 5′ primer arm is unpaired in the local contact view. Extension from this contact copies the nine-base adapter prefix as `TTCCGATCT`, then copies the six-base UMI before entering the RNA insert. The inferred first-strand view carries both intervals into the representative circle.

The published V2 forward whole sequence and V2 indexed reverse family are used as the named adapter-adding PCR stock reference. The latter has a six-base sample index and a phosphorothioate bond before its terminal G. The separate V3 PCR1 pair is present in the workbook. Its stage assignment, actual V2 index members, complete circular cDNA structure and occupied PCR geometry remain open.

Table S4 was identified by its worksheet title and first depletion-oligo row. Table S6 was identified as PlaB validation primers, separate from the selected NGS route. Historical kit instructions still need follow-up. No reads were sampled. [Published Table S4](https://ars.els-cdn.com/content/image/1-s2.0-S1097276522010668-mmc5.xlsx) · [Published Table S6](https://ars.els-cdn.com/content/image/1-s2.0-S1097276522010668-mmc7.xlsx)

The accepted STAR Methods (PMC10448999, line 230) gives the order after
ExoSAP-IT treatment: quench with EDTA, add NaOH to degrade RNA, then clean
up the resulting cDNA before circularization. The schematic separates the
quench and alkaline hydrolysis. Products of RNA hydrolysis and their
individual recoveries through the cDNA cleanup remain unassigned.

### PCR product through gel recovery

The accepted STAR Methods, line 230, describe 15–18 Phusion cycles
with sequencing-adapter primers, then selection and purification of
175–750 bp DNA on a 6% TBE gel. The workflow distinguishes the selected
gel fraction from the recovered library. A representative successful
V2 amplicon carries both primer-derived arms and the six-base sample
index through recovery and loading. Table S5 supports the arm sequences.
The actual index member, amplicon interior, and the contacts on the
original circle remain open. No gel extraction chemistry is assigned.
[Accepted STAR Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10448999/) ·
[Published Table S5](https://ars.els-cdn.com/content/image/1-s2.0-S1097276522010668-mmc6.xlsx)

## Retained cDNA at circle closure

The selected DNA interval survives ExoSAP treatment and quenching in
the reaction view. The recovered single strand supplies the
representative CircLigase product. Its copied UMI remains part of that
strand, while the subsequent native PCR product extent remains open.

## 2026-12-20: Table S4 depletion oligos

🟢 The published Table S4 (Mol Cell `mmc5.xlsx`) prints 28 biotinylated
ncRNA depletion oligo orders (25 distinct sequences; targets U1–U5, U3,
snoRNAs, scaRNA2, RMRP, 7SK, 28S/45S/5.8S rRNA), each with `/3BioTEG/`.
They are now the state of the depletion-probe input. The Methods give
82.5 pmol total oligo per µg RNA in 2X SSC/5 mM EDTA with a 75 °C → 22 °C
annealing ramp; these and the ligation settings (17.5% PEG-8000, 1X T4 RNA
ligase buffer, 1 µM adapter, 10 U/µL T4 Rnl2 truncated K227Q, 22 °C 3 h) are
condition inputs. Total reaction volumes are not stated by the Methods.

