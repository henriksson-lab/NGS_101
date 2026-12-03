# NSUN2 m5C miCLIP — source-qualified partial preparation

[Defining publication](https://doi.org/10.1016/j.celrep.2013.06.029). Catalytic-mutant methylation-iCLIP differs from antibody m6A miCLIP and metabolic Aza-IP.

Sources read: published PMC3730056 main86–90/134/158; consolidated article/Supplemental Information mmc9 extendedmethods595–611 and actualFigS1p11; directly cited König2010 published Springer supplement2098–2121. Consolidated mmc9 repeats the main body, not independent confirmation; its supplemental appendix counts separately. Mandatory source-bundle and predecessor-supplement scrapers were run. No data workbook was opened or analytical qPCR primer assigned to the library.

🟢 Myc-NSUN2 C271A expression in HEK293/Lipofectamine2000/24h precedes lysis. Cys321 connects to the cytosine pyrimidine ring; C271A impairs release, without UV. Alanine271 is not the attacking residue. Exact linkage atom, methylation occupancy, cofactors and whole molecules remain unassembled.

🟢 Lyse50mMTris7.4/100mMNaCl/1%NP40/.1%SDS/.5%deoxycholate; highDNase/lowRNaseI (FigS1best1:1000). Clear13,000rpm15min4°C; retain supernatant for ProteinG/anti-Myc9E10 capture/stringent wash. T4PNK3′processing precedes preadenylated-linker/RNA-ligase joining; separate T4PNK/32P-ATP5′labeling precedes gel/nitrocellulose selection of higher-MW signal. ProteinaseK/3.5Murea recovery retains a residual peptide/RNA class, with exact remnant unresolved.

🟢 RT oligos contain inverse adapter arms, BamHI-compatible region and {{= chem.UMI_LENGTH }} random nucleotides in the5′barcode region for tracing individual cDNAs. UMI meaning is structured; whole primer and library positions are unassembled. TBE-urea selection, CircLigaseII, BamHI-region oligo annealing, BamHI cutting and25cyclePCR follow;35cycles is another condition. H/M/L selected-bin identity, GA2 read cycles, whole primers, indices, junctions and landing remain unresolved. Radioactive phosphate state is separate from the unresolved RT-stop/reporting offset.

🟡 The2010 supplement specifies three random bases plus two experiment-identifier bases. These are different versions. Follow2013five-random without calling this a publication error or importing a whole2010 primer. The scoped iCLIP lineage supports method development/delegated processing, not exact recipe/sequence inheritance.

This is a private incomplete graph, not a finished schematic/full source or absence audit. TruSeq profiling, bisulfite validation, empty-vector and high-RNase controls remain separate. Sugimoto2012, actual study oligo provenance and historical reagents are ordinary unread targets, not invented unavailable disclosure documents. No accepted missing-information claim.

## Local cDNA circle opening

🟡 The defining miCLIP Methods and the deposited HEK293 replicate both describe annealing a cut oligo across a BamHI site in circular cDNA. The private preview shows the local recognition duplex and the two cDNA termini derived from the enzyme's cut positions. The remaining cut oligo and the inverse adapter-arm sequences are still open. The older iCLIP primer body remains outside the 2013 model. [Defining article](https://pmc.ncbi.nlm.nih.gov/articles/PMC3730056/), [BamHI site](https://www.neb.com/en-au/products/r0136-bamhi)

The defining Methods and supplemental Methods report 3.5 M urea for RNA recovery. The depositor's GSM1084150 record gives 7 M and also lists TruSeq mRNA library preparation alongside the custom circularization and BamHI workflow. The model uses the defining miCLIP Methods for urea recovery and library assembly. The reason for the differing urea concentration and applicability of the GEO TruSeq field remain unresolved. The 25- and 35-cycle branches are separate in the study, and exact deposited read masks and indexed primers remain open. [Author-deposited HEK293 sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1084150)
