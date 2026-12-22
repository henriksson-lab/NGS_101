# easyCLIP: published workflow and source boundaries

Porter, Miao, Yang et al. (2021), **easyCLIP analysis of RNA-protein interactions incorporating absolute quantification**, Nature Communications12,1569. [Defining article](https://doi.org/10.1038/s41467-021-21623-4).

The positive preparation boundary is on-bead ligation of two fluorescent adapter classes, followed by membrane isolation and capture through the adapter's poly(A) tract before RT/direct PCR. This is a physical library-preparation change, not only crosslink-rate quantification. The poly(A) capture tract belongs to the adapter; this does not restrict targets to naturally polyadenylated RNA.

Three originals inspected: published main PMC7946914 Results78–104 and Methods229–231; published supplementary workbook MOESM3/SupplementaryData1 sheetsLysisToRT,RTtolibraries,L5linkers and selectedOtheroligos rows1–68/109–139/168–192; supplementaryMethods/MOESM1 selected method/read-processing source413–434. Primer scraper run during acquisition:214candidate hits in the then-available bundle; final rerun returned231candidate hits/5files with two large files skipped; those large files and their relevance remain unreviewed, not declared irrelevant or sequence-free. Other workbooks, cloning/standard sheets and figures remain unreviewed. Workbook shared-string XML also checked for selected complete precursor/primer values; no source value was manufactured in a text twin. The 2026-12-21 follow-up added the directly cited Protocol Exchange v1 and the article's L5-labelling Methods (below).

🟢 Main supports two ordering branches: kinase/5′ligation/L5pooling/phosphatase/3′ligation, or phosphatase/3′ligation/L3pooling/kinase/5′ligation. The selected private graph follows the workbook's detailed3′-first path. Main says preparations are typically combined before a single gel lane. Pool membership and any earlier barcode-specific pooling are unassigned; no exact specimen identity is invented.

🟢 Workbook: UV0.3J/cm² on ice; lysis/sonication/clarified supernatant; antibody-bead purification/washes; RNaseONE30°C3–10min; coldstringency/NT2wash; ATP-freePNK3′reaction37°C30min, magnetically remove reaction without an intervening wash;3′ligation16°C2h-to-overnight; wash;5′PNK/ATP37°C15min;wash;5′ligation16°C2h;wash. Main has distinct sonication and RNase/time settings, kept separate rather than silently assembled into this workbook case. Actual RNase daughters remain until physical separation.

🟢 Selected postligation pool: LDS75°C15min; NuPAGE180V30–50min;nitrocellulose400mA27min;image and cut the minimal region and higher;375µlPKbuffer+25µlProteinaseK50–55°C45min. Transfer extract to20µloligo(dT)beads/600µlBIB4°C20min, thenBIB/NT2/PBSwashes. Main room-temperature capture orKCl/SDS-removal alternatives are unselected. Fluorescence imaging is a measurement, not consumption of the whole library. Optional10percentWestern/dot-blot aliquots are not selected in this graph.

🟢 Workbook heat-elution adds12.4µlwater and3µl1µMRTprimer,95°C3min, then transfers13.3µlsupernatant and adds6.7µlRTmixture. Beads/untransferred liquid remain a separate unresolved fraction. RT feeds PCR directly. The workbook prepares8reactions of master mix but distributes7tubes, each47µlmix plus≤3.3µlRTproduct. These are upper bounds, not seven maximal transfers from20µlRT. RT remainder and unused reagent stock stay unresolved. PCR usesPrimeSTARMax/SYBR,12–18cycles with exponential-phase stopping; optional9+5–8cycling andPhusion substitution are not selected. NucleoSpinGel/PCRcleanup uses85percentethanol instead of kitwash. Whether the seven reactions are pooled before or after cleanup is not assigned: the graph uses an explicit unassembled aggregation/workup boundary, rather than seven invented separate purifications. Source IlluminaHiSeq mention does not assign a particular read length/run.

Selected stock inventories,5′→3′, remain distinct from complete dye-conjugated operational substrates:

- L5Hybrid3 precursor: `/5AzideN/CTTGTGTGTGTGAAGCGAAGGGTATTAGGCrNrNrNrNrNrNrN`.
- L3_12 precursor: `CTGAGATCGGAAGAGCGGTTCAGAAAAAAAAAAAA/iAzideN/AAAAAAAAAAAA/3Bio/-3′`.
- RT/P3.tall.V4: `GGCATTCCTGCTGAACCGCTCTTCCGATCT`.
- P3solexa: `CAAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCT`.
- P6solexa: `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCCTTGTGTGTGAAGCGAAGGGTA`.

The model imports canonical P5/PE PCR Primer 2.0/Read 2 substrings. The L5 barcode, the seven random positions and the L3 barcode carry structured identifier meanings through RT and PCR. PCR copies do not inherit the biotin or either fluorophore.

Published alternatives and unresolved discrepancies:

- WorkbookL5linkers literally have seven`rN`units, andOtheroligos explicitly says “random rN L5 (7 nt)”. SupplementaryMethods read-processing text425 describes a “random hexamer UMI”. The model retains the seven-position precursor inventory, with no claim that it establishes the six-base computational handling or exact final read window.
- WorkbookparagraphRT specifies53°C40min/55°C10min/80°C10min, but its adjacentSSIVRTProgram table specifies53°C50min/55°C10min/80°C5min. The selected graph follows the paragraph; main supports40min53°C with or without10min55°C and does not resolve the workbook heat-inactivation difference.
- The selected L5 precursor handle is `CTTGTGTGTGTGAAGCGAAGGGTA`, while P6/RT-standard inventory uses `CTTGTGTGTGAAGCGAAGGGTA`. The original workbook strings preserve thisTG difference. Which source stock revision was paired is unassigned; the model does not silently delete bases or force perfect PCR annealing. This is an unresolved inventory relationship, not a proved universal publication error.

The schematic page follows the workbook route with these values, sources and uncertainties shown on the page (published discrepancies in the introduction and the RT-schedule note beside the PCR contact). irCLIP's prior adapter is explicitly listed in the workbook, but this does not authorize importing its full recipe.

## 2026-12-21 review: Protocol Exchange, adapter ends and readout

🟢 The directly cited Protocol Exchange v1 (DOI 10.21203/rs.3.pex-1333/v1, posted 25 March 2021) now resolves to a protocols.io import (Version 1, integer ID 122513) that attaches the original Protocol Exchange PDF. Both were fetched with a `protocolsio:` row in `catalogue/extra_sources.tsv` and read in full. Library steps 1–43 and the buffer recipes match the workbook route; the document adds the PCR program (98 °C 10 s, then 98 °C 5 s / 65 °C 5 s / 72 °C 45 s) but no adapter sequence, end group or read layout. Its written RT schedule (53 °C 40 min, 55 °C 10 min, 80 °C 10 min) agrees with the workbook paragraph, not the workbook table.

🟢 Article Methods, "L5 linker labelling": the IDT azide DNA–RNA L5 linkers are clicked to IRDye 680RD DBCO (2 h, 37 °C) with Zymo clean-up before and after. The L5 rows print no 3′ modification, so the L5 3′-terminal rN hydroxyl is the ligating end onto the 5′-phosphorylated RNA (🟡 modelled as a known single-strand end). Fig. 1b shows the 3′ adapter carrying IR800-CW.

🔴 No reviewed source prints the L3 5′ end group or how its internal azide was labelled. The workbook 3′ ligation mix contains no ATP, which suggests a pre-activated adapter as in irCLIP, but this is not stated; the L3 ligation keeps an explicit unavailable end geometry.

🟢 Workbook "Other oligos": the Read 1 primer is P6seq `CACTCTTTCCCCTTGTGTGTGAAGCGAAGGGTA`; the PE Read 2 Sequencing Primer `CGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCT` is listed beside it, and each L3 adapter row gives its barcode "as it appears in read 2 reads" (CAG for L3_12_CTG). The P3/P6 primer-dimer note (120 nt; 136 nt with 9 barcode and 7 random positions) fixes the library architecture: P6solexa – L5 barcode – seven random positions – RNA – L3 barcode – L3 arm – P3solexa complement.

🟡 The cDNA and amplified library are inferred from these printed sequences. Read 1 reads the L5 barcode, the seven random positions and the RNA 5′ end; Read 2 reads the L3 barcode and the RNA 3′ end. Cycle numbers and the pooling of the seven PCR tubes are not stated.

Published discrepancies declared on the page and in `catalogue/published_discrepancies.md`: seven rN in the L5 linkers versus the "random hexamer UMI" of the read processing; the written versus tabulated RT schedule; the five-TG-repeat L5 handle versus the four-repeat P6 handle.

## Local PCR contacts

The published workbook gives a P6solexa 3′ suffix compatible with the copied L5 precursor, even though the full workbook handles differ. The model pairs that suffix to the inferred cDNA complement. P3solexa ends in the printed RT primer sequence and can bind a descendant carrying its complement. The diagrams show these conditional contacts and leave the full P6 register and amplicon open.

## Local RT priming contact

Published Supplementary Data 1 gives P3.tall.V4 and the L3_12_CTG
precursor. The reference checks the primer's 20-base 3′ contact on the
printed L3 interval. The private model retains the source RT primer as
the first-strand cDNA's 5′ region and carries it into the allocated PCR
aliquots. The contact is conditional on the corresponding sequence in the
operational L3 reagent. The exact final fluorescent reagent, template
occupancy and extent of copying remain open.

🟢 Supplementary Data 1 directs purification using a NucleoSpin column with freshly prepared 85% ethanol replacing the kit wash. The private schematic follows conditional Rev. 04 membrane capture and elution and retains that exact local wash exception. Tube pooling, revision, and exact eluate volume remain unresolved.

The workbook separates one eight-reaction master mix from the seven distributed PCR tubes. The schematic now follows the paired primer stock, PrimeSTAR Max, dye and water into that mix, then connects each distributed portion to its independent RT aliquot. The undistributed mix remains outside amplification.

## Sequencing evidence for endogenous hnRNP C

The published Data Availability section cites GSE131210. The SRX5830803 experiment package identifies GSM3767640 as endogenous hnRNP C immunopurified from unmodified HEK293T cells and assigns SRR9054559 to a paired HiSeq 2500 run. Both mate lengths vary. The record leaves exact cycles, primer sites and the relationship between this run and the example workbook PCR tubes open. In the published supplementary analysis, inline L5 and L3 barcodes separate samples, and the L5 hexamer removes PCR duplicates. The workbook L5 precursor has seven random RNA bases. The study record leaves their exact correspondence to the analyzed hexamer unresolved. [SRR9054559 record](https://www.ncbi.nlm.nih.gov/sra/SRR9054559) · [Supplementary information, read processing](https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41467-021-21623-4/MediaObjects/41467_2021_21623_MOESM1_ESM.pdf)
