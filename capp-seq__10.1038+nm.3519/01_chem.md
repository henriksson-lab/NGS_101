# CAPP-Seq: source-qualified bounded chemistry notes

[Defining DOI](https://doi.org/10.1038/nm.3519).

Newman et al. (2014), **An ultrasensitive method for quantitating circulating tumor DNA with broad patient coverage**, Nature Medicine. Version-qualified PMC4016134 author manuscript Methods128–146 establishes the selected operational outline; the final main article has not been compared. Published publisher SI is authoritative for its inspected optimizationA3 section (MOESM16,text1707–1735). The associated SI A3/A4 was also read before this publisher original was acquired; those historical observations are not merged into an assumed complete recipe equivalence.

Positive wet-preparation boundary beyond changing cancer targets: low-input plasmaDNA library conversion is deliberately optimized using16h/16°C ligation,100fold adapter excess,with-bead processing and a single0.8xPEGsize selection before capture. Optimization alternatives are experiments, not additional protocol entries. The selected original2014case is not later iDES-CAPP-Seq and has no molecule-UMI assignment.

Sources inspected within three originals: associated main Methods cellfreeDNApurification/libraryconstruction/hybridselection; associated SI A3/A4selectedoptimization paragraphs and scraper-selected diagnostic oligo lines; final published SI A3text1707–1735. Mandatory scraper candidates were followed to originals. Other figures, selector/data tables and exact historical kit manuals remain unreviewed. Published supplementary A3 corroborates selected16h16°C50ul/with-bead/100fold optimization, but this does not prove every AM/published detail identical.

🟢 Source patient plasma7–32ngDNA enters without further fragmentation. Tumor/germline/cellline69–1000ngDNA is a distinct route sheared withCovarisS2 to200bp; it is not silently applied to plasma. Plasma isolation1–5ml usesQIAampCirculatingNucleicAcidKit;81bpampliconqPCR measures DNA separately. The selected graph begins with extracted plasmaDNA and leaves upstream quantitative assays/extraction at their source boundary.

🟢 KAPA LibraryPreparationKit is adapted to with-bead enzymatic/cleanup steps withAMPureXP. Source indexedIlluminaTruSeqadapter ligation16h16°C/100foldmolar excess, then40ulPEGbuffer0.8xsingle-step selection. Amplification uses500nMbackbone primers and4–9cycles dependinginputDNA; exact sample/cycle assignment unselected. NanoDrop purity,KAPAqPCR concentration andBioanalyzerDNA1000 length assays consume separate analytical material.

🟢 Source9–12indexed libraries are pooled for one SeqCapEZChoice customselector hybrid selection. Capture probe design useshg19/Build37/NimbleDesignv1.2.R1 withMaximumCloseMatches1, but a target design is not a molecule constructor. The historical kit workup and exact probe chemistry remain opaque. Retained captured DNA is split into source4–6separate50ulPCRreactions using1xKAPAHiFiHotStartReadyMix and2uMbackbone primers for12–14cycles. Reactions physically pool before QIAquickPCRpurification. HiSeq2000 PE100 performs acquisition. Read filtering/deduplication are computational decisions, not physical loss during chemistry.

Diagnostic source SI primers include HCC78 `AGACGGGAGAAAATAGCACC`/`ACCAAGGGTTGCAGAAATCC` and NCIH3122 `GAGATGGAGTTTCACTCTTGTTGC`/`GAACCTTTCCATCATACTTAGAAATAC` (associatedSItext1731). These validate fusion controls, not universal library primers. Their existence does not establish complete selector/adapter geometry. No oligo has been asserted absent because the main scraper mostly found diagnostic sequences.

Documented component adaptation: the source main directly cites Fisher2011 DOI10.1186/gb-2011-12-1-r1 for with-bead library preparation. Fisher Figure 2 and the with-bead narrative have been reviewed. The exact historical KAPA, TruSeq and SeqCap manuals remain open. Full final main comparison, source-specific molecular ends/read plan, exact index identity, branch/cycle/pool assignment and complete kit reaction sequence remain open. The default graph illustrates the documented four-reaction end of the4–6range; it is not an assignment to a particular profiled sample. Private incomplete graph only; no accepted absence or full validation claim.

🟡 Both library PCRs now reference representative fragments in their actual
input preparations. The pre-capture view follows the ligated material
through PEG selection. The post-capture view follows multiplex pooling,
hybrid selection, and recovery into each independent PCR allocation. The
adapter regions are symbolic and the historical ligating ends, index
sequences, and occupied PCR sites remain open.

The private plasma-DNA route now shows blunt end repair and 3′ dA tailing as guide-qualified stages before ligation. CAPP-Seq cites Fisher for the with-bead adaptation. Fisher's Fig. 2 shows the two reactions and their cleanup cycles with retained beads. The model carries the opposing dA ends into a conditional ligation view with the compatible TruSeq dT end. Exact KAPA formulation, study adaptor orders and sealed junctions remain open. [Cited Fisher et al., Figure 2 and with-bead method](https://link.springer.com/article/10.1186/gb-2011-12-1-r1)

🟢 The original hybrid-selection workflow pools post-capture PCR products, recovers the multiplexed library by QIAquick purification, then sequences paired 100-base reads on HiSeq 2000. Physical primer and index-read geometry remain unresolved.

### Conditional backbone contacts after capture

The period Roche TruSeq/SeqCap EZ technical note gives the shared library
arms and its two amplification oligos, TS-PCR 1 and 2. In the inferred
completed duplex, both primers face into the captured fragment. The model
checks those contacts on the retained reference duplex supplied to each
parallel post-capture reaction. The native first-copy contacts on the
ligated adapters and the identity of the specific index stock remain open.
The study uses its own KAPA amplification reaction. [Roche technical note,
pp. 3–4 and post-capture LM-PCR section](https://www.seqanswers.com/filedata/fetch?id=303798#page=8)


## Published Online Methods comparison

The publisher-typeset advance online article gives the same major
plasma-DNA library stages as the associated manuscript, including indexed
TruSeq adapter ligation, the named Illumina backbone oligonucleotides,
parallel post-capture amplification, pooled QIAquick recovery and paired
100-base HiSeq 2000 acquisition. The source cites SRP040228 for the
study. A matched native plasma run and the exact historical reagent
orders remain open. [Published Online Methods](https://resource-jxq.jereh-network.com/11585/14122509523986_0.pdf#page=8)
