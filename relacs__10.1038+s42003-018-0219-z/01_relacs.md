# RELACS — source-qualified private preparation

## Selected H3K27ac library and loading scope

The readout shows the inferred Bar1 duplex with a nuclear-origin
barcode at each insert end. The i7 interval identifies the ChIP or
input library separately. The displayed route follows the recovered
barcoded chromatin through USER opening, amplification, and separation
of the library strands for loading. The full preparation and contact
comparisons remain available in closed sections.

The publication reports paired 75-base sequencing on HiSeq 3000.
The matched HepG2 H3K27ac deposit GSM3019929 instead names HiSeq 2000.
Illumina's January 2019 HiSeq 2000-compatible guide explicitly excludes
the HiSeq 3000 flow cell. A searchable mirror that mentions November
2016 revision v03 displays that revision in the history of the v06
guide. The period v03 original and the study's applicable guideline
remain unassigned. No reads were sampled.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6281648/)
[Matched HepG2 sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3019929)
[Illumina v06 revision history, p. 15](https://assets.illumina.com/content/dam/illumina-support/documents/documentation/system_documentation/hiseqkits/hiseq-ga-denaturing-diluting-libraries-reference-guide-15050107-06.pdf#page=15)

## Earlier source audits

[Definingpublication](https://doi.org/10.1038/s42003-018-0219-z). Two closed published originals: mainPMC6281648Methods145–201 and SI1actualFig1p1–2/Table2p22/Fig11p18. Mandatoryscraper`/tmp/ngs40-relacs-scraper.log`; originalTable2render independentlyinspected. No detailedProtocolExchange2018recipe or latervendor/predecessororiginal inherited.

🟢 Fixed nuclei are extracted by NEXSON sonication in1mllysisbuffer with proteaseinhibitor. Source includes specimen-dependent sonication times; selectedHepG2branch60–120s/75W/2%duty/200cyclesburst. An actualsmall aliquot is taken to estimate DNA/cellnumber after de-crosslink/columncleanup; it is separate from production. Approximately500,000nuclei are pelleted1000g5min, swell50µl.5%SDS10minRT, quench25µl10%Triton+145µlwater, then25µlCutSmart+2.5µl100×proteaseinhibitor. DigestCviKI-1, source5Uper100,000nuclei/16h20°C800rpm. The alternative20Urange statement is retained as a separate source scope, not forced into the selected500,000nuclei calculation.

🟢 Pellet/wash200µl10mMTris8/.25%Triton/.1mgmlBSA; BSA is a molecular carrier. Set aside10–20µlnuclei for actualdigestionQC, then pellet production and resuspend25µlper100–100,000nuclei. QC: to100µlChIPelutionbuffer,4µl5MNaCl/2µl10mgmlRNaseA/2µl20mgmlPK,37°C30min/65°C≥2h, column/Qubit/capillaryelectrophoresis. Known QC supplies are not additional production additions.

🟢 Per25µlnuclei add1.5µlend-prepenzymemix/3.5µlbuffer fromNEBNextUltraII,20°C30min/65°C5min; sourceCviKI-1RG|CYbluntcuts becomeA-tailed. Add1.2µlhairpinbarcode,15µlligationmaster/.5µlenhancer,30°C15min/20°C15min. Actualpreparedstocks contribute enzyme/nucleotide/bufferclasses without fresh duplicate additions or guessed kit bodies.

🟢 Published main145 literally specifies **100mMhairpinstock and15mMannealing concentration**. Retain these values; do not normalize toµM or call a source error. Anneal in10mMTris8/50mMNaCl/1mMEDTA95°C2min/slowcoolRT. Table2 has20basebarcodehairpins and15optionalUMIvariants. Baseline nuclear barcode identifies the initialcellpopulation, not individualnuclei or UMI molecules. ChIP/PCRsampleindex is a separate identifier. UMIvariant experiments inFig11 remain separate from the selected nonUMIbaseline.

🟢 Each sourcehairpin is one5′phosphorylated DNA oligo containing a physical internaldeoxyU and a phosphorothioate bond immediately before the terminal3′T. The8ntbarcode is present at the duplexstem end with a complementary copy. The terminalT is a nucleotide and thePSmark adds no nucleotide. Computed localfold verifies the pairedstem; sourceSI1Fig1 supports the narrow3′T/3′A compatibleligationclass. Fulloccupiedchromatin/junctionproducts and librarystrands remain unassembled. USER opens thedUloop after ChIP; no sourcehairpinPS/dU modification is automatically assigned to newly synthesized PCRcopies.

🟢 Add4.7µl3MNaClperwell to inhibitligase. Pool actualseparatelybarcodednuclei and pellet5000g10min20°C. Remove supernatant **and re-centrifuge it11000g5min20°C to rescue anotherpellet**. Combine the two physicalpellets; resuspend shearingbuffer≈130µlper≤500,000nuclei. Releasechromatin byCovarisE220105W/2%duty/200cyclesburst5min; no loss of the rescuedpellet or automatic return of finalsupernatant.

🟢 DiluteRELACSchromatin1:2iniC1/proteaseinhibitor; allocate200µlChIPaliquots and retain otherstock. SelectedhistoneH3K27acbranch uses source1–2µgantibody accordingcellcount, not theCTCF/p300salt-adjusted alternatives. Incubate10h4°C, addproteinAbeads3h4°C; four5min iDealwashbuffers. Recovereluates manually;RNaseA/de-crosslink/proteolysis37°C30min/65°C4h, MinElute20µl. Select18µlDNA forlibrary; nominal2µlstockremainsseparate.

🟢 Add25µlNEBNextUltraIIPCRmaster/3µlUSER/2µl10µMuniversalprimer/2µl10µMindexedprimer;37°C15minUSERthen98°C30s;12cycles98°C10s/65°C75s;65°C5min. PCRmaster is one actualstock withcopresent enzyme/nucleotide/buffercomponents. Exact fullPCRprimer/index bodies are not inferred from kit name. Clean0.9×then1×AMPure; actualQubit/FragmentAnalyzerQCaliquots separate. Normalize actuallibrarycontributions, pool with10%PhiX, denature/load andHiSeq3000PE75. Sequence-demultiplexing filters are computational, not extraphysicaldiscard steps. SourceSI1saysbothreads begin withnuclearbarcode; fullprimerlanding/cyclemapping remainsunassembled.

Full native chromatin, mature PCR products, actual barcode/ChIP assignments
and historical kit internals remain unassembled. This private partial model
does not establish a complete source or absence review.

The source hairpin body contains an additional leadingA before the canonical NEBNext hairpin sequence; the local constructor preserves it and verifies the complete modified order against Table2. PCRmaster and primer components are physically present during USER incubation and are carried forward as those same components into PCR, with no fresh duplicate doses. Two separateprimerstocks are grouped for inventory bookkeeping, not claimed to be one preparedpremix.

## Local adapter opening before PCR

The published ChIP library Methods (PMC6281648 text line 189) specifies
USER opening before cycling in the same PCR mixture. Supplementary Fig. 1C
shows the two opened adapters joined to a paired chromatin insert. The model
derives the arms from the representative Bar1 oligo in Supplementary Table 2
and marks the new termini and adapter–insert junctions. PCR uses this
precursor with the carried reagents. The insert sequence and actual sample
barcode assignment remain open.

The cited [Protocol Exchange document, Research Square v1 mirror](https://www.researchsquare.com/article/nprot-6973/v1.pdf)
identifies DOI 10.1038/protex.2018.098 and an August 22, 2018 posting date.
Section 7 lists the NEB single-index primer sets 1–4 as the alternative to
a dual-index primer pair. This supports the likely stock family for the
study's universal/indexed additions, with the exact set, index member and
occupied contacts unresolved. Section 7 specifies 0.8× for the first
post-PCR cleanup, whereas the study reports 0.9×. Appendix I also specifies
100 µM stock and 15 µM for annealing, whereas the study article prints mM.
The model retains the study's reported values.

The private graph shows a conditional NEB E7335 Set 1 primer contact. After denaturation, the vendor Index 1 example pairs over 32 bases of the representative USER-opened Bar1 strand. Its six-base index window belongs to the vendor example. The exact study primer set, selected index and occupied PCR sites remain open. [NEB multiplex oligos, Set 1](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335_e7500_-e7710_e7730.pdf)

## Sequential PCR contacts and analytical allocations

The published Methods and Supplementary Figure 1C place the primers
in the mix with the USER-opened adapters. Set 1 of NEB manual v8.0
(6/24) provides both the index 1 and universal primer orders. A
conditional 32-base indexed contact on the opened Bar1 strand is
carried into its calculated daughter. If extension copies the
opposite arm, that daughter presents a 33-base contact for the
universal primer. The diagrams preserve the nuclear barcode and the
separate example index through these copies. They leave the actual
study primer set, index and occupied products open.
[NEB Set 1 order table](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335_e7500_-e7710_e7730.pdf)

The nuclei estimate, digestion QC, Qubit and Fragment Analyzer
branches now designate their assay outputs as analytical materials.
The aliquot operations preserve the drawn material and the remaining
production stocks continue separately. No public sequencing reads
were sampled.

## Closed chromatin before USER treatment

Supplementary Figure 1C depicts the two hairpin adapters ligated to
opposite ends of a chromatin fragment. The private schematic traces the
continuous backbone of that representative Bar1 product and shows it
again in the purified ChIP DNA. The USER-opened view preserves the same
unknown genomic insert and its CviKI-1 boundary bases. This reference
does not assign a Bar1 sample or quantify which ligation products were
recovered. Exact study PCR stocks and occupied contacts remain open.
[Published article and supplementary materials](https://pmc.ncbi.nlm.nih.gov/articles/PMC6281648/)

### Nuclei preparation for digestion

The defining Methods separate SDS swelling of the pelleted nuclei, Triton X-100 quenching with water, and addition of CutSmart and protease inhibitors before CviKI-1 digestion. The preview carries the prepared nuclei through those three operations. It also reproduces the printed 100 mM stock and 15 mM hairpin annealing concentrations. Their interpretation remains open.

The v1 Protocol Exchange attachment's RELACS barcodes worksheet
matches all 20 baseline orders and the five 4-nt UMI orders in the
published Table 2, including phosphorylation, deoxyuracil and the
terminal phosphorothioate bond. The article also lists 2- and 3-nt
UMI variants. The selected baseline route uses Bar1 as a representative
oligo. The workbook supplies no study-specific PCR primer assignment.
[Protocol Exchange v1 workbook](https://assets-eu.researchsquare.com/files/nprot-6973/v1/supplement_0.xlsx)

The study ChIP Methods describe RNase A treatment, de-crosslinking and
deproteinization of the recovered eluate. Step 40 of the linked
Protocol Exchange method names Proteinase K and NaCl alongside RNase A.
The graph models one treated mixture and carries the conditional
hairpin-bearing DNA into MinElute cleanup. Proteinase K and NaCl are
qualified by their companion-protocol source.
[Defining ChIP Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6281648/)
[Protocol Exchange v1, section 6](https://www.researchsquare.com/article/nprot-6973/v1.pdf#page=7)

### Barcoded chromatin released from pooled nuclei

The published Nuclei pooling and chromatin release Methods describe
Covaris sonication as nuclei lysis to release barcoded chromatin into
the preparation used for ChIP. The model carries one representative
hairpin-bearing fragment from the combined pellets through release and
dilution. How much chromatin is recovered or additionally sheared is open.

### Checkpoint 3880 source follow-up

The original study’s GSE111000 sample list identifies GSM3019929 as RELACS HepG2 H3K27ac. Its SRR6761485 RunInfo lists paired HiSeq 2000 with a mean of 150 deposited bases per spot. The published Methods report paired 75-base reads on HiSeq 3000. The page preserves the published biological layout and leaves the instrument choice scoped to the paper or the exact archive sample. [Published RELACS Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6281648/) [Official RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=GSE111000)

## Preserve the conditional Bar1 duplex through bead recovery

Supplementary Fig. 1C and the vendor E7335 primer reference support
successive copies from the selected opened Bar1 strand. The completed
reference duplex now remains visible in the two sequential AMPure
recoveries and the original QC allocations. It is not a claim that the
study used the selected index or that every physical product has this
geometry. Actual study primer occupancy, material recovery and exact
pool composition remain unresolved.
[Published RELACS article](https://pmc.ncbi.nlm.nih.gov/articles/PMC6281648/)

### Checkpoint 4000 source follow-up

Library pooling Methods place desired-molarity normalization after Qubit DNA HS and Fragment Analyzer quality control. The graph now gives that normalization its own material handoff before pooling and PhiX addition. Exact normalization concentration, buffer and aliquot volumes remain open. [Published Methods, Sequencing](https://pmc.ncbi.nlm.nih.gov/articles/PMC6281648/)

The published NEXSON operation releases HepG2 nuclei from a fixed-cell suspension. The schematic now models that extraction before pelleting the released nuclei, distinct from downstream chromatin fragmentation. It also labels the reported NaCl addition as ligase inhibition. [Published Methods, Nuclei extraction through Nuclei barcoding](https://pmc.ncbi.nlm.nih.gov/articles/PMC6281648/)


## Mate barcode and index interpretation

Supplementary Figure 1 places the eight-base nuclear barcode at the start of each mate and the separate sequencing-library index on the P7 side. Both mates also carry chromatin-derived sequence. The published Methods reject mate assignments with missing barcodes or excessive disagreement before mapping. The stated HiSeq 3000 acquisition and the matched HepG2 H3K27ac HiSeq 2000 archive record remain distinct. The period Protocol Exchange procedure provides a recommended rather than a run-specific cycle setting. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6281648/) · [HepG2 H3K27ac run](https://www.ncbi.nlm.nih.gov/sra/SRR6761485)


## Inferred single-index primer arms and loading source

The study PCR uses separate universal and indexed additions. The authors’
Protocol Exchange v1 §7 gives separate universal and indexed additions for
NEB single-index Sets 1–4, alongside a distinct dual-index cocktail option.
The study’s separate additions and Supplementary Figure 1C’s single i7
position support the single-index interpretation. The June 2024 combined
NEB manual, rev. 8.0, pp. 5–8, gives the same universal primer and the
same fixed indexed-primer arms across its four single-index sets. Its
variable ordered interval spans six or eight bases depending on member,
while the expected index calls listed there are six bases. A recommended
eight-cycle index read does not identify a physical oligo interval or
study index. The current model infers the common arms, carries a
variable-width i7 placeholder through the indexed copy and the universal
daughter, and leaves historical primer orders and native occupancy open.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC6281648/) ·
[Protocol Exchange v1 §7](https://www.researchsquare.com/article/nprot-6973/v1.pdf) ·
[NEB combined manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335_e7500_-e7710_e7730.pdf)

The published section “Library quality control and sequencing” explicitly
delegates pooled library denaturation and preparation for instrument
loading to unnamed Illumina guidelines. The companion’s step 58 leaves
the same guideline unnamed. The reported HiSeq 3000 and matched archived
HiSeq 2000 use different guide families. The matched ENA experiment
SRX3733781 (run SRR6761485) exposes paired biological FASTQs, with no
separate i7 file in its listing. The examined metadata cannot assign
the index member.

Illumina’s HiSeq 3000/4000 Cluster Kit Reference Guide (15066495 Rev. A,
pp. 12–16) describes alkaline denaturation, neutralization, and cBot
preparation. The HiSeq Denature and Dilute Libraries Guide (15050107),
which covers the HiSeq 2000, excludes the HiSeq 3000/4000 flow cell.
Its January 2019 revision history identifies v03 as a November 2016
release. The v03 publisher PDF could not be retrieved on the checked
route. The authors do not identify their exact guideline, and the two
instrument records leave the applicable loading conditions open.
The preview shows separation of the two library strands and follows
both strands, the other libraries, and PhiX into the loading pool.
No reads were sampled.
[Matched ENA experiment](https://www.ebi.ac.uk/ena/browser/view/SRX3733781) ·
[Illumina HiSeq 3000/4000 Cluster Kit Reference Guide, Rev. A](https://abcdocz.com/doc/791039/hiseq-3000-4000-cluster-kit-reference-guide) ·
[Illumina HiSeq Denature and Dilute Libraries Guide revision history](https://www.illumina.com/content/dam/illumina-support/documents/documentation/system_documentation/hiseqkits/hiseq-ga-denaturing-diluting-libraries-reference-guide-15050107-06.pdf#page=15)

The matched GEO sample independently assigns NEBNext Ultra II (E7645L) to the
library PCR finish after ChIP DNA purification and lists HiSeq 2000. Its
extraction paragraph distinguishes the RELACS route from the parallel
traditional ChIP-seq preparation. The matched sample record leaves the actual
loading document and conditions open. The compact view follows the graph
through USER opening and PCR. The full view carries the indexed product into
library pooling before denaturation. [GEO GSM3019929](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3019929)

The MPI-IE Institute Report 2016–2018, p. 93, lists HiSeq 3000 among the
facility's platforms and describes RELACS separately in the same section.
This corroborates facility access to the platform named in the paper. It
does not identify the loading guide for GSM3019929, which the archive
reports as HiSeq 2000. Illumina's 15050107 v03 candidate is still unread
after unsuccessful retrieval attempts at the support and assets URLs.
The production model includes denaturation after pooling, so the exact
delegated conditions remain an open source obligation for this route.
[MPI-IE report, p. 93](https://www.ie-freiburg.mpg.de/5131836/ir2016-2018_web.pdf#page=93) · [Illumina v03 candidate](https://support.illumina.com/content/dam/illumina-support/documents/documentation/system_documentation/hiseqkits/hiseq-ga-denaturing-diluting-libraries-reference-guide-15050107-03.pdf)

The ENA descriptor for GSM3019929 (SRR6761485) records a 150-base
spot with forward and reverse application reads starting at coordinates
1 and 76. The private page records two deposited 75-base reads.
Supplementary Figure 1 describes the separate i7 role in the study
design. The matched descriptor leaves its acquisition open. The
historical guide mirror and the v03 asset route remained inaccessible
in this pass, so the delegated loading procedure stays unresolved.
No reads were sampled.
[ENA run descriptor](https://www.ebi.ac.uk/ena/browser/api/xml/SRR6761485)

## Paired barcode positions on the retained library

Supplementary Figure 1 defines the two biological mate roles and the
separate assay index. On the inferred Bar1 library, the two legacy
reference mate primers each begin their read at the corresponding
eight-base nuclear barcode, then continue into opposite ends of the
CviKI-1 fragment. The candidate i7 reference points into the separate
PCR-derived library-index interval. The selected index member and its
acquisition remain open. The visible route now follows the closed
hairpins through USER opening, amplification and recovery of the cleaned
library before the loading workup. The instrument discrepancy and the
specific delegated loading guide still require resolution. No reads were
sampled.
[Published RELACS, Methods and Supplementary Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6281648/)
[Matched archive record](https://www.ebi.ac.uk/ena/browser/api/xml/SRR6761485)

## Loading guide disposition and published discrepancies (2026-12-20)

The user decision of 2026-12-20 removes the need for an exact historical
revision of standard Illumina chemistry. Pooled-library denaturation and
instrument loading are standard Illumina steps. Both reviewed guides,
HiSeq 3000/4000 Cluster Kit 15066495 Rev. A (pp. 12–16) and the HiSeq
Denature and Dilute Libraries Guide 15050107 v06, use alkaline
denaturation before loading. The graph therefore models the denaturation
as an inferred standard Illumina step and records the source item
`instrument_loading_original` as covered by that step. The specific
guide revision used by the authors remains unnamed; it does not change
any molecule or read in the drawing. 🟡

The page now shows three published discrepancies, each declared in the
graph and listed in `catalogue/published_discrepancies.md`:

- Hairpin stock units: Methods (PMC6281648, hairpin adapters paragraph)
  print a 100 mM stock diluted to 15 mM; Protocol Exchange v1 Appendix I
  and §7 give 100 µM and 15 µM. 🟢 both values verbatim.
- First post-PCR bead ratio: Methods print 0.9× then 1×; Protocol
  Exchange v1 step 48 gives 40 µl beads, a 0.8× ratio. The model follows
  the article. 🟢
- Instrument: Methods name HiSeq 3000; GSM3019929/SRR6761485 list
  HiSeq 2000. The readout follows the matched archive record. 🟢
