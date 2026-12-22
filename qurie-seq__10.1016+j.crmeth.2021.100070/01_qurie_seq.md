# QuRIE-seq — intracellular epitopes and RNA through separate library branches

Rivello et al. (2021), *Single-cell intracellular epitope and transcript detection reveals signal transduction dynamics*, [10.1016/j.crmeth.2021.100070](https://doi.org/10.1016/j.crmeth.2021.100070).

## Sequencing boundaries reviewed 2026-12-19

This schematic follows the selected BJAB RNA and antibody-reporter libraries.
The published STAR Methods name PE1 and PE2 for both final amplifications.
Table S3 prints both ordered PCR primers and three custom sequencing primers.
The diagrams show compatible, inferred retained duplexes. Their wider native
bead-primer and reporter sequences, as well as the actual loading stocks,
remain open. [Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC9017125/) · [Published Table S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC9017125.1/mmc1.pdf)

- **P7 and Read 2.** PE1 supplies P7, the six-base library-index slot and a
  16-base PCR contact. The two printed custom Read 2 and Index primers are
  exact reverse complements. The Read 2 order begins with the entire PE1
  3′ tract and continues for 14 bases. The compatible product copies those
  14 bases from the inferred first strand. Read 2 enters the cell-barcode and
  UMI region. The Index primer points toward the six-base slot on the
  opposite strand. Its actual run acquisition remains open.
- **P5 and Read 1.** PE2 binds the 18-base complementary region carried by
  the first PE1 daughter. It supplies P5 and copies the remainder of the
  fixed 32-base RT arm to complete the printed Read 1 site. For RNA, Read 1
  enters the variable priming tract and the transcript copy. The conflicting
  five printed Ns and six-base Methods description remain visible.
- **Reporter finish.** The final Methods retain the names PE2-NNNN-Next1
  and PE2-NNNN-BioHash2 and identify Biolegio as supplier. The original
  bioRxiv v1 supplement prints the two exact orders which the final table
  omits. Both consist of the same 32-base arm, N4 and a 16-base
  reporter-selective end. The v1 orders are shown only as compatible
  references for this specific reporting gap. The newer publication's PE1
  and PE2 remain the final amplification primers. The native tag binding
  register and identity of the molecules that primed in the run remain open.
  [BioRxiv v1 supplement, Table S3](https://www.biorxiv.org/content/biorxiv/early/2020/12/02/2020.12.02.408120/DC1/embed/media-1.pdf?download=true)
- **Reporter precursor.** The final study describes a separate second-strand
  synthesis for RNA and reports T7 amplification immediately after size
  separation for the reporter. The reporter’s promoter-duplex formation is
  unresolved. Table S1 prints verified antibody identifiers, including
  Histone H3 `CAATCCCT`. Exact raw read coordinates for this segment remain
  open. The separate GEO file descriptions give 51-base metareads and a
  35-base reporter read plus an 8-base processed tag. These describe files
  and processing without specifying machine cycles.
  [Matched GEO family metadata](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162461/soft/GSE162461_family.soft.gz)

## Bounded source scope

Two published originals were inspected: `j.crmeth.2021.100070_PMC9017125.xml.txt`,
Results overview and STAR Methods antibody labeling, BJAB preparation,
microfluidic barcoding, post-RT recovery and both library-preparation sections
(lines 281–327); and published `j.crmeth.2021.100070_supp_mmc1.pdf.txt`,
Supplementary Table S3 (lines 1073–1125). The rendered Table S3, PDF page 14
(printed 13), was read to confirm sequence characters and columns. The source
bundle oligo scraper was run after retrieval; published hits were verified.
The exact v1 reporter RT orders are used only for the named-primer reporting gap described above.
The downloaded mmc2 PDF is a combined article/supplement counterpart, not an
independent chemistry authority in this pass. No absence claim is made.

A later scoped comparison read the original [Klein inDrop paper](https://doi.org/10.1016/j.cell.2015.04.044) (Figure 2 and the droplet platform description) and the [Zilionis protocol](https://doi.org/10.1038/nprot.2016.154) (single-cell transcriptome barcoding, printed page 47). QuRIE-seq uses the Klein chip design and a modified inDrop workflow. Its Methods identify purchased 1CellBio beads. Exact bead revision, primer structures, and promoter architecture remain unassigned for those purchased beads.

## Source-defined chemistry

🟢 Antibodies are labeled through DBCO-S-S-NHS ester and **5′ azide** DNA.
Cells are reversibly fixed with DSP/SPDP, quenched/permeabilized and stained.
They are co-encapsulated with inDrop-based primer-loaded beads and RT mix.
DTT reduces cell cross-links; UV releases bead primers. Poly(dT) primes mRNA
and the antibody tags' poly(dA), yielding barcoded products. Following emulsion
break, debris/oil recovery and Exonuclease I treatment, **both** products of the
0.6× AMPure fractionation are retained: long RNA-derived products on beads and
short protein-derived DNA reporters in the supernatant.

🟢 The RNA branch receives second-strand synthesis, T7 IVT, RNA fragmentation,
random-primer RT and PCR. The protein branch receives T7 IVT, a stored post-IVT
backup aliquot, sequence-specific RT and PCR. The source states **37°C for
15 hours** for RNA IVT and **50°C for 15 hours** for protein IVT. These are
preserved as branch-specific source conditions, not reconciled by a shared
recipe. Both branches use qPCR to select amplification cycles, undergo their
own cleanup and yield separately represented sequencing libraries.

## Published oligo discrepancy

🟢 The rendered Table S3 calls PE2-N6 a 38-bp oligo and prints the 32-base arm
`TCGGCATTCCTGCTGAACCGCTCTTCCGATCT` followed by **five** Ns. The main RNA
Methods calls the primer a random hexamer. The printed characters total 37,
not the stated 38. 🟡 Since 2026-12-20 the model draws six Ns, following the
name, the 38-bp length and the Methods; the public page identifies both source
locations and the discrepancy notice explains the choice. The RNA-branch reverse-transcription step shows the fixed 32-base primer arm on the 5′ end of the resulting cDNA. It leaves the length and sequence of the adjacent random tract unresolved.

🟢 PE1 contains canonical P7, a six-base library index and
`CTCTTTCCCTACACGA`. PE2 and the custom sequencing primers are transcribed from
Table S3 in the local module using canonical Illumina components where they
match. The final Methods also name PE2-NNNN-Next1 and PE2-NNNN-BioHash2.
Their matching v1 orders are scoped references for the later boundary review.

## Model scope and open work

The graph follows both RNA and protein branches and records cleanup waste,
qPCR aliquots and the explicitly stored post-IVT protein backup. The reporter register,
UMI/cell-barcode member assignments, complete bead-primer/promoter geometry,
full gene templates and per-cycle sequencing layouts remain unassigned.
Sequence-known individual primers do not establish an entire final library.
NextSeq 500 output is source-supported. The matched GEO records assign
read file contents while exact instrument cycles and priming sites remain open.

Deferred: remainder of article/supplement including full antibody dictionary;
exact bead-primer and protein RT oligo designs; full inDrop protocol version and
vendor source; complete transcription substrates/promoter geometry; source
reconciliation of PE2-N6; read-cycle declarations and final QC details;
independent source review. None is declared confirmed missing.

### Matched BJAB readout

The GEO family file identifies GSM4952447 and GSM4952455 as the RNA and
reporter libraries from the same 0-minute BJAB condition. Both records
describe biological Read 1 and a 51-base Read 2 with two cell barcode
parts, an intervening adapter and a UMI. Read 1 reports transcript
sequence or the antibody reporter, respectively. The reporter description
mentions 35 bases with a random tract and a Nextera-derived interval.
The same processing record describes an 8-base sequence retained for
counting. The raw read coordinates of this processed segment remain open.
[GEO family metadata](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162461/soft/GSE162461_family.soft.gz)

The printed PE2 PCR primer has an 18-base 3′ match to the complement
of the fixed RNA RT arm. The compatible PE1 and PE2 reciprocal products
give the shared library arms described above. Exact run occupancy and the
index-read cycle schedule remain open.

## Lineage

The published Results and microfluidic Methods explicitly state that the
platform is based on inDrop and cite Klein et al. (2015) and Zilionis et al.
(2017). This supports an inDrop → QuRIE component edge for droplet/bead capture,
subject to version/source qualification; it does not license importing all
inDrop molecular defaults. Gerlach et al. (2019), cited for reversible fixation
and intracellular profiling, is another component-lineage candidate whose
original and precise scope remain deferred. CITE/REAP are contextual comparisons.


## Source-qualified public preparation, 2026-10-30

The public page declares `published_instance` for the selected source preparation,
with all unassembled molecular states and material fates left visible. A passing
typed publication gate does not establish sequence-exact end products or assay
performance. Source investigation was closed before implementation; no new
predecessor/vendor source or whole recipe was imported.

The BJAB graph now represents physical encapsulation of cell/bead/RT supplies before DTT reduction and UV primer release. It uses one aggregate droplet collection with unassigned occupancy/multiplicity, plus the continuous emulsion phase carried to actual recovery. No cell/barcode array or exact bead/polymers are fabricated. DSP/SPDP, blocking dextran-sulfate/RNasin, BSA/RNasin suspension, Optiprep, RTinlet and T7/PCR components are explicit source supply views. The actual source PrimeScript enzyme/dNTP/buffer/RNaseOUT additions remain separately typed stocks rather than an invented premix; second-strand buffer is distinct from the source enzyme supply. Both0.6x fractions continue. Source10uL protein backup,0.5uL qPCR versus9.5uL final-PCR templates, final QC selections, joint library-pool contributions and untransferred library/pool remainders remain separate. Each branch uses its 0.5 µL aliquot for a separate KAPA HiFi, PE1/PE2 and EvaGreen qPCR. The resulting cycle-count decision controls production PCR on the retained 9.5 µL template. The selected cycle count, decision rule and exact primer geometry remain open.

The rendered published TableS3 has a32-base PE2 arm plus five printed Ns (37characters), although the primer is named PE2-N6/randomhexamer and its length column says38. The model preserves the printed fiveNs and does not claim effective priming geometry or manufactured order. Protein IVT Methods also call the nucleotide supply “dNTP” while listing ATP/CTP/GTP/UTP: listed ribonucleotides are preserved with the wording conflict visible. Source RNAIVT37C and proteinIVT50C remain separate, and the printed RT10nM dNTP wording is not silently changed.

The current source scope remains two published originals: main PMC9017125 STARMethods281–327 and mmc1 TableS3 originalPDFp14/printed13. Prepared antibody-DNA conjugates are explicit source inputs; detailed upstream manufacture and full bead/tag/promoter/read geometry remain outside this graph.

Mandatory bundle scrapers ran during the closed read-only preflight. Literal curator
inventory targets were updated without graph enumeration. Research notes and source
checklists retain deferred linked originals; no accepted absence claim or complete
chemistry/source audit is asserted.

The 2026-12-03 visible-sequence recheck used the published mRNA library-preparation section and the original rendered Table S3. They agree on the named PE2-N6 primer and leave the variable tract length discrepancy open. No public reads were analyzed.

## Post-RT aqueous recovery

The published detailed Methods (mmc2, lines 791–800) place emulsion
break before frozen storage. After thawing, centrifugation pellets cell
debris and the upper aqueous layer is transferred away from the lower
oil phase into the Spin-X column. The schematic now distinguishes
emulsion break, aqueous transfer and column cleanup before Exonuclease I
treatment. The two library precursors remain together through recovery
and enter their separate branches at the later AMPure size split.
[Defining paper and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC9017125/)

## Primer contacts in droplets

The defining Methods establish two contacts for the released bead
primers. Their poly(dT) ends pair with RNA poly(A) and with the DNA
poly(dA) of antibody tags. The graph shows the two regional duplexes in
one droplet preparation and carries the same primer supply into copying.
The selected RNA-derived cDNA and antibody-tag DNA products remain
distinct. The repeat windows represent local pairing. The purchased
primer bodies, complete tail lengths, native template bodies, and
product extents remain open.
[Published QuRIE-seq STAR Methods](https://doi.org/10.1016/j.crmeth.2021.100070)


Each library branch assembles its primer and dNTP mixture before heating and cooling. The graph carries those exact additions into reverse transcription after the PrimeScript reagents are added. The mRNA branch uses PE2-N6 and the protein branch uses the two reporter-directed primer families. Exact occupied native contacts remain open. [Published STAR Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9017125/)

## Primer and tag labels (2026-12-20)

🟡 PE2-N6 is now drawn with six Ns (inferred). Three statements agree on six: the name
PE2-N6, the Table S3 length of 38 bp (the printed 32-base arm plus six) and the Methods
"random hexamers". Only the printed sequence column shows five Ns. The model treats that
as a table error. The published-discrepancy notice stays on the page with both values.

🟢 Table S1 prints the 8-base antibody barcode of each of the 13 DNA-tagged antibodies
(`CAATCCCT` … `CTATACGC`). The 5′-azide tag input now carries these as a whitelist
feature. The authors do not print the remaining tag bases or the poly(dA) length, so
those regions stay labelled as not printed. 1CellBio does not publish the bead primer or
T7 promoter order of its purchased beads. The input label now says so instead of
"unresolved". The ExoI temperature and time moved from the step label into a condition
input, and the dNTP amount moved into the primer-setup condition.
