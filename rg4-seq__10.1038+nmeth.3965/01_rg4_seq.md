# rG4-seq

Kwok et al.(2016), *rG4-seq reveals widespread formation of G-quadruplex structures in the human transcriptome*. DOI https://doi.org/10.1038/nmeth.3965 .

## Originals inspected in the initial pass

🟢 Published SI MOESM355 Fig1/2 workflow/copying direction and Notes2/3 limitations inspected; original published Table1 MOESM356 workbook adapter/RT/PCR rows and modification notation inspected. The full defining main Methods remain inaccessible in the standard source-tool pass (manual defining DOI row), not source-read. Mandatory scraper run; selected hits verified against original table cells. Other data/analysis supplements were fetched automatically but unreviewed. One capped pass, no absence audit.

## Molecular route and actual oligos

🟢 SI Fig1 explicitly orders RNA3′adapter ligation, RNA folding under separate Li+, K+ or K++PDS conditions, RT stalling/cDNA length differences, cDNA5′adapter ligation, PCR and NGS. Li+ is a nonstabilizing comparison; it does not physically forbid every RT stall. G-rich sequence or potassium alone does not establish a specific folded molecule, unique motif or in-vivo structure. The local graph follows every known operation while leaving unreviewed enzyme identities/workups/end geometry and run layout explicit.

Published Table1 ordering strings, with modifications:

- DNA3′adapter: `/5rApp/AGATCGGAAGAGCACACGTCTG/3SpC3/`.
- Library RTprimer: `CAGACGTGTGCTCTTCCGATCT`.
- DNA5′adapter: `/5Phos/AGATCGGAAGAGCGTCGTGTAGCTCTTCCGATCTNNNNNN/3SpC3/`.

The model computes RTprimer/3′adapter complementarity. Both terminal C3 moieties remain non-nucleotide blockers, not extra bases. The source randomN6 window is retained without assigning it UMI/sample-index semantics. Indexed PCR reverse-primer variants exist in Table1; the graph does not choose a study-specific member or invent its complete landing. Source adapter nomenclature alone does not prove the exact ligation-junction orientation. In particular, no later rG4-seq2.0 dU adapter recipe is imported.

🟡 `FoldedRNA` holds caller-specified RNA, condition and optional selected stall position; it does not predict folding/activity. The selected RT-stop example copies the RNA3′suffix into complementary firstDNA5′→3′, preserving the full RNA template. It is a coordinate/copying relation, not a fully assembled library. Unligated substrates/RNA/templates remain in reaction populations until an actual source workup can be assembled; no imaginary purification is inserted. Source SI establishes NGS but not the acquired read-role/cycle layout in this selected scope, so acquisition remains unspecified.

## Limits and lineage

🟢 Published SI Note2 states that the assay maps in-vitro rG4 structures; these may differ from cellular folding. Note3 identifies coverage-based false-negative/interpretation limitations. Validation NAI/SHALiPE gel assays are not silently appended to the NGS route. G4RP-seq later cites this primary assay as a prior strategy but uses a different capture frontend; citation/shared G4 target does not establish recipe inheritance. Full main/library workup/conditions, study index assignment and exact primer/read geometry remain deferred, not absent.

## Bounded unlinked-page adjudication (2026-10-30)

🟢 Published Table1 supplies the whole PCR forward primer and indexed reverse members I2/I4/I5/I6/I7/I12. The model now retains their known polymer bodies using canonical sequences only where they match the actual source orderings. The default reverse-primer state has an unassigned six-base source sample-index window; its placeholder is not a claim of degenerate synthesis or an assignment to an experimental library. All six printed members are checked against the original source text. Complete primer landing and whole library geometry remain unassembled. The distinct randomN6 in the DNA5adapter still has no assigned UMI or sample meaning.

The K++PDS folding branch now includes pyridostatin as a molecular contributor. Its concentration, occupancy and detailed binding state remain unreviewed; it is not a covalent RNA adduct or guaranteed G4-folding reaction. Li+, K+ and K++PDS stay separate conditions.

The original blocked_main SourceItem remains uncovered. The inspected SI Fig3 specifies four independent biological replicates for each condition; the current representative graph does not establish those producer arrays, input/fragment/end preparation, workups, QA, enzyme recipes or full run layout. Known oligo states and a library endpoint cannot substitute for the actual required Methods scope. No source coverage is generated from graph nodes, no newer rG4-seq2.0 recipe is imported, and no finished page is claimed. The source pass remains closed on the published SI and Table1 only.


## December 2026 final Methods and original protocol

The final typeset article's Online Methods and its cited original Protocol
Exchange steps 5–32 establish the HeLa RNA route. The private page now follows
poly(A) enrichment, RNA fragmentation, 3′ dephosphorylation, preadenylated
adapter ligation, condition-specific folding and SuperScript III copying.
It then shows alkaline RNA removal, 35–500 nt cDNA gel recovery, DNA adapter
ligation and the 75–500 nt gel interval before PCR. The final library undergoes
150–500 bp gel recovery, qPCR quantification and pooling.
[Published article](https://doi.org/10.1038/nmeth.3965) · [Cited Protocol Exchange](https://doi.org/10.1038/protex.2016.060)

The 5′-phosphorylated DNA5′ adapter joins the cDNA's 3′ hydroxyl. Its terminal
C3 remains a non-nucleotide blocker. The forward PCR primer's 22-base 3′ region
pairs to the adapter's insert-proximal bases. The resulting complement supplies
the second site, where the 22-base RT-primer-derived region binds the reverse
primer. The distal random N6 and C3 lie outside the intended product. The
schematic uses the paper's I2 example without assigning it to a condition.
NextSeq 500 single-end 150-base acquisition is source-stated.

The representative K⁺ preview remains unpublished pending the original
delegated kit procedures, the complete condition/replicate inventory, and
physical index acquisition and assignments. The Li⁺ and K⁺/PDS comparisons
remain separate. No public sequencing reads were examined.

## First PCR extension

The Online Methods give the two PCR stocks after denaturing gel recovery of ligated single-stranded cDNA. Supplementary Table 1 lists both oligo orders. Within the one source PCR, the graph now tracks the forward primer's pairing to the incoming strand and the extension that creates the reverse-primer site. The first-copy duplex retains the original strand’s distal N6 and C3 block and the first copy’s forward-primer 5′ tail. The next step checks both primer contacts on the resulting paired region. Only the representative complete copy is modeled. Actual completion across the pool, study-specific index assignments and acquired index layout remain open. No reads were sampled. [Published Online Methods](https://doi.org/10.1038/nmeth.3965) · [Published Supplementary Table 1](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.3965/MediaObjects/41592_2016_BFnmeth3965_MOESM356_ESM.xlsx)

## Read 1 footprint on the representative library

The forward PCR primer in Supplementary Table 1 contains the full standard
TruSeq Read 1 site. On the reconstructed library that primer anneals to the
bottom strand and begins copying immediately into the RNA-sense insert.
This calculated footprint is conditional on use of the standard primer.
The published acquisition remains single-end 150 bases. The loaded primer,
index cycles and sample-to-index assignments remain open. Supplementary Figure 3
reports four independent biological replicates for each of the three conditions.
The private schematic shows the representative K⁺ library.
[Supplementary Table 1](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.3965/MediaObjects/41592_2016_BFnmeth3965_MOESM356_ESM.xlsx) · [Supplementary Figure 3](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.3965/MediaObjects/41592_2016_BFnmeth3965_MOESM355_ESM.pdf)

## Allocation to folding conditions

After 3′ adapter ligation and cleanup, the human library method divides
the RNA into separate Li⁺, K⁺ and K⁺/PDS aliquots. The condition graphs
now show that split before folding and reverse transcription. Each
graph follows the aliquot for its own condition.
[Published Online Methods](https://doi.org/10.1038/nmeth.3965)

🟢 Online Methods describe separate denaturing TBE gel selections before and after cDNA adaptor ligation. The first retains the 35–500 nt interval and the second 75–500 nt. Each selected slice is crushed, extracted in 1× TEN 250 at 80 °C for 30 minutes, then cleaned and concentrated. Material outside the cut interval remains in the gel.

The published Online Methods name the KAPA Universal Quant Kit. The diagram distinguishes the kit’s amplification activity on the analytical aliquot from the library carried into the pool. The assigned primer roles leave their original orders and study-template contacts unresolved.

The concentration estimate from KAPA qPCR informs pooling while the assayed aliquot remains on its analytical path. Published supplementary workbook MOESM360 reports genomic reverse-transcription-stop results, which do not establish native primer assignments.

The historical KAPA technical data sheet lists an Illumina Universal configuration with separate primer premix and SYBR FAST mix. The schematic uses that stock structure conditionally on the analytical branch. Study configuration, native primer orders and occupied contacts remain open. [KAPA technical data sheet](https://gannet.fish.washington.edu/seashell/bu-owl-halfshell/bu-git-repos/LabDocs/protocols/Commercial_Protocols/KAPA_Biosystems_KAPA_Library_Quantification_Illumina_TDS.pdf)

## Source follow-up

The archival Oxford accepted manuscript, Online Methods pp. 12–13, separates extraction of the selected cDNA bands from cleanup and concentration with the RNA Clean & Concentrator kit. Both selected gel recoveries now reflect that order. The exact study kit revision, condition-specific index assignments and native acquisition layout remain open. [Oxford manuscript](https://ora.ox.ac.uk/objects/uuid%3A0a7ec504-3650-4c6b-831f-73ccffdf60a4/files/mfa064c54470265fd03bddc543ad5826c).

The archival Online Methods specify excision of the 150–500 bp interval from 1.8% agarose and subsequent GeneJET extraction. The preview now separates these physical operations and carries the recovered library to the distinct qPCR aliquot. The exact study kit revision remains open. [Oxford accepted manuscript, p. 13](https://ora.ox.ac.uk/objects/uuid%3A0a7ec504-3650-4c6b-831f-73ccffdf60a4/files/mfa064c54470265fd03bddc543ad5826c#page=13)

### GeneJET recovery source

The Oxford accepted manuscript, p. 13, names GeneJET for recovery
after excision of the 150–500 bp gel interval. Thermo Fisher
MAN0012661 Rev. B documents agarose dissolution, silica-column
binding, washing and elution for K0691/K0692. Its revision history
identifies A.0 as October 2015. The accessed Rev. B is a later
kit-family reference and leaves the study revision and actual
workup decisions open.
[Thermo Fisher GeneJET guide](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0012661_GeneJET_Gel_Extraction_UG.pdf)

The standard TruSeq Index 1 primer also matches the submitted representative I2 construct. In that orientation, its first six reported bases are CGATGT, the reverse complement of the barcode in the Table 1 reverse PCR primer. This local calculation assigns neither an index acquisition nor an I2 barcode to a study replicate.

### Deposited libraries and measured reads

GEO series GSE77282 assigns four independent biological libraries to each
condition. Its Overall design reports single-end 150-base sequencing on
NextSeq 500. The K⁺ replicate 1 sample GSM2047247 links experiment
SRX1549460 and describes compatibility with six-base sample indices.
The sample record describes trimming Illumina adapters and low-quality
tails before alignment. The example I2 order remains a conditional
reference. GEO does not tie that order to K⁺ replicate 1 or specify the
actual index cycle mask. No raw reads were sampled.
[GEO series GSE77282](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE77282)
[GEO sample GSM2047247](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2047247)

## Selected library and analytical aliquot

The representative library carries the RT-copied region through both
adapter joins and PCR. The random six-base DNA5′ adapter region is
distinct from the PCR sample index. The displayed I2 member illustrates
the index position and is unassigned to the archived replicate.

The original KAPA KR0405 v6.14 guide prints a primer pair that contacts
both ends of a representative library aliquot. The inferred qPCR
amplicon belongs to the analytical well. The pool uses the separately
retained library stock. The exact kit lot and assayed mixture remain
open. [Historical KAPA guide](https://gannet.fish.washington.edu/seashell/bu-owl-halfshell/bu-git-repos/LabDocs/protocols/Commercial_Protocols/KAPA_Biosystems_KAPA_Library_Quantification_Illumina_Manual_July2014.pdf)

The exact K⁺ replicate archive has four NextSeq 500 runs with variable
stored lengths. Their means range from 69.53 to 69.88 bases. GEO reports
a 150-base sequencing setting, and the sample description documents
trimming before alignment. The conversion from acquisition to archived
files remains open. [Selected SRA experiment](https://www.ncbi.nlm.nih.gov/sra/SRX1549460)

The Oxford manuscript specifies one PCR mixture containing both primers
and ReadyMix. The representative first-copy stage now carries both primer
stocks and the enzyme into subsequent amplification. The same source
describes comparison of alignment coverage drops in the stabilizing and
Li⁺ conditions. The modeled index and occupied sequencing contacts remain
open.
[Oxford accepted manuscript, pp. 13–14](https://ora.ox.ac.uk/objects/uuid%3A0a7ec504-3650-4c6b-831f-73ccffdf60a4/files/mfa064c54470265fd03bddc543ad5826c)

## Kit originals and index example (2026-12-20 review)

🟢 The Online Methods (Oxford author manuscript, pp. 12–13) name the QIAGEN RNeasy Plus Mini Kit with gDNA Eliminator columns, two rounds of Poly(A)Purist selection (Ambion), RNA Clean & Concentrator (Zymo), GeneJET gel extraction (Thermo) and the KAPA Universal Quant Kit. The vendor originals read are the RNeasy Plus Mini Handbook (09/2020, Principle and procedure: RNA longer than 200 nt is isolated after a gDNA Eliminator column), the Poly(A)Purist AM1916 protocol (Overview: oligo(dT) cellulose binding, washing and poly(A) RNA elution, with an optional second round), Zymo R1013–R1016 Rev. 3.1.3, GeneJET MAN0012661 and KAPA KR0405 v6.14. 🟡 These kits retain, clean or quantify material. None of them changes a drawn sequence, end or junction, so they are treated as standard vendor chemistry without an exact 2016 revision (user decision of 2026-12-20).

🟢 The Methods print the reverse PCR primer as "e.g. index 2" (ACATCG index window). 🟡 The schematic shows this printed example. The index used for each replicate and the index-read setting are not reported and remain open on the page.

## Version-of-record check (2026-12-22)

🟢 The published Nature Methods PDF (Kwok et al. 2016, 13:841–844, with Online Methods
on PDF pp. 5–6) was obtained through institutional access and read. Its "rG4-seq library
preparation" section prints the same 3′ rApp adapter, RT primer, 5′ phosphorylated N6
adapter, forward PCR primer and index-2 example reverse primer as the Oxford accepted
manuscript pp. 12–13, with the same kits, gel intervals, nine PCR cycles and
NextSeq 500 1 × 150 run. The published text is now the cited authority; earlier
references to the accepted manuscript describe the same content.
