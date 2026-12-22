# DAb-seq — jointly barcoded genomic amplicons and antibody tags

Demaree et al. (2021), *Joint profiling of DNA and proteins in single cells to dissect genotype-phenotype associations in leukemia*, [10.1038/s41467-021-21810-3](https://doi.org/10.1038/s41467-021-21810-3).

## Source scope and revision identity

The published article `s41467-021-21810-3_PMC7952600.xml.txt` was inspected at
Results overview (72–80) and Methods conjugation, staining, microfluidic capture,
library preparation and sequencing/bioinformatics (138–176). The published
supplement `s41467-021-21810-3_supp_41467_2021_21810_MOESM1_ESM.pdf` was read at
Tables 1, 2 and 6, including rendered PDF pages 14, 15 and 19. These tables are
molecular authorities; the separate reviewer-report PDF is not a bench protocol.
The full-bundle oligo scraper was run; published sequence/modification hits were
checked against these originals. Superseded preprint material was excluded.

The automatically retrieved detailed protocol identifies itself as **Version 2,
28 October 2020**, DOI **10.17504/protocols.io.bn4ymgxw**, on its printed cover.
That identity matches the article's cited DOI. Only its cover/identity was
inspected in this capped pass; its chemistry remains a deferred third original.
The Mission Bio protocol inherited by the article is **AML V1**. A current
Tapestri export is not assumed equivalent. The source-data ZIP holds derived
expression/genotype files, not a replacement for source oligo tables.

## Distinct library branches

🟢 Antibodies receive DBCO-PEG5-NHS and 5′-azide DNA tags by copper-free click
chemistry. After staining/washing, Tapestri droplets lyse/proteolyze cells,
then heat-inactivate the protease. UV-released barcoded primers amplify DNA
loci and capture antibody tags in the same compartment. **RUNX1_4's forward
primer** is reused to capture tags; Table 1 explicitly omits its reverse primer.
The model does not treat this as an ordinary unmodified genomic primer panel.

🟢 After emulsion recovery, 0.75× AMPure separates genomic amplicons (beads)
from shorter antibody-tag material (retained supernatant). The latter is
hybridized to a **5′ biotin/3′ C6** probe and captured on streptavidin beads.
Genomic products receive custom P5/Nextera P7 library PCR (10 cycles);
protein reporters receive custom P5/antibody-specific P7 PCR (20 cycles).
Each branch is cleaned independently with 0.7× AMPure.

## Exact source oligos and computed binding

🟢 Table 2 prints the antibody input as:

`/5AzideN/GGCTTGTTGTGATTCGACGATNNNNN[barcode]NNNNNAAGCTTGTTTCTGTGCACTGAG`

The two five-base random windows jointly form the source's ten-base UMI and
flank the eight-base antibody identity (CD3 example `AACGCTTC`). The model
preserves both UMI components with shared identity metadata. It does not invent
cell barcode values or a complete final library.

🟢 Table 1 gives the forward primer
`CTCAGTGCACAGAAACAAG*C*T*T`. Its complementarity to the tag's 3′ site is
computed, not eyeballed. The three phosphorothioate bonds are retained in the
source-written record; they are not converted into a generic terminal modification.

🟢 Methods prints capture probe `/5Biosg/GGCTTGTTGTGATTCGACGA/3C6/`.
The probe has the **same** sequence as the input tag's 5′ prefix; it anneals to
the PCR-generated complementary strand following denaturation, not directly
to the source-written input strand. The local Scene computes this relationship.
The blocked capture probe is distinct from library-PCR primers.

🟢 Table 6 gives P5 indexes 1–16 and antibody P7 indexes 1–4, including
phosphorothioates in the latter. The local module includes source index-1
representatives as examples of the documented primer pools, not assignments
of that pair to any particular patient. Full PCR primer-to-product coordinates
remain unresolved because the entire Tapestri barcoded primer is unassigned.

## Readout and limits

🟢 All runs are dual-indexed and use the custom Read 1 primer
`GCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAG`. In the patient branch, DNA is sequenced
2×150 on NovaSeq6000; antibody tags use NextSeq550 Read1=38/Read2=39. Cell
barcodes are parsed from Read1, while antibody identity and UMI are extracted
from Read2. The earlier three-cell control uses MiSeq 2×150 and is kept separate
from the patient-run plan. Exact per-cycle barcode spans and complete terminal
primer geometry remain unassigned. The authors’ final revision (release 1.2)
trims the published tag handles before assigning the eight-base antibody
identity to bases 6–13 of the retained fragment. Bases 1–5 and 14–18
make up its UMI. The V1 cell parser takes two eight-base pieces from the
ends of the trimmed Read 1 barcode region. These are software positions
after trimming. The paper describes a minimum UMI base quality of Q20,
while the release’s example configuration sets Q15. The exact patient
configuration remains open.
[Final analysis release](https://github.com/AbateLab/DAb-seq/tree/d6502b3b5c3634ce6f004d140c72d12c2e4e791f)

Deferred: detailed protocol V2 chemistry; historical AML V1 guide and complete
bead barcode/primer design; all source primer pools and patient index assignment;
final-library/primer-coordinate reconstruction; complete original/linked-source
inventory and independent review. This is a capped source pass, not accepted
absence evidence or a finished protocol. Catalogue status remains notes.

## Lineage

The published Results explicitly states that DAb-seq modifies Tapestri to support
**Abseq**, its own reference 23 (Shahi et al. 2017). This is a source-qualified
Abseq → DAb-seq edge for antibody-DNA measurement and joint droplet capture,
not inheritance of Abseq's thiol conjugation or clonal randomer barcode recipe:
DAb-seq supplies different click chemistry and a commercial bead-PCR workflow.
Mission Bio AML V1 is another explicit platform/component parent whose historical
original remains deferred. No RNA branch is implied by the multiomic label.


## Public preparation view, 2026-10-30

The public representation is **published_instance** for the selected patient preparation, with anonymous technical slots rather than assigned patient/barcode identities. Actual first-stage cell/lysis encapsulation precedes protease incubation/inactivation. A second module encapsulates lysed-cell droplets with the barcoding supplies. That emulsion is distributed into eight source PCRtubes, each with UV primer release and20cycle amplification; the tubes are pooled as four pairs before independent recoveries. Namesp1a/p1b throughp4a/p4b describe pair membership only, not actual tube labels or eight cells. Continuous emulsion phase stays in the physical transfer/distribution interfaces. Each of four recoveries retains both DNAbead and antibody-supernatant fractions, so there are eight subsequent library contributions. The full workflow stays available in a labelled expandable section; no all-eight pool/split or false joint DNA/antibody assay pool is substituted.

Prepared antibodyconjugates are source inputs with whole residualadduct geometry unassembled. Actual Fcblock, dextransulfate, salmonDNA and PBS/FBS supplies remain separate from catalytic roles. Named source lysis/barcoding/LibraryMix components are views of the same actual supplies, not duplicate new stocks or an imported historical kit recipe. Source thermal programs are explicit. The captureprobe is added before95Cdenaturation/snapcool and reused as a copresent reagent at hybridization. Probe biotin/3C6, RUNX1_4/site specificity, sourcePSorders and one5+5splitUMI around the antibodybarcode remain preserved. The reversepool omission is explicit; the remaining whole reversepool and full beadbarcode handles are unexpanded in this capped model, not declared missing.

Source DNA eluate is30uL, but the PCRtemplate is4ng in15uLwater: the consumed eluate volume is **unassigned**, not automatically15uL. Antibody template is explicitly15uL of30uL bead suspension, leaving an untransferred15uL class. DNA10cycles and antibody20cycles remain separate; both produce12uL eluates, with final BioAnalyzer/Qubit material selected separately. Sequencing contribution interfaces include actual source20percentPhiX, unassigned fraction convention/doses, and final loading/untransferred mixture stocks. Run-grouping of technical/patient libraries remains unassigned. DNA uses NovaSeq2x150, antibody NextSeq38/39; eight graph sequencing terminals are **contributions**, not a claim of eight independent runs. Printed Index1 examples are reference orders, not sample assignments; actual index-family members remain unknown in graph states.

Two selected published originals: mainPMC7952600Methods138–176 and MOESM1Tables1/2/6, with actualTable2PDFp15/Table6p19 inspected in this pass. Local detailedprotocolV2/vendor/preprint bodies were not read or substituted; existing deferred source obligations remain. The source gap is whole intermediate geometry and further curation, not confirmed missing disclosure.

Source investigation closed before implementation; mandatory scrapers ran during the
read-only preflight. Literal curator source inventories include the stated technical
slot/pair counts, not graph-enumerated automatic coverage. Normal gates, source
transcription, physical-fate checks and full workflow rendering pass with unresolved
chemistry visible. No sequence-exact final product, assay performance, full independent
source audit or accepted missing-information claim is asserted.

## Library-PCR precursor scope

The published recovery Methods (PMC7952600 JATS line 164) distinguish
the DNA panel eluate from the captured antibody preparation. Both
library PCRs now reference their selected native aliquots. The printed
antibody P7 example has a checked 19-base terminal footprint on the
representative complementary tag strand. The capture probe overlaps
that region, and the primer view shows the conditional landing after
denaturation. Exact opposing primer sites, selected index members and
complete products remain unassigned.

## Library source verification and visibility

The published Table 1 RUNX1_4 oligo and Table 2 antibody-tag sequences
were already present in the joint-PCR and capture reaction diagrams.
A collapsed workflow hid those diagrams from the visible-sequence check.
The preparation now opens by default and remains collapsible.

The defining paper's detailed protocol (printed Version 2, DOI
10.17504/protocols.io.bn4ymgxw) was reviewed at steps 26–40. The
document confirms physical separation of genomic and antibody material,
the complementary capture probe, distinct P7 families and library PCR
cycle counts, and the custom Read 1 primer. The attached Mission Bio PDF
is named `Tapestri Single-Cell DNA AML User Guide PN_3354A1.pdf` in the
protocol's metadata but prints **PN 3354 C1** on p. 2. C1 steps 6 and
7 were inspected for the scope of the delegated cleanup and library
operations. The mismatch leaves the intended A1 guide unresolved.
The model uses the defining article, Tables 1/2/6 and explicit DAb-seq
modifications for the reactions shown. No public sequencing reads
were sampled.
[Detailed protocol, Version 2](https://doi.org/10.17504/protocols.io.bn4ymgxw)
[Linked Mission Bio guide body](https://content.protocols.io/public/42873d4a470fa94e903d34a732cf78eb92a5c469a7639700912c714a2598d1a8/cpnjbg3hp.pdf)

## Antibody-library capture cleanup

The published Methods (PMC7952600, PDF lines 1549–1556) and detailed
protocol steps 30–33 distinguish capture on prewashed streptavidin beads,
magnetic isolation, and PBS washing. The workflow now tracks the removed
unbound liquid and the later PBS washes separately. The resuspended
bead-bound antibody products feed library PCR, and the recovered DNA
panel follows its own branch.
[Defining paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7952600/)

## Recovery from paired barcoding emulsions

The published library preparation Methods (PMC7952600 JATS line 164)
place Mission Bio Extraction Agent treatment before water addition and
aqueous transfer to a fresh LoBind tube. The schematic follows those
two operations for each recovery pair. Both classes of barcoded product
enter the AMPure size split in the transferred aqueous fraction. The
material left in the extraction tube has unassigned composition.

### DNA-panel quantification before indexing

The detailed DAb-seq protocol v2, step 27, elutes the recovered DNA panel
in 30 µL water and measures barcoded DNA using Qubit before library PCR.
The published Methods specify 4 ng of barcoded product for each DNA
indexing reaction. Each recovery pair now separates the pre-PCR Qubit
aliquot from the DNA stock used for this allocation. The later
post-indexing library QC remains a distinct operation.
[Detailed protocol v2, step 27](https://doi.org/10.17504/protocols.io.bn4ymgxw)

### Antibody P7 contact in the library PCR

The captured complementary tag goes into the antibody PCR as part of the
selected bead suspension. All four printed antibody P7 members have the same
19-base terminal footprint on that strand. The PCR view checks the footprint
against the selected template after denaturation. The capture probe overlaps
the site before heating. Its occupancy during PCR, the opposing P5 contact,
and the selected index member remain open.
[Published Methods and Supplementary Table 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC7952600/)

## Genomic panel ends (2026-12-20)

🟢 Supplementary Table 1 (MOESM1 p. with "DNA panel primer sequences")
prints every forward and reverse panel primer and states one reverse-primer
5′ adapter, `GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG`, not repeated in the rows.
🟡 Computed: that adapter is the Nextera S7 handle followed by the mosaic end.
The DNA library PCR uses "Nextera P7 primers (N7XX)" (Methods), so the N7XX
S7 arm pairs with the adapter complement carried by every panel amplicon;
the model now draws this contact on a representative RUNX1_3 amplicon
(forward `AGTGGGCTCCATCTGGTAC*T*T*A`, reverse `CCACAATAGGACATCGGCAGAAA`).
The Methods state that the RUNX1_4 reverse primer was removed from the pool
so that the RUNX1_4 forward primer captures the antibody tags; the page now
says this instead of calling the panel unresolved. 🔴 Mission Bio does not
print the Tapestri V1 bead handle and cell-barcode oligo that the custom P5
primer binds, and the paper does not map P5/N7XX index members to patient
libraries; those stay labelled placeholders.
