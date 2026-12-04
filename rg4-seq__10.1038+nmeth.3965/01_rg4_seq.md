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
[Final article mirror](https://www.researchgate.net/publication/307441036_rG4-seq_reveals_widespread_formation_of_G-quadruplex_structures_in_the_human_transcriptome) · [Cited Protocol Exchange](https://doi.org/10.1038/protex.2016.060)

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

The indexing reaction starts with adapter-ligated single-stranded cDNA.
The two-site PCR diagram is a separate reference for its derived duplex.
It does not specify the occupied first-cycle geometry.

The incoming-strand detail now computes the Table 1 forward primer's local
contact on the ligated DNA5′ adapter. It retains the adapter's distal
sequence and blocked end and leaves the primer's 5′ tail unpaired. The
reverse site appears in the separate derived-duplex reference. This checks
pairing geometry for the selected strand, with actual occupancy unmeasured.

## First PCR extension, 2026-12-04

The Online Methods give the two PCR stocks after the denaturing gel recovery of ligated single-stranded cDNA. Supplementary Table 1 independently lists the complete oligo orders. The private PCR detail now follows a selected first extension to the RT-derived 5′ end of the original strand. This creates the reverse-primer binding site while preserving the original adapter’s distal N6 and C3 block and the first copy’s forward-primer 5′ tail. The input geometry still describes a single strand, and the extension detail represents a conditional full copy. Actual extension completion, study-specific index assignments and acquired index layout remain open. No reads were sampled. [Published Online Methods](https://www.researchgate.net/publication/307441036_rG4-seq_reveals_widespread_formation_of_G-quadruplex_structures_in_the_human_transcriptome) · [Published Supplementary Table 1](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.3965/MediaObjects/41592_2016_BFnmeth3965_MOESM356_ESM.xlsx)
