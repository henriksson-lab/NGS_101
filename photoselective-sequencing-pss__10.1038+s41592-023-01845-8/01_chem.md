# Photoselective sequencing: source components

Mangiameli et al. (2023), **Photoselective sequencing: microscopically guided genomic measurements with subcellular resolution**, DOI10.1038/s41592-023-01845-8.

## Source scope and actual access limit

🟢 Published Nature main HTML identity/abstract inspected: the received page offers subscription access rather than the core Methods. Published Supplementary Information MOESM1 inspected: original p2 oligo table, ExtendedDataFig1A caption, Methods156–405 selected transposase purification, photoselection and blocking-control sections. Two originals, third reserved; source investigation closed. Mandatory scraper ran. The automatically attempted 2022 preprint is superseded and unused. This is not a full source or missing-information audit.

## Positive preparation boundary

🟢 The published abstract describes an in-situ photocaged genomic fragment library and ROI illumination that selects sequencing-competent material. SI PSS1/2 are photocleavable tagmentation adapters. PSS3 is a shortened, phosphorothioate-containing 5′-phosphorylated mosaic-end oligo ending in ddC. PSS4/5 and PSS6/7 are ligation handles and blocked splints; PSS8/9 are library-amplification primers. This preparation gates genomic fragments rather than RT-derived RNA/cDNA substrates. SI distinguishes unbiased cell libraries and chromatin-accessibility libraries in tissues; the core recipe that establishes each route is still needed.

## Verbatim whole orderings, SI p2

🟢 PSS1: `/5Alex546N//iSpPC/TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG`.
PSS2: `/5Alex546N//iSpPC/GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG`.
PSS3: `/5phos/C*T*G*T*C*T*C*T*T*A*T*A*C*A*/3ddC/`.
PSS4: `AATGATACGGCGACCACCGAGATCTACACCTCTCTAT`.
PSS5-indN: `CAAGCAGAAGACGGCATACGAGATBBBBBBBBCGACTGACTCT`.
PSS6: `TGCCGACGAATAGAGAGGTGTAG/3ddC/`.
PSS7: `CCCACGAGACAGAGTCAGTCG/3ddC/`.
PSS8: `AATGATACGGCGACCACCGAGAT`.
PSS9: `CAAGCAGAAGACGGCATACGAGAT`.

🟢 The caption defines B as a known eight-base sample barcode, rather than an IUPAC exclusion class. It directs readers to SupplementaryTable2 for the full set of indexed P7 adapters. That workbook is downloaded but uninspected; no individual index is selected. Terminal `/3ddC/` is an additional modified C nucleotide, retained in the molecular inventory. The first fourteen bases of PSS3 carry the printed phosphorothioate marks; the terminal ddC is the fifteenth paired base.

🟡 Local Scene pairing aligns the fifteen-base modified short strand to the source PSS1 or PSS2 mosaic-end suffix. This is an inventory pairing, not proof of loaded-transposase stoichiometry, insertion chemistry, optical yield or full ligation geometry. The separate `ligation_interface()` helper pairs the source PSS6/PSS7 splint arms to cleaved PSS1/PSS2 handles and PSS4/PSS5 tails: 9+14 or 10+11 paired bases, respectively. It computes an adjacent nick without constructing a sealed product. The final modified ddC is retained outside the asserted paired arms; upstream adapter-prefix/barcode portions are explicitly unpaired in this local view, and no complete fraying/conformation is asserted. Source handles are imported from canonical sequence constants only after whole source-ordering fixtures.

## Open scope

Actual published core Methods/PDF is needed for ordered preparation, enzyme/reagent allocations, end handling and physical fractions. Therefore no whole protocol graph or sequencing-ready product is invented. Exact barcode workbook, whole sealed library/read layout, linked originals and kit details remain unreviewed, not confirmed absent. The blocking controls in SI357–405 are distinct analytical experiments and are not silently substituted for the production recipe. A private component helper and source-ordering tests accompany these notes.

## Bounded amplification handoff review — 2026-12-03

The final *Nature Methods* version of record was recovered from the author-lab archive. Its “Library amplification and quantification” section distinguishes the initially amplified library, aliquots used for analytical qPCR, and continuation of the original partially amplified library at the resulting cycle count. The private model follows the original tube through continued amplification and final AMPure recovery. The analytical aliquots terminate in QC. Exact PSS8/PSS9 contacts are computed on a selected already-amplified duplex carrying both adapter arms. The insert and sample index remain symbolic. [Defining version of record](https://haiqichenlab.github.io/pubpdfs/PSS.pdf)

The published “Adapter ligation” paragraph introduces PSS4/PSS5 and PSS6/PSS7, then uses ISS4, ISS5 and ISS6 in its reagent additions. The private preview starts at the separately stated amplification subsection with PSS8/PSS9 and makes no interpretation of the ISS assignments. Whole upstream preparation, exact sample-index selection and read placement remain open.

## Standard Nextera read placement

🟢 The published Sequencing Methods specify NextSeq 500 with 60-cycle
Read 1, 60-cycle Read 2 and 20-cycle Index 1 and standard Nextera primers.
Published Supplementary Table 2 (MOESM4) lists 40 distinct eight-base
PSS5 indexes between the same P7 and ligation-tail sequences.

🟡 On the modeled recovered duplex, Read 1 and Read 2 enter the genomic
insert from opposite ends. The Index 1 primer first reads the 11-base
PSS5 tail-derived region, then the barcode at cycles 12–19. The sample
assignment remains unverified. The cited Buenrostro et al. 2015 Basic
Protocol, amplification section, confirms the analytical qPCR and
continuation of the original library as the inherited principle. The
PSS source supplies its own oligos and cycle-count criterion.
[ATAC-seq predecessor, Basic Protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC4374986/)

The original PSS study lists PRJNA938491 for cultured cells and PRJNA938180
for mouse brain. No public sequencing reads were sampled. The whole
upstream preparation and remaining cited procedural sources are open.

## Initial production amplification

For the selected mouse-brain chromatin library, the published
*Adapter ligation* and *Library amplification and quantification*
sections transfer the 20 µl recovered ligation eluate into the
PSS8/PSS9 amplification mix. The initial reaction includes a gap-fill
stage and five PCR cycles. The schematic now shows that physical
input, the partial amplicon it yields, and the later continuation
with the same production reagent contributions. The analytical
qPCR aliquots remain separate.

The exact opening contacts on the pre-fill-in strands are still
unassigned. Figures 1a and Extended Data 1a and the oligo table
support the intended adapter roles. The main Methods’ ISS labels
leave the actual secondary-adapter and splint additions unresolved.
The verified two-contact geometry applies to the selected
partially amplified duplex. [Published version of record](https://haiqichenlab.github.io/pubpdfs/PSS.pdf)

The published “Library amplification and quantification” section assigns PSS8, PSS9, SYBR Green and master mix to two analytical replicates. The graph derives the additional cycle count from those reactions and passes only the measurement to production PCR.

### Analytical aliquots after final cleanup

Published Methods, Library quantification, specifies KAPA Library Quantification Kit 0796020400 and a separate Bioanalyzer sizing measurement after final AMPure cleanup. The qPCR and sizing samples are separate from the stock supplied to the NextSeq 500. The early amplification-cycle assay is a different step. [Published Methods](https://haiqichenlab.github.io/pubpdfs/PSS.pdf)

Published Supplementary Table 2 names the indexed P7 ligation-adapter
variants PSS5-ind1 onward and records the full oligo order and barcode in
separate columns. The ligation Methods use ISS5 in the indexed addition.
The worksheet supports the conditional PSS5 family assignment. The
specimen-to-variant assignment remains open. [Published oligo workbook](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41592-023-01845-8/MediaObjects/41592_2023_1845_MOESM4_ESM.xlsx)

## Restoration review — 2026-12-20

🟢 Re-read the author-archived version of record: Results lines 164–185 with the Fig. 1a legend, and the Methods from Anneal adapters through Sequencing (text lines 1572–1760). Also read Extended Data Table 1, Supplementary Tables 1 and 2, and the delegated amplification protocol (Buenrostro et al. 2015, *Curr. Protoc. Mol. Biol.* 109:21.29, PMC4374986). The Results state that 405 nm light cleaves the photocleavable linker, releasing the fluorophore and revealing a 5′ phosphate. Only fragments with that phosphate accept the splinted secondary adapters.

🟡 The graph now starts at the fixed, permeabilized brain section and models these steps in order:

- PSS1/PSS2/PSS3 annealing. PSS3 pairs mosaic-end bases 5–19 and has a 3′ ddC.
- In situ Tn5 transfer, keeping both nine-base gaps (`compact_gapped_duplex`).
- Photocleavage of the transferred strands to 5′-phosphate ends.
- Proteinase K release and column recovery.
- The existing splinted ligation.

The 72 °C hold now gives the full-length gap-filled duplex. It displaces the blocked PSS3 and extends each recessed 3′ end across the gap, the mosaic end, the handle and the ligated adapter. Insert bases and the fraction of same-adapter end classes stay unassigned.

🟡 Buenrostro 2015 supplies the pre-extension, the five pre-cycles and the qPCR side reaction. PSS states its own exceptions: PSS8/PSS9 primers, 72 °C annealing, a 25–30 % fluorescence threshold and 1.2× AMPure instead of MinElute.

⚠️ Published discrepancy: the Adapter ligation paragraph names adapters PSS4/PSS5 and splints PSS6/PSS7. The annealing mix in the same paragraph lists ISS4, ISS5 and ISS6, and indexed ISS5 is added per sample. The model uses the four Extended Data Table 1 oligos. Which ISS label denotes PSS7 is not stated. This is declared as a `SourceDiscrepancy` and shown on the page.

🔴 Supplementary Table 1 has no index column, and Table 2 lists only the indexed PSS5 orders. The sample-to-index assignment is therefore an open value; the eight-base barcode stays a placeholder.

Graph items: `selected_uncaging_and_native_ends` and `iss_stock_mapping` are covered as `modelled`, and `selected_pss5` as `excluded`. The page carries the finished-schematic marker, and the readout follows the workflow. The in-house Tn5 purification reference (Picelli et al. 2014) concerns enzyme supply only and was not read.

## Publisher version — 2026-12-21

🟢 The publisher's final PDF (Nature Methods 20:686–694, May 2023, online 27 April 2023) was supplied as a user browser download. Its text was compared word by word with the author-archived version of record used above: the two are identical apart from the online date (“xx xx xxxx” in the archived copy) and journal page furniture. The user-downloaded Supplementary Information (MOESM1) and oligo workbook (MOESM4) are byte-identical to the cached copies. Every modelled value therefore stands as the publisher version; no new published discrepancy was found. The specimen-to-PSS5 index assignment remains an open value.
