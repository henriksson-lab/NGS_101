# HydraPsiSeq: protection from uridine-directed chemical cleavage

Marchand et al., *Nucleic Acids Research* (2020), [doi:10.1093/nar/gkaa769](https://doi.org/10.1093/nar/gkaa769).

The current graph follows a selected yeast 18S cleavage fragment into the named
NEBNext small-RNA library workflow. A contemporary NEB E7300 guide supports the inferred
adapters, PCR arms and Read 1 contact. The actual kit revision, reagent stocks and index
member remain open.

## Source identity and actual reading

- `nar_gkaa769_PMC7641733.xml.txt` and corresponding PDF are the **published article**, not an accepted manuscript: source manifest records author-manuscript false and CC BY-NC. Inspected JATS Abstract 57; Introduction 65–69; Methods 87–107; Results 127–135; Discussion 197–211. Key molecular passage is 129.
- `nar_gkaa769_supp_gkaa769_supplemental_file.docx`: score description and Table S1, extracted text 1–45; Fig. S1 caption 43–45. The original embedded Fig. S1 (`word/media/image4.png`) was visually inspected, including the circled 3′ and 5′ phosphate products. Other supplementary figures were not systematically reviewed; the accidentally opened image11 calibration plot does not establish complete panel review.
- The full source-bundle primer scraper was run before reading and returned zero hits. This does not establish that no oligo table exists or that an extraction contains every visible base. No supplementary sequence table was declared inspected from an empty search.

## Molecular distinction and scope

🟢 HydraPsiSeq reads **protection from cleavage**, rather than a CMC-dependent reverse-transcription stop. Hydrazine attacks susceptible U residues and generates RNA abasic sites; aniline promotes backbone scission. Pseudouridine is comparatively resistant. The published schematic qualifies this as no **or very low** reactivity, so the local selected-U event is not a deterministic prediction for all RNA sites or a guarantee that every Ψ remains intact.

🟢 Consecutive β/δ elimination removes the selected residue: the upstream RNA ends at N−1 with 3′ phosphate and the downstream RNA starts at N+1 with 5′ phosphate. The original Fig. S1 explicitly shows ATP-free T4 PNK removing the former without removing the latter. The local `CleavageEvent` holds those distinct ends; it refuses to reinterpret the selected U-scission event as a Ψ-cleavage prediction. Variable flanks are placeholders, not a fabricated tRNA sequence or fixed cleavage probability.

Molecular fragments and released residue-derived products remain molecular material in the reaction mixture. They do not become physical waste merely because the U-containing RNA has been cleaved. The graph marks waste only at the source's ethanol/phase separations, and leaves the exact partition and quantitative recovery of small products unassigned.

## Published preparation

1. 🟢 Treat 50–300 ng RNA with 50% final hydrazine on ice for 30–60 min. Stop by NaOAc/Glycoblue ethanol precipitation, incubate 30 min at −80 °C, pellet and wash twice with 80% ethanol.
2. 🟢 Resuspend in 1 M aniline, pH 4.5; incubate in the dark for 15 min at 60 °C; ethanol-precipitate again.
3. 🟢 Dephosphorylate RNA 3′ ends with 10 U T4 PNK for 6 h at 37 °C in 100 mM Tris-HCl pH 6.5, 100 mM magnesium acetate and 5 mM β-mercaptoethanol. ATP-free operation and preservation of 5′ phosphate are explicit in Fig. S1. Heat-inactivate 20 min at 65 °C, extract with phenol/chloroform and ethanol-precipitate.
4. 🟢 The article names NEBNext Small RNA Library kit and manufacturer instructions, followed by BioAnalyzer/Qubit QC. It reports multiplexed HiSeq 1000 sequencing with 50-base single reads. The displayed kit-family assembly is inferred from the contemporary manufacturer guide described below.

## Readout and limitations

🟢 Reads beginning at N+1 report cleavage next to the original U position. Protected sites have a reduced end count, interpreted against neighboring U cleavages and calibration controls. This is a computational relation between mapped read ends and chemical sites, not a claim that the missing U is a deletion in an intact RNA molecule. The diagram distinguishes the compatible kit-family Read 1 contact from the actual loaded sequencing oligo and sample-sheet index.

The source distinguishes Uscore/PsiScore and documents normalization and calibration (Methods 105–107; supplemental score description). It also identifies false protection from residual structure and 5-modified U residues, plus unexpectedly cleavable non-U modified bases (Discussion 211). The local model does not implement a quantitative scoring algorithm, call every protected position Ψ or estimate occupancy without calibration.

## Ancestry and deferrals

The paper explicitly compares its protection score with RiboMethSeq (Introduction 65; Discussion 197; supplemental score description), with a different cleavage chemistry and a U-only scoring profile. Candidate `ribomethseq-illumina__10.1093+nar+gkw547` → HydraPsiSeq should therefore be scoped to the **inferred analytical protection-score strategy**, not inherited adapters, substrate chemistry or enzymes. The precise registered predecessor directory and its directly cited versions still need lineage review. Similar endpoint sequencing does not establish molecular derivation.

Deferred: identify the actual study kit revision and index; finish remaining supplement and linked-original review. Quantitative cleavage and scoring are outside this molecular schematic.


## Source-qualified public preparation, 2026-10-30

Two originals: published PMC7641733JATS RNAfragmentation/end-repair/library/sequencingMethods87–107; published gkaa769supplementalDOCX originalembeddedFigureS1image4andactualS1caption. Originalfigure/captionexplicitlysupportsN−1RNA3P/N+1RNA5P and ATP-freePNK3dephosphorylation. No historicalvendor/predecessor originalopened or modernkitrecipe inherited.

The graph retains hydrazine/aniline scission and ATP-freePNK3′dephosphorylation, while exposing actualhydrazine/aniline/Glycoblue/β-mercaptoethanol contributions separately from enzymes/conditions. Released residue-derived products remain molecular before actual ethanol/extraction separations; exact carrier/debris partition is unquantified. PublishedMethods explicitly converts recoveredRNA to a NEBNextSmallRNAkit DNA-library product; that actualfinishing interface is represented with kitcomponentpackaging/wholeoligos/RT/PCR/workups unassembled. The kitcollection is not an inventedpremix and no newer kitrecipe is inherited. ActualBioAnalyzerHighSensitivityDNA/Qubit material is selected as QC, followed by selected librarycontributions to the sourcemultiplexpool, otherlibraryinputwithunassignedidentities/counts, final loadingaliquot and untransferred library/poolstocks. PublishedHiSeq1000SE50/10–12pM is preserved. The local selectedU-event model does not predict Ψcleavage, conversion fractions or modification stoichiometry; calibration/scoring remains outside molecular validation.

Source30–60min hydrazinewindow and literalPNKbuffer concentrations are preserved without silently selecting an optimization condition or correcting100mMMgOAc. FigureS1describes relativeΨresistance and explicitly ATP-free3′phosphatase activity, not an absolute guarantee of noncleavage/protection. No new published discrepancy is asserted.

The normal graph publication gate passes for this source-qualified preparation,
with unknown kit geometry/states computed as unresolved. This does not establish
whole-library sequence, assay performance, purity or complete molecular validation.
No required source item was excluded or covered without evidence. Earlier prefix-only
notes describe history. Mandatory bundle scrapers ran during this capped pass; no
negative sequence-disclosure or complete linked-source audit is claimed.


## 2026-11-17 — visible U-base removal, strand scission and end repair

🟢 Re-read published PMC7641733 Methods87–101 and Results129/Fig1, plus the
published DOCX FigureS1 caption and actual embedded word/media/image4.png.
The original shows N−1 RNA3′P/N+1 RNA5′P and relative Ψ resistance; the caption
explicitly identifies ATP-free PNK3′phosphatase while retaining5′P. Mandatory
primer scraper rerun (zero hits is not an absence finding). Two originals in this
bounded pass; no current historical-kit-equivalence review was added.

Eight visible connected molecular steps now distinguish hydrazine base-ring
opening/abasic formation from later aniline β/δ backbone scission, and chemical
products from actual precipitation/extraction fractions. The selected U-site
reference uses unassigned flanks; it is not an invented biological RNA sequence,
quantitative cleavage map or deterministic Ψ-protection prediction. The exact
source end-state object supplies before/after PNK end chemistry.

The November pass retained the recovered RNA 3′-OH and 5′-phosphate classes and recorded QC, multiplexing and the reported loading contribution. Kit-specific adapter and PCR states were left open in that pass.

## Visible selected cleavage at yeast 18S U98

Visually checked defining PDF p. 5, Figure 1C and 1D. Both panels print
the yeast 18S reference bases under the cleavage profiles. The model
uses positions 89–105 marked on that axis, with thymine labels written
as uracil for RNA. It follows one selected event at unmodified U98,
upstream of Ψ106. The displayed window retains positions 89–97 and
99–105 across abasic-site formation, backbone scission, physical recovery,
and 3′ end repair. Distal fragment boundaries and cleavage fractions
remain unassigned.

The defining Library Preparation subsection delegates to NEB's instructions
without a catalog number or revision. The
[NEBNext Multiplex Small RNA Library Prep manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7300_e7330_e7560_e7580.pdf?rev=1924b6d968114d8290cb772f3d85f13c)
covers E7300/E7330/E7560/E7580 and documents RNA end requirements and adapter,
RT primer and index-primer variants (protocol and oligo appendix, pp. 8–17).
That currently posted revision cannot establish which historical stock, exact
oligos, or indexes this study used. The article's cited Trimmomatic and Bowtie2
methods are computational steps. The historical NEB kit assignment is still
open, so no public sequencing reads were sampled.

## Small-RNA adapter handoff

The defining “Library preparation” Methods name the NEBNext Small
RNA Library kit without a catalogue number. The contemporaneous
NEB family protocol (14 April 2020 export, steps 1–3) puts the
3′ adapter ligation first, then adds RT primer to suppress
ligation of free 3′ adapter in the subsequent 5′ ligation. The
model shows the inferred first ligation of a source 3′-OH fragment
and then the reference primer-annealing operation. It retains
other RNA and unbound reagents in the preparation. The study's
exact kit edition, adaptor orders, occupancies and later products
remain open. No reads were sampled.
[Contemporaneous NEB kit-family protocol](https://labettor.com/uploads/products/protocols/1023.pdf)

The NEB E7300 May 2018 oligo table prints complementary 3′ adapter and
SR RT-primer orders. The schematic uses that pair as a family reference
and carries the annealed primer through 5′ adapter ligation. The study's
exact kit edition and occupied adapter and PCR sites remain open.
[NEB E7300 v5.0 manual, oligo table](https://s3.amazonaws.com/pr-journal/77pfw26.pdf#page=20)

The ligation-ready view marks the 3′ hydroxyl on the recovered upstream
fragment after ATP-free PNK, with the rApp/amine-blocked NEB donor as the
conditional kit reference. The downstream fragment supplies the 5′ phosphate
at C99. A distal 3′ hydroxyl is required for that fragment to acquire both adapters.

## Inferred NEBNext library and readout

The May 2018 NEB E7300 v5.0 guide prints the 5′ SR RNA adaptor, the
adenylated and amine-blocked 3′ adaptor, SR RT primer, SR PCR primer and
six-base indexed primer family. The 3′ adapter and SR RT primer are exact
complements. The displayed 5′ adapter attaches to the downstream phosphate
at C99. The RT primer then extends through the RNA-derived interval and the
5′ adapter, providing the 21-base SR PCR primer contact. Extension supplies
P5 on one end and a copied RT-primer interval at the other. The indexing
primer binds over 20 bases to add P7 and a six-base sample index.

The full compatible Read 1 footprint ends at the copied 5′ adapter. It reads
straight into C99 in the selected yeast 18S example. The diagram and PCR
intermediates are inferred for the E7300 family preparation. The paper does
not assign the exact kit, i7 member, sequenced index cycles or loaded Read 1
order for this sample.
[NEB E7300 v5.0 manual, pp. 6–9 and 18](https://s3.amazonaws.com/pr-journal/77pfw26.pdf)

### RNA and library QC scope

The **RNA extraction** subsection reports NanoDrop and a PicoRNA Bioanalyzer chip for yeast RNA before library preparation. The **Library preparation and sequencing** subsection separately specifies a High Sensitivity DNA chip and Qubit 3.0 for finished DNA libraries. The DNA sizing and quantification aliquots remain distinct from the DNA contributed to sequencing. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7641733/)
