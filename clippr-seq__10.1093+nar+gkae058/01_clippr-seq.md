# CLiPPR-seq

Singh et al., *Global identification of mRNA-interacting circular RNAs by CLiPPR-Seq*, Nucleic Acids Research (2024), [10.1093/nar/gkae058](https://doi.org/10.1093/nar/gkae058).

## Selected evidence and limits

🟢 The PMC-hosted PDF is visibly the printed OUP/NAR 2024 published advance article, pages 1–14, with its original OUP download footer. This pass uses its Methods PDF-text lines 77–122, Results methodology page 4, and original Figure 1 page 5. The associated supplementary PDF page 1 is a table/figure role map. Original Table S8 workbook headers and whole entries were inspected in ZIP/XML: PCR/qPCR primers, LNA knockdown oligos, biotin-ASO validation reagents and reporter-construction oligos have separate roles. They are not assigned as Collibri sequencing adapters. The mandatory bundle scraper reported 675 sequence-like hits in four representations and skipped three large result tables by its size limit; those result tables were not read or used as chemistry evidence.

The earlier capped investigation is closed. A version bookkeeping mistake exposed the associated XML's first identity header after three selected originals: it identifies EMS194846/UKPMC author-manuscript metadata, whereas the PDF is visibly the published layout. This fourth conservative administrative identity exposure is recorded, not hidden as cap compliance. That pass used no XML chemistry and did not establish published/manuscript equivalence. The whole atom maps, kit adapter bodies and finishing geometry remain unassembled in this partial declaration. This is not an absence audit.

## What is selected

🟢 AMT crosslinking secures RNA-duplex associations before poly(A) capture. Photoreversal releases associated RNAs, and RNase R enriches the captured circular-RNA population. Untreated CLiPP is the paired control branch, not another method. βTC6 is the selected biological branch; HeLa and differentiated C2C12 are applications of the same preparation.

The abstract and Methods heading call this “proximity ligation.” Figure 1 and the executed overview describe AMT/UV crosslinking and photoreversal; this model does not turn that wording into a phosphodiester RNA–RNA junction or a sequenced chimeric partner join. Predicted partners are assigned by BLAST comparison with the control mRNA library and validation, not by a molecular partner barcode or joined paired read.

## Physical trace

🟢 AMT stock 1 mg/ml is diluted in DMEM/2× PBS to irradiation medium 20 µg/ml; cells incubate 37°C for 30 minutes, then receive two 7-minute 365-nm exposures on ice, 5 cm from the source. The selected conventional TRIzol isolation route includes DNase treatment and actual RNA quality/quantity allocations; magnetic isolation is an alternative, not silently merged.

🟢 Select 10 µg total RNA for NEBNext poly(A) magnetic isolation. The Results identifies oligo-dT bead capture. The published Methods subsection “Poly(A) RNA pulldown” names Oligo d(T)25 beads in the validation branch, and “Next generation sequencing experiment” names the same NEBNext isolation module in library production. The [NEB E7490 guide](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7490.pdf), version 11.0_2/24, identifies dT25 coupled to paramagnetic beads in its Description and Section 1. This corroborates the bead oligo identity; the study does not identify a manual revision. 🟡 The schematic shows a fully paired 25-base poly(A) interval as an illustration, with native tail length and occupancy unassigned. Validation-branch reaction volumes are kept separate from sequencing preparation. Nonselected RNA and residual support are physical fractions. RNA QC consumes actual allocations with amounts unassigned.

🟢 Irradiate captured RNA for 5 minutes for photoreversal. Methods prints “254 nM”; Figure 1 and Results print 254 nm UV. The model uses Figure 1's wavelength interpretation and preserves the literal Methods notation without calling it an author's error. The exact damage/crosslink reversal efficiency is unassigned.

🟢 Divide the de-crosslinked preparation into actual halves: RNase R treatment for CLiPPR and untreated CLiPP. RNA degradation products remain copresent until later workup; no instantaneous physical separation or perfectly pure circRNA is assumed. The paper delegates RNase R enrichment to [Panda and Gorospe, reference 20](https://doi.org/10.21769/BioProtoc.2775). Procedure C.2–C.5 gives a buffered RNase R digestion with RNase inhibitor, a 37 °C incubation for 30 minutes, and subsequent RNA cleanup. CLiPPR-seq does not independently report the digestion dose or confirm the predecessor cleanup kit. The predecessor’s later cDNA synthesis is part of its RT-PCR assay; CLiPPR-seq specifies Collibri for sequencing library construction.

🟢 Select 10 ng treated RNA and 25 ng untreated RNA for separate Collibri Stranded RNA libraries. The kit's actual supply inventory is represented with source-positive oligo, reverse-transcription/nucleotide classes; exact stock packaging, bodies and finishing reactions are unassembled. DNA ScreenTape/TapeStation QC and separate loading allocations precede NextSeq 550 single-end 150-base sequencing. No physical pooling is asserted. The [Collibri user guide MAN0017583](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0017583_Collibri_Stranded_RNA_Library_Prep_Kit_for_Illumina_UG.pdf), revision D.0, identifies adapter ligation to fragmented RNA before reverse transcription and indexing PCR (Chapter 2, pp. 21–27). The paper leaves the exact kit SKU, index selection and applicable manual revision unresolved, so this guide does not establish a study-specific oligo assignment.

## Open scope

Kit originals, reference 20 treatment details, original read-primer landing and full library molecules are unreviewed. Table S8 validation reagents are not merged into production. Crosslinking and RNase R enrichment do not prove exclusive direct interactions or complete removal of linear RNA. No barcode/UMI meaning is invented.

## Public preparation page

The source-qualified page now has a validated protocol graph with explicit source inventories and correctly typed QC allocations. It shows the source-supported preparation and read setup while retaining unresolved kit bodies, occupied molecular states and complete read geometry. Full workflow fractions and chemistry limitations remain visible in an expandable section. The publication gate does not establish a complete molecular reconstruction or an absence audit.


## Visible molecular walkthrough — 16 November 2026

🟢 Re-read the published NAR Methods for AMT/365nm crosslinking, selected TRIzol/DNase route,10µgpolyA capture,254nm photoreversal, RNaseR split and10ngtreated/25nguntreated Collibri libraries followed by NextSeq550SE150. The public page now leads with a connected shared workflow and separate treated/control molecular-class workflows.

🟡 Circular RNA is shown as a pre-existing closed backbone, not a circle made by AMT. Crosslinking preserves candidate RNA duplex associations; poly(A) capture uses the mRNA as the capture handle. Unknown tail and capture-oligo lengths remain role tokens. No complete occupied duplex, literal RNA body or phosphodiester partner ligation is manufactured. Photoreversal separates the associated molecules rather than concatenating their sequences. RNaseR enriches the treated branch without a claim of perfect circular specificity or absent digestion products.

The actual sequenced output is a cDNA library, not RNA directly fed into Illumina. Complete Collibri adapter/strand-marking/index structures and kit-internal reaction order remain unresolved. The untreated CLiPP comparison remains a separate preparation and computational partner-candidate analysis, not a physically joined paired-RNA read. Source graph and validation-completeness status remain unchanged.

## Release from the mRNA capture support

The published sequencing Methods places poly(A) RNA isolation before
RNA QC and UV photoreversal. The [NEB E7490 manual, sections 1.25–1.28](https://www.neb.com/-/media/nebus/files/manuals/manuale7490.pdf#page=3)
describes releasing RNA from the bead-linked oligo-dT and transferring
the eluate. The workflow now represents this inferred separation of the
capture duplex and follows its recovered RNA into QC. The study's
manual revision, production elution conditions and residual bead-bound
RNA remain open.

### Fragmentation before library construction

The study delegates its two library preparations to the Collibri
Stranded RNA kit. The kit-family guide describes RNase III fragmentation
and bead recovery before adapter hybridization. Both library branches
now show that reference order and their separate retained RNA
preparations. Historical kit revision, actual fragmentation conditions
and the downstream molecular geometry remain open.
[Collibri MAN0017583 Rev D.0, pp. 18–20](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0017583_Collibri_Stranded_RNA_Library_Prep_Kit_for_Illumina_UG.pdf#page=19)

## Collibri library assembly reference

The published library Methods name the Collibri stranded RNA kit for both
the 10 ng RNase R-treated sample and the 25 ng untreated sample. The
reference guide shows helper adapters hybridizing to the fragmented RNA,
directional ligation, SuperScript IV reverse transcription, bead recovery of
cDNA, indexing PCR with a paired primer mix, and recovery of amplified cDNA.
Both library branches show these steps as kit-reference inferences. The
helper adapters attach to fragment ends; the preparation does not ligate
the RNA interaction partners to each other. The exact study kit edition,
adapter contacts, index assignments and read-primer geometry remain open.
[Collibri MAN0017583 Rev. D.0, pp. 13 and 21–29](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0017583_Collibri_Stranded_RNA_Library_Prep_Kit_for_Illumina_UG.pdf#page=23)

Both Collibri library paths are now visible in the step-by-step view.
They show the named kit’s conditional first-strand cDNA, its recovery,
and the indexed duplex class downstream of PCR. The diagram keeps
the RNase R-treated and untreated inputs separate, and leaves their
native adapter orders, primer contacts and index choices unresolved.
