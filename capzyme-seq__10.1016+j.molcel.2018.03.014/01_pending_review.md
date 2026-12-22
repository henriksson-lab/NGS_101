# CapZyme-Seq

The [2018 defining article](https://doi.org/10.1016/j.molcel.2018.03.014)
assigns i107 to RNA processed by NudC or Rai1. The private preview draws
the 5′ ligation on one recovered in vitro transcript with a 5′
monophosphate. The original Table S1 prints the i107 order, which also
appears in the authors’ 2020 companion protocol. Its AGUC treatment barcode occupies read bases 1–4,
the 11-base random molecular tag occupies bases 5–15, and the original
RNA start follows at base 16. The molecular tag is distinct from other
indexes used during sequencing library preparation.

The cached 2018 original is the PMC author manuscript (NIHMS952835) of the
published article. It supports the i107 treatment assignment and read
intervals. The native reverse-transcription and amplification geometry is
drawn as a labelled inference (see the 2026-12-20 review below). The graph follows the selected RNA joining and library steps.

## Sequencing acquisition

The 2018 associated manuscript’s “High-throughput sequencing” section
(PMC5935523, text line 261) reports pooled barcoded libraries run on an
Illumina NextSeq in high-output mode with the custom primer s1115. Its
“Analysis of sequencing reads derived from cDNA” section (lines 282–286)
assigns the first 15 bases to in-line identifiers and places the RNA
start at base 16. The private page now shows these intervals as part of
the transcript read. Total cycles and separate library-index acquisition remain open.
[Associated author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC5935523/)


## s1115 contact at the i107-derived read start

The original Table S1 prints the RP1 and s1115 orders.
The calculated reference uses RP1 followed by the copied
remainder of the i107 constant arm. The s1115 primer pairs across
that continuation and reads the treatment barcode first, followed by
the molecular tag and transcript. The reference leaves the native
s128A contact, complete study amplicon and index acquisition open.
[Original Table S1](https://www.ebi.ac.uk/biostudies/files/S-EPMC5935523/NIHMS952835-supplement-3.xlsx)

### In vitro RNA-to-library handoff

The 2018 associated manuscript describes pooling the four independently ligated treatment reactions before RNA PAGE, recovering approximately 150 nt RNA, and copying it with s128A. RNase H treatment and cDNA PAGE precede indexed emulsion PCR, DNA recovery, and high-output NextSeq sequencing with s1115. The graph follows these physical operations and shows the copied i107 interval. The occupied s128A landing on the RNA and exact full PCR products remain open.

### RT preparation and transfer into emulsion PCR

The associated Methods heat and cool the recovered ligated RNA with
s128A before adding the SuperScript III mix. After gel recovery, the
cDNA is diluted, and a 2 µL aliquot enters emulsion PCR. The schematic
now tracks those handoffs and retains the untransferred cDNA stock.
The Methods identify PRJNA411835 as the sequencing deposit. The
specific in vitro library run and acquired cycle count remain
unassigned. No reads were sampled.
[Associated manuscript, cDNA synthesis and amplification](https://pmc.ncbi.nlm.nih.gov/articles/PMC5935523/) ·
[Study BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA411835)

The original Table S1 prints i107, s128A, RP1, RPI1 and s1115 in rows
3–10. On the inferred full-copy path, RP1 pairs to the copied i107 arm
and copies through s128A. RPI1 then pairs to the 21-base complement
of s128A. Its bold six-base sample index is distinct from the treatment
barcode within Read 1. The displayed RPI1 member represents the published
example. Sample assignment, native occupancy and the historical Micellula
revision remain open. [Original Table S1](https://www.ebi.ac.uk/biostudies/files/S-EPMC5935523/NIHMS952835-supplement-3.xlsx)

## Independent archived measurement of endogenous small RNA

The associated Methods distinguish the in vitro reference preparation
from the endogenous small-RNA library. The methods state that the latter
uses a pooled sRNA priming stock specific to that independent assay.
Archive experiment SRX3503642 identifies its replicate 1 as a single-end
NextSeq 550 run. SRR6410526 contains one populated field with mean length
79.74 bases and standard deviation 0.48. The other field is empty. This
record describes an independent analytical measurement and leaves the
illustrated reference library's cycles and acquired index roles open.
[Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC5935523/),
[Run metadata](https://www.ncbi.nlm.nih.gov/sra/SRR6410526)

## Source review and publication readiness (2026-12-20)

🟢 The two remaining author-manuscript supplements were fetched from the
official EBI BioStudies archive (S-EPMC5935523; the PMC copies are behind a
download gate). Supplement 1 holds Figures S1–S6 and their legends
(promoter-sequence analyses and an RNA secondary-structure control); it adds
no library reagent. Supplement 2 is the CapZyme-Seq bench protocol. Its
sections 3–5 match the STAR Methods: the four barcoded 5′ adaptor ligations
(i105–i108) are pooled before urea PAGE, first-strand synthesis uses the RT
primer with SuperScript III followed by RNase H, and diluted cDNA (~10⁹
molecules/µl, 2 µl) enters a 20-cycle Phusion emulsion PCR with "Primer 1"
and "Primer 2". DNA is then isolated with the Micellula DNA Emulsion and
Purification Kit.

🟡 The Micellula kit (Chimerx 3600-02) forms and breaks the emulsion and
purifies DNA. It contributes no sequence. Under the 2026-12-20 user decision
on standard vendor chemistry, no exact historical revision is needed.

🟡 The s128A landing on the RNA and the RP1/RPI1 contacts remain labelled
inferences on the page. RPI1 (index CGTGAT) is the printed Table S1 example;
the index assigned to each sample stays open, as do the NextSeq cycle
count and index-read acquisition.

The `remaining_library` source item is covered and the selected i107
reference graph is publishable. Caveat: the Mol Cell version of record
(https://linkinghub.elsevier.com/retrieve/pii/S109727651830217X) refused
automated download (HTTP 403). The accepted author manuscript and its
supplements were used. No reads were sampled.
