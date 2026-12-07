# CapZyme-Seq

The [2018 defining article](https://doi.org/10.1016/j.molcel.2018.03.014)
assigns i107 to RNA processed by NudC or Rai1. The private preview draws
the 5′ ligation on one recovered in vitro transcript with a 5′
monophosphate. The exact i107 ordering comes from the authors’ [2020
companion protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC7384699/),
Key Resources Table. Its AGUC treatment barcode occupies read bases 1–4,
the 11-base random molecular tag occupies bases 5–15, and the original
RNA start follows at base 16. The molecular tag is distinct from other
indexes used during sequencing library preparation.

The cached 2018 original is the associated manuscript. It supports the
i107 treatment assignment and read intervals. The exact published Methods
and original Table S1, the other three preparation arms, and full
reverse-transcription and amplification geometry remain under review.
The reaction graph covers the local RNA joining reaction.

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

The published companion Key Resources table prints the RP1 and s1115
orders. The calculated reference uses RP1 followed by the copied
remainder of the i107 constant arm. The s1115 primer pairs across
that continuation and reads the treatment barcode first, followed by
the molecular tag and transcript. The reference leaves the native
s128A contact, complete study amplicon and index acquisition open.
[Published companion protocol, Key Resources Table](https://pmc.ncbi.nlm.nih.gov/articles/PMC7384699/)

### In vitro RNA-to-library handoff

The 2018 associated manuscript describes pooling the four independently ligated treatment reactions before RNA PAGE, recovering approximately 150 nt RNA, and copying it with s128A. RNase H treatment and cDNA PAGE precede indexed emulsion PCR, DNA recovery, and high-output NextSeq sequencing with s1115. The private graph now follows these physical operations to the sequencing endpoint. The companion reagent table supports the conditional RP1/i107 read contact. Its generic RT primer does not establish the original s128A binding or exact PCR products.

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

The i107 ordering remains exact to the published companion table.
Its use as the full order in the 2018 preparation is shown as inferred
until that study's own Table S1 is checked.

🟢 The transcript analytical route uses custom sequencing primer s1115. The private acquisition plan now checks its full conditional contact and the location of the i107 treatment barcode before the molecular tag and transcript interval.

The graph carries a conditional first-strand cDNA through RNase H
treatment, PAGE recovery and dilution. The companion RP1 3′ arm can
pair to the copied i107 interval on the retained emulsion-PCR input.
The native s128A landing, exact index primer and historical Micellula
kit revision remain open.
