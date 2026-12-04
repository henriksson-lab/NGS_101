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
The figure covers only a local RNA joining reaction.

## Sequencing acquisition

The 2018 associated manuscript’s “High-throughput sequencing” section
(PMC5935523, text line 261) reports pooled barcoded libraries run on an
Illumina NextSeq in high-output mode with the custom primer s1115. Its
“Analysis of sequencing reads derived from cDNA” section (lines 282–286)
assigns the first 15 bases to in-line identifiers and places the RNA
start at base 16. The private page now shows these intervals as part of
the transcript read. Total cycles, the separate library index
acquisition and s1115 placement on the final library remain open.
[Associated author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC5935523/)
