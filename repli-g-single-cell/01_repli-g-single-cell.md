# REPLI-g Single Cell

## Defining source

🟢 QIAGEN, *REPLI-g Single Cell Handbook* (October 2012; original PDF mirrored by a reagent supplier), Introduction pp. 6–7 and *Amplification of Genomic DNA from Single Cells* pp. 12–14.

🟢 QIAGEN [RG35, August 2014](https://www.qiagen.com/en-US/resources/download/Protocols/rg35-nextera-ngs-library-preparation-from-dna-cdna-amplified-with-repli-g-kits), pp. 1–4, names the REPLI-g Single Cell Kit (cat. 150343/150345), Nextera DNA Sample Preparation Kit and Nextera Index Kit. The depicted library route follows this revision. The November 2018 opening names the Advanced DNA Single Cell kit.

🟢 Illumina [*Nextera DNA Sample Preparation Guide*](https://www.readkong.com/page/sample-preparation-guide-7498924), Part 15027987 Rev B, October 2012, pp. 21–22, 25–35 and 39. The guide supplies the tagmentation conditions, PCR setup, post-PCR cleanup and two 8-base index regions. Illumina’s [Nextera adapter and primer sequence table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Nextera_Illumina-Sequences.htm) supplies the fixed oligo sequences used in the model.

## Molecular workflow

🟢 A single cell is lysed, genomic DNA is denatured and the reaction is neutralized. Single-cell protocol pp. 12–14 (handbook text lines 541–655, steps 1–13): 4 µl cells in PBS plus 3 µl Buffer D2 (33 µl reconstituted Buffer DLB + 3 µl 1 M DTT per 12 reactions), 10 min at 65 °C; 3 µl Stop Solution, ice; 40 µl master mix (9 µl H2O sc, 29 µl REPLI-g sc Reaction Buffer, 2 µl REPLI-g sc DNA Polymerase) to the 10 µl denatured DNA; 8 h at 30 °C; polymerase inactivation 3 min at 65 °C. The handbook does not say which kit component carries the primers, nor that Buffer D2 is alkaline; the graph shows each step without a pH claim. The 2012 handbook pp. 6–7 names exonuclease-resistant primers and phi29 DNA polymerase for multiple-displacement amplification. The 2012 handbook does not specify the primers' bases, length, modifications or exact formulation (a current product-page "random hexamer" description is not an on-disk original and is not used).

🟢 The handbook cites Dean et al. 2002, whose original [PNAS Methods](https://doi.org/10.1073/pnas.082089499) prints the degenerate protected predecessor pattern `5′-NpNpNpNpsNpsN-3′`. That predecessor pattern does not establish the protection positions or formulation of the QIAGEN kit primer. 🟡 Since the 2026-12-20 unresolved-primer round the page draws this cited random hexamer (`NNNN*N*N`) as an INFERRED stand-in for the kit primer, scoped to the cited MDA method; QIAGEN does not print the kit primer, so the exact kit bases, protection positions and carrying component are still not disclosed by the manufacturer.

🟢 The same 2012 QIAGEN handbook, single-cell protocol p. 12, explicitly reports high-molecular-weight DNA in no-template controls from random extension of primer dimers. The graph shows this parallel control artifact as discarded material. DNA outside the library aliquot may be stored as a separate portion.

## RG35 Nextera library preparation

1. 🟢 Quantify amplified double-stranded DNA and dilute in nuclease-free water to 2.5 ng/µL. Use 20 µL (50 ng) directly for tagmentation, without purifying the MDA product first.
2. 🟢 Add 25 µL TD buffer and 5 µL TDE1. Incubate at 55 °C for 5 minutes. The schematic shows a representative fragment with an S5/mosaic-end arm and an S7/mosaic-end arm; the genomic sequence and other fragment classes remain unassigned.
3. 🟢 Purify the tagmented DNA with MinElute and elute in 25 µL, as specified by RG35. RG35 also allows the historical Illumina/Zymo cleanup as an alternative.
4. 🟢 Combine purified tagmented DNA with N5XX and N7XX indexing primers, Nextera PCR Master Mix and PCR Primer Cocktail. The Rev B program starts with 3 minutes at 72 °C, followed by 30 seconds at 98 °C and five cycles of 10 seconds at 98 °C, 30 seconds at 63 °C and 3 minutes at 72 °C. 🟡 The model shows the initial 72 °C step filling the staggered gaps; the fixed 3′ S5/S7 primer tracts then bind opposite strands and the primer tails install P5/P7 and the two 8-base indexes.
5. 🟢 Purify with AMPure XP. RG35 sizes the library on a DNA Chip 7500, quantifies by qPCR and directs dilution for MiSeq sequencing. The original does not choose a read length, run mode or a particular i5/i7 pair. The post-PCR bead volume depends on the run option described in the cited guide.

QIAGEN does not print the REPLI-g sc MDA primer bases, modifications or carrying component; the page uses the Dean et al. 2002 hexamer as a labelled inference. Illumina does not print the oligo sequences of the Nextera PCR Primer Cocktail (PPC); the model records this as a PCR primer exception, with the N5XX/N7XX families carrying the drawn contacts. The complete historical MinElute cleanup directions and additional handbook revisions remain in the source review.

## Review trail

2026-10-17 bounded pass (round breadth-first-16): re-read handbook Introduction/Principle lines 224–315 and single-cell protocol lines 477–640; added Buffer D2/65 °C, Stop Solution neutralization, master-mix components, 8 h/30 °C and 65 °C/3 min inactivation to the graph; removed unsupported "alkaline" and "proprietary random hexamers" wording from the page summary. Current 2024 handbook route still redirects to a QIAGEN search page; full 2014 RG35 and October 2012 Illumina Nextera guide remain unread.

2026-10-19 native-graph migration (bounded, 1 original): re-read the 2012 handbook lines 1–6, 224–315 and 477–655. Removed the queued `batch_ngs.nextera_library` endpoint (dual 8-base indexes, canonical arms, 2 × 150 run plan). The module now owns the MDA graph, an explicit aliquot/stored-remainder split (steps 11–12) and an unresolved library-preparation boundary naming the unavailable August 2014 RG35 and Nextera 15027987 Rev B originals.

2026-10-19 independent implementation review (bounded, same original; lines 1–30, 224–330, 470–660 and reference/footer lines 1178, 1320): step order, volumes, temperatures and times confirmed. Corrections: step 11 storage is conditional ("if not being used directly"), so the stored portion is no longer described as "the rest"; the no-template-control extension now uses the same reaction buffer as the sample reaction; RG35 kit-listing statements re-marked 🟡 because neither RG35 revision was read; protocol line range corrected; self-test now checks that primer-dimer and stored material never reach the library.

2026-12-03 visible-sequence review. Recovered and read the full August 2014 RG35 and its cited Nextera Rev B sections. The explicit tagmentation, MinElute, initial extension, indexing PCR and AMPure steps replace the former unresolved library boundary.
