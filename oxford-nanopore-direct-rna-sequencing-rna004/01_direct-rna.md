# Oxford Nanopore Direct RNA Sequencing (SQK-RNA004)

## 1. What it is

SQK-RNA004 prepares native RNA for nanopore sequencing. The sequenced molecule is never converted into amplified DNA.

## 2. Sources and evidence

- 🟢 Oxford Nanopore, *Direct RNA sequencing (SQK-RNA004)*, DRS_9195_v4_revL_29June2026: https://nanoporetech.com/document/direct-rna-sequencing-sqk-rna004 (local `.txt` twin). Sections read: overview line 286; workflow table lines 296–316; kit contents lines 440–470; RCS note line 498; materials lines 504–519; library prep lines 585–900 (RTA ligation, RT, RNAClean XP cleanup, RLA ligation, WSB washes, REB elution).
- 🟢 Oxford Nanopore, *Chemistry Technical Document* CHTD_500_v1_revAV_24July2026, "Direct RNA Sequencing Kits" paragraph (lines 448–453 of the copy cached under the direct-cDNA sources).
- Garalde DR et al. *Highly parallel direct RNA sequencing on an array of nanopores.* Nature Methods 15:201–206 (2018). [doi:10.1038/nmeth.4577](https://doi.org/10.1038/nmeth.4577). This paper describes the earlier chemistry. It was not read in this pass and is not used for RNA004 facts.

## 3. Library preparation as specified (🟢 unless marked)

1. Input: 300 ng poly(A)-tailed RNA or 1 µg total RNA in 8 µl (line 389). Total RNA, or an enriched sample (poly(A) or ribo-depleted), is accepted (line 208).
2. RTA ligation (lines 625–706): RNA + NEBNext Quick Ligation Reaction Buffer + diluted RNA CS (RCS) or water + Murine RNase Inhibitor + RT Adapter (RTA) + T4 DNA Ligase (2M U/ml; Quick T4 Ligase not recommended, line 567); 15 µl, 10 min at room temperature.
3. RNA CS (RCS) is an optional control strand: yeast *S. cerevisiae* Enolase II, YHR174W (line 498). It is added to the RTA ligation mix (lines 592–654), so when used it goes through the library as a control molecule. This corrects an earlier note claim that RCS does not enter the sample library.
4. Reverse transcription (lines 711–742): water, dNTPs and 5x Induro RT buffer, then 2 µl Induro Reverse Transcriptase; 60 °C for 30 min, then 70 °C for 10 min. These reagents are added to the existing RTA ligation reaction. The RTA priming component is carried forward in the same reaction. The protocol lists RT as a required step and the only pause point (line 305). The technical document says that bypassing RT shortens the workflow but reduces output (line 453); it does not describe that as an option in this protocol.
5. Cleanup (lines 757–810): 72 µl Agencourt RNAClean XP beads, 70% ethanol washes, elution in 23 µl nuclease-free water.
6. RLA ligation (lines 820–846): RT-RNA + NEBNext Quick Ligation Reaction Buffer + RNA Ligation Adapter (RLA) + T4 DNA Ligase; 40 µl, 10 min at room temperature.
7. Cleanup (lines 855–900): 16 µl RNAClean XP beads, two 150 µl Wash Buffer (WSB) washes with resuspension (free-adapter removal), elution in 13 µl RNA Elution Buffer (REB).
8. 🟢 Only the RNA strand is sequenced. The complementary cDNA strand is not sequenced but improves output (line 286; tech doc line 452).

## 4. Poly(A) capture and adapter evidence

- 🟢 Oxford Nanopore’s same-kit [sequence-specific RNA004 guide](https://nanoporetech.com/resources/document-repository/document/direct-rna-sequencing-sequence-specific-sqk-rna004), DSS_9197_v4_revK_29June2026, “Designing oligos for a targeted reverse transcription adapter,” confirms that the standard supplied RTA ligates to RNA with a poly(A) tail. The printed oligos in that section are custom replacement orders. The commercial prep drawing shows a ten-base representative window of the native RNA’s adenine tract, with actual tail length unassigned.
- 🟡 The supplied RTA and RLA sequences, exact ligating ends and motor attachment remain unresolved. The [Chemistry Technical Document](https://nanoporetech.com/document/chemistry-technical-document), CHTD_500_v1_revAV_24July2026, §§5, 15 and 16, describes RNA004 poly(A) targeting and workflow. Section 15’s LA and RNA barcode adapter sequences identify other reagents.
- The local sequence scraper returned no candidate order. The commercial-junction source review remains open. No public sequencing reads were analyzed.

## 5. Molecular path

The RNA 3′ end is adapted first, so it is the end presented to the pore. The native RNA travels through the pore from 3′ toward 5′, while the cDNA strand serves as structural support.

The schematic uses an endogenous mammalian transcript as its input example.
The RLA ligation produces the regional motor-adapted RNA/cDNA state. The
final bead cleanup carries that molecular state into the sequencing library
while removing free adapter. The strand receiving RLA and the exact seal
remain unassigned.

## 6. Open questions

- RTA/RLA architecture and the junctions they form. The Garalde 2018 paper (earlier chemistry) and its supplement are deferred; they cannot be assumed to describe RNA004.
- Practical capture efficiency across the poly(A) tail lengths in a given total-RNA input.
