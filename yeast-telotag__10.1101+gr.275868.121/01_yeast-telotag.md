# Yeast TeloTag nanopore sequencing

## 1. What it is

Sholes TeloTag marks the physical end of each *S. cerevisiae* telomere with poly(A) and a recognizable oligo before Oxford Nanopore whole-genome library construction.

## 2. Sources read

- 🟢 Sholes et al. (2022), Genome Res 32:616, [doi:10.1101/gr.275868.121](https://doi.org/10.1101/gr.275868.121), PMC8997346. Final Methods in `$CHEM_DATA/sources/yeast-telotag__10.1101+gr.275868.121/gr.275868.121_PMC8997346.xml.txt`, "DNA molecular end tagging" lines 185–193 and "Nanopore library preparation and sequencing" lines 201–207, and `gr.275868.121_supp_supp_gr.275868.121_Supplemental_Material.pdf.txt`, Supplemental Table S5, lines 676–709; the PDF page was checked visually. (Earlier passes read identical copies under `sources/doi_10.1101+gr.275868.121/`; the 2026-10-17 fetch placed the article in the protocol's own source directory.)
- 🟡 Makarova et al. (2025), [doi:10.3389/fmolb.2025.1725112](https://doi.org/10.3389/fmolb.2025.1725112), comparison with later long-read methods.

## 3. Construct and reaction order

1. 🟢 Terminal transferase (NEB M0315, 20 U) tails 2 µg HMW gDNA in 1× terminal transferase buffer, 1× CoCl2 and 5 mM dATP for 1 h at 37 °C; 10 min at 70 °C stops the reaction (line 187). 🟡 TdT can tail any accessible 3′ end, not only telomeres; no physical telomere enrichment follows.
2. 🟢 The TeloTag primer mix (2.5 mM as printed), 1× ThermoPol buffer, 2.5 mM dNTPs, 1 mM ATP and 4 U Sulfolobus DNA Polymerase IV (NEB M0327S) are added to the same reaction: 1 min 56 °C, 10 min 72 °C (line 191). One of five oligo(dT)-TeloTag primers anneals to the tail and the recessed strand is filled.
3. 🟢 400 U T4 ligase (NEB M0202) is added, 20 min at 12 °C, sealing the nick; tagged gDNA is purified with "Ampere XP" (AMPure XP) beads (line 191).
4. 🟢 The published Methods describe size selection of tagged DNA with Circulomics Short Read Eliminator XS SS-100-121-01 as retaining DNA above 10 kb (line 193). The manufacturer characterizes the enrichment as progressive depletion below about 10 kb. The diagram shows tagged DNA in the retained pellet, its wash and resuspension as inferred from the matching July 2019 handbook. The study does not report the handbook revision. [Circulomics XS handbook v2.0, pp. 3, 5–6 and 16](https://docs.wixstatic.com/ugd/5518db_411fba3c26c14b0189d33e9ade1da96f.pdf)
5. 🟢 1 µg tagged DNA is barcoded and adapted with the ONT native barcoding kit (EXP-NBD104 with SQK-LSK109), run on R9.4.1 MinION or Flongle flow cells (line 203). The end preparation and barcode ligation are drawn from the archived RevV kit workflow with study applicability qualified below.

🟢 Supplemental Table S5 prints the five TeloTag primers (5′→3′, with no terminal modifications stated):

| Member | Oligo as printed |
|---|---|
| 1 | `CAGTCTACACATATTCTCTGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT` |
| 2 | `CAGTCTACACATATTCTCTGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTCAC` |
| 3 | `CAGTCTACACATATTCTCTGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTACA` |
| 4 | `CAGTCTACACATATTCTCTGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTCCA` |
| 5 | `CAGTCTACACATATTCTCTGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTACC` |

The shared 20-base core is followed by 35 T bases in member 1 and 36 T bases plus a 3-base terminal variant in members 2–5 🟡 (counted from the table). The Methods text points to Supplemental Table S6, but that table lists plasmids; the primer mix appears in S5. The variable length of the terminal-transferase poly(A) addition remains unknown. The model shows a representative 35-base pairing footprint, not a measured tail length 🟡. The EXP-NBD104 barcodes and SQK-LSK109 motor-adapter oligos remain kit-specific 🔴.

Version history (not a published discrepancy): the superseded author bioRxiv v1 Methods (lines 872–874) gave a >5-kb Short Read Eliminator threshold; the final article (line 193) gives >10 kb. The July 2019 guide clarifies that 10 kb is an approximate upper boundary for progressive short-fragment depletion. Under the published-version policy this ordinary revision is no longer displayed as a source conflict on the page; the S6/S5 table-number error in the final article remains displayed.

## 4. Final library and sequencing

The TeloTag is a terminal landmark in an otherwise long genomic molecule. Nanopore sequencing uses a motor-loaded adapter, not a sequencing primer. 🟢 Only reads with barcodes on both ends pass; telomere-containing reads (TideHunter) and TeloTag-containing reads (SeqKit) are then selected and trimmed (Porechop) computationally (lines 203–207).

## 5. Open questions

- Exact EXP-NBD104 barcode member and SQK-LSK109 motor assembly remain open. See the historical kit review below.
- Poly(A) tail length and which TeloTag member pairs at each telomere phase are not measured.
- The printed "2.5 mM TeloTag primer mix" concentration is transcribed as written.

## Molecular drawing and kit review follow-up

Figure 1A distinguishes terminal transferase addition, oligo(dT) annealing, polymerase fill to a blunt duplex, and nick sealing. These are rendered from the native graph's inputs and states. The first Table S5 primer supplies the displayed 35-T tract and concrete 20-base tag. Polymerase extends the tag strand toward the recessed chromosome 5′ end and copies the tag core on the opposite strand, accounting for the blunt end in Fig. 1A. T4 ligase then seals the nick where the extended tag meets the original recessed strand. The A tract shows the first primer's representative pairing extent. Individual telomere sequences and complete lengths remain open. [Published Figure 1A and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8997346/)

NEB's M0315S/L release specification is effective **4 May 2018** and the
available PDF was exported in 2024. The M0327S/L specification is effective
**2 December 2015** and the PDF dates to 2016. The M0315 specification's
unit assay uses a short oligo with dTTP. The M0327 specification describes
dNTP incorporation and tests for nuclease contamination, including assays
in ThermoPol buffer. The study's Fig. 1A and Methods supply the conditions
and primer contacts for W303. Neither specification identifies the study
lot or gives a W303 tail length or gap-fill boundary.
[NEB M0315S/L v1.0](https://www.neb.com/en/-/media/catalog/specifications/m/0/m0315s_l_v1.pdf?hash=97AF4EA3C8535B3200271F3712B6BF9B&rev=8b093441c337490d864277b1d615f6d4) · [NEB M0327S/L v1.0](https://www.neb.com/en/-/media/catalog/specifications/m/0/m0327s_l_v1.pdf?hash=78720769A45190E27B6884D19D0DEFF3&rev=4d6a88b7fe2944f5a1d8e95313c97f32)

NEB's May 2021 M0315 product instructions list heat inactivation at 75 °C
for 20 minutes. The study treats the tailed DNA at 70 °C for 10 minutes
before adding the tagging mixture. The graph follows the published handoff.
Residual TdT activity and its effect on the tail are unmeasured. NEB's
April 2021 M0327 product instructions list ThermoPol buffer, a 55 °C
reaction condition and no strand-displacement activity. The study supplies
its own 56 °C and 72 °C steps. Neither product page assigns the study lot,
tail length or a native sequencing boundary.
[NEB M0315, May 2021](https://web.archive.org/web/20210507015558id_/https://www.neb.com/products/m0315-terminal-transferase) · [NEB M0327, April 2021](https://web.archive.org/web/20210417195948id_/https://www.neb.com/products/m0327-sulfolobus-dna-polymerase-iv)

The matching ONT genomic-DNA workflow for EXP-NBD104 and SQK-LSK109, NBE_9065_v109 revAP with revision-family date 14 August 2019, and the archived revV PDF describe FFPE repair and Ultra II end-preparation, cleanup, and Blunt/TA ligase-mediated barcode attachment. Adapter Mix II is attached after barcoding and cleanup. The online document also has a later addition describing V14 barcode sequences. That addition does not assign the barcode member or physical oligo order for this historical experiment. Exact study revision, sample assignment and motor-bearing geometry remain open. [ONT native barcoding workflow](https://nanoporetech.com/document/native-barcoding-genomic-dna) · [Archived ONT revV protocol](https://static.igem.org/mediawiki/2021/7/72/T--UPF_Barcelona--Protocol_nanopore_Seq.pdf)

The archived revV guide, pp. 11–14, places AMPure recovery of the individual
barcode reactions before pooling and AMII ligation. It then recovers the
motor-adapted DNA with a second AMPure cleanup before loading. The schematic
shows both handoffs and their separated liquid fractions. The study does
not identify the post-ligation short- or long-fragment wash option or the
exact AMII mating end.
[Archived ONT revV guide, pp. 11–14](https://static.igem.org/mediawiki/2021/7/72/T--UPF_Barcelona--Protocol_nanopore_Seq.pdf#page=11)

The same archived guide, pp. 8–11, places FFPE repair and Ultra II end
preparation before a distinct AMPure recovery and native barcode ligation.
The [NEB E7546 Applications section](https://www.neb.cn/en/-/media/nebus/files/manuals/manuale7546.pdf#page=1)
specifies repaired duplexes with 5′ phosphates and 3′ dA tails. The model
shows the representative kit-prepared end geometry and carries that
state into ligation with the Blunt/TA Ligase Master Mix. For the later
AMII attachment, RevV p. 14 separately names Quick T4 DNA ligase and
Quick Ligation Reaction Buffer. The exact study revision, native barcode
and AMII mating ends remain open.

## Selected endogenous W303 GridION readout

In the exact RevV overview, barcode dT faces the dA-tailed genomic
duplex. The barcoded product carries that base pair on both ends. The
24-base barcode table identifies the available EXP-NBD104 cores.
The diagram abbreviates their carrier arms and leaves the study
member and AMII junction bases open. The next depicted intermediate
places AMII outside the barcodes, as in the manufacturer’s overview.
The model carries the same molecule through adapter recovery and delivery to
a representative primed MinION-format flow cell on GridION. The study gives
the R9.4.1 flow cell family, and the archived kit guide supplies the matching
MinION/GridION loading handoff. The exact parental flow-cell format is open.
[ONT Native barcoding, NBE_9065_v109 revV, pp. 3, 6 and 13–18](https://static.igem.org/mediawiki/2021/7/72/T--UPF_Barcelona--Protocol_nanopore_Seq.pdf)

Both end barcodes were required for computational read selection.
The sequencing record can contain adapter and barcode signal alongside
the genomic interval and the inserted TeloTag. The published analysis
removes those technical intervals before alignment. The physical AMII
termini and the portion preserved in the deposited reads remain
open. ENA lists the parental wild-type W303 sample (SAMN19235079,
CALy4.1_210505_parent) on GridION with a SINGLE layout in SRR14729850
and SRR14729834. Both list a FASTQ and leave original submitted format
and submitted file blank. The second library name ends in _fast5. That
name leaves the available FASTQ's trimming stage open. The paper reports
Guppy basecalling and Porechop trimming before alignment. The stage at
which the available FASTQs were deposited remains open. No sequencing
reads were examined.
[Sholes et al., sequencing methods and data access](https://pmc.ncbi.nlm.nih.gov/articles/PMC8997346/) ·
[ENA SRR14729850](https://www.ebi.ac.uk/ena/browser/view/SRR14729850) ·
[ENA SRR14729834](https://www.ebi.ac.uk/ena/browser/view/SRR14729834)

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 The native barcode flanks are now drawn: `AAGGTTAA`/`CAGCACC`+dT on the forward strand and `GGTGCTG`/`TTAACCTT`+`AGCAAT` on the reverse strand (CHTD_500 rev AV section 14, class a; same flanks in Dorado's NBD103/104 kits), with their duplex pairing computed (class d). The AMII top strand is drawn as AATGT + 17-nt stem + `ATTGCT` (Dorado LSK109, class b; read junction `ATTGCT|AAGGTTAA` from Porechop, class d) and the partner stem by analogy with the printed NA bottom strand (class d).

🔴 Still not published by ONT (class e): the motor protein and its loading, the leader and spacers 5′ of the drawn start, any modifications, and the partner strand's 3′ continuation or tether contact. The WO2018060740 SK007 patent adapter (class c) is not drawn as kit sequence. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
