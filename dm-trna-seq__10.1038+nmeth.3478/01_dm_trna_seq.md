# DM-tRNA-seq / DM-TGIRT-seq

**Defining source:** Zheng *et al.*, *Nature Methods* (2015),
[doi:10.1038/nmeth.3478](https://doi.org/10.1038/nmeth.3478).

## Source-led chemistry

- 🟢 The defining author-manuscript Methods, “TGIRT template-switching reactions
  and sequencing” (JATS text line 90), print the RNA starter
  `AGAUCGGAAGAGCACACGUCUAGUUCUACAGUCCGACGAUC/3SpC3/`. Its 3′ spacer blocks
  extension. A complementary **32P-labeled DNA primer** has a single 3′ `T`
  overhang; “32P” denotes the isotope, not a DNA-primer length.
- 🟢 That method names **GsI-IIC MalE rigid fusion RT**, followed by NaOH treatment,
  neutralization, gel purification of cDNA, CircLigase II circularization and
  Phusion-HF amplification. The RNA starter must therefore be distinguished from
  the extended DNA strand and the purified single-stranded DNA product.
- 🟡 The page reconstructs the minimal DNA starter as the reverse complement of
  the printed RNA plus its specified 3′ `T`. The complementary core is marked
  inferred: full-length pairing without additional DNA extensions is a modelling
  assumption. The label position is unassigned.
- 🟢 Both PCR primers are printed in the defining Methods. Their opposed binding
  suffixes account for the entire RNA starter; the remaining PCR-primer bases are
  5′ tails. A full PCR primer need not occur as a contiguous sequence in the starter.
- 🟡 Reciprocal extension gives a representative linear product from the printed
  PCR orders. The native product population, selected index order and full loaded
  HiSeq sequencing primer remain open.

## Source versions and linked material

- The cited Mohr *et al.* 2013 original (doi:10.1261/rna.039743.113), body and
  relevant Methods, distinguish GsI-IIC-MRF and TeI4c-MRF enzymes. Its SOLiD
  template-switching example is a separate library architecture.
- The cited Shen *et al.* 2015 original supplement, “TGIRT-seq of RQC-associated
  RNAs” (CDC Stacks original DOCX text lines 72–75), positively describes a
  complementary 42-nt DNA starter, equimolar single-base overhangs, and
  **TeI4c-MRF with a C-terminal truncation**. The RNA and PCR sequences agree with
  the DM source, but its enzyme and overhang choices do not replace DM’s GsI-IIC
  and selected `T`.
- The cited Katibah *et al.* 2014 original (doi:10.1073/pnas.1412842111), main
  Methods, points to SI Methods for its Illumina library modifications. The actual
  SI original was recovered on 2026-12-20; see the section below.
- The later author-lab small-RNA/CircLigase PDF (filename dated 2016-06-14) and
  [InGex TGIRT-III protocol](https://fnkprddata.blob.core.windows.net/domestic/data/datasheet/IGX/TGIRT10.pdf)
  (updated 2017-01-23) print a DNA primer with a degenerate `N` overhang and
  explicitly describe 5′ labeling. These are later variants; neither assigns
  the 2015 study’s label position or selected run reagent.
- The original Epicentre CircLigase II manual, Lit. 298, Rev. A, December 2012,
  pp. 2–4, requires single-stranded DNA with 5′ monophosphate and 3′ hydroxyl.
  The 2015 source explicitly extends the manufacturer incubation. The manual’s
  optional exonuclease cleanup is not imported into the DM graph.
- The current official HiSeq 2500 primer-box page lists alternative primer mixes
  and links compatibility/instrument guides. It is a candidate comparator, not
  evidence that the authors used a HiSeq 2500 or any particular mix.

The source review remains **in progress**. Publisher supplements, the separate
NIHMS results supplement and later vendor method retain their earlier independent
checks. Newly recovered originals and direct linked-source dispositions are recorded
in the maintainer source checklist; no missing-information claim is accepted.

## Boundary

This is the 2015 demethylase/TGIRT protocol. It is not mim-tRNAseq or YAMAT-seq.

## Bounded curation round 4 (2026-10-16)

Inspected: Published PMC4624326 JATS84–94, demethylation and TGIRT template-switching.

Specified 2h room-temperature wt/D135S AlkB treatment, CircLigaseII60°C5h and 12-cycle PhusionHF PCR. Confirmed printed 41nt blocked RNA starter; reconstructed DNA remains inferred.

Deferred: Source DNA starter identity and radiolabel position, original supplementary material, deacylation provenance and read acquisition; source total-RNA D135S molar wording not silently corrected. This pass does not establish a complete source review or publication-wide absence.

### Published D135S dose inconsistency

The published Methods, “Demethylation reactions”, estimates about 40 pmol tRNA
in the total-RNA input and gives D135S as both fourfold and 200 pmol
(PMC4624326 JATS86; PDF278–280). Four times 40 pmol is 160 pmol.
The intended amount or ratio cannot be selected from this passage; the model
leaves dose unassigned. This notice is also shown on the schematic page.


## First copy on the circular template

The Methods print the RNA starter and forward PCR primer. The last 20 bases of the primer bind the complementary starter region on the minimally reconstructed circle. Following the primer 3′ end across the covalent closure gives an illustrative copying path through the tRNA-derived interval and back to the opposed primer region. That path is shown as one traverse of an intact circle. It contributes a first-copy class within the source's 12-cycle Phusion program. The complete starter, copied tRNA sequence and physical yields remain unassigned. The indexed primer has a printed fixed suffix with an unspecified barcode; later paired amplification remains bounded.

The original template-switching Methods extract the CircLigase II
reaction and ethanol-precipitate the cDNA before Phusion PCR. The
model now follows the retained circle through both workups before
the first PCR copy. Recovery of each molecular class remains
unassigned. [Original Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4624326/)


The published indexed reverse primer makes the next modeled copy from
the first circle-derived strand. Its local 3′ contact is checked and the
copy retains the unassigned sample-index feature. The complete native
duplex and selected barcode remain open.

The continued PCR checks both primer contacts on the copied strands.
Original circles remain a separate template input. Which other products
form and which indexed member was selected remain open.

## Treated tRNA readout

The authors' HEK293T tRNA treated-1 sample records T4 polynucleotide
kinase treatment before template switching. The open route now follows
this preparation and carries the modeled PCR product with both published
outer arms into sequencing. The compatible RA5-side Read 1 footprint
enters the tRNA-derived interval.
[Original GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1624820)

The linked HiSeq 1000 run describes one forward application read. The
run descriptor's 126-base spot length and variable archived read lengths
leave the instrument cycle mask open. The sample's processed count-file
name contains `TTAGGC`. The schematic keeps the ordered primer's
`BARCODE` slot open because the file name alone does not specify the
physical index order or separate index acquisition.
[Original run descriptor](https://www.ebi.ac.uk/ena/browser/api/xml/SRR1836125)

## (2026-12-20) recovered source: Katibah *et al.* 2014 SI Methods

Source: Katibah *et al.* 2014 PNAS Supporting Information, “Thermostable Group II
Intron Reverse Transcriptase Sequencing” and “RNA Sequence Analysis” (text twin
lines 94–150) and Fig. S5 legend (lines 266–277), from
[PMC4143023](https://pmc.ncbi.nlm.nih.gov/articles/instance/4143023/bin/1412842111_pnas.201412842SI.pdf).
This is the older TGIRT Illumina preparation cited by the DM Methods.

- 🟢 Same RNA starter: “41-nt RNA oligonucleotide (5′-AGA UCG GAA GAG CAC ACG UCU
  AGU UCU ACA GUC CGA CGA UC/3SpC3/-3′) with Illumina Read1 and Read2 primer
  binding sites and a 3′ blocking group”.
- 🟢 Different DNA starter: “annealed to a complementary 32P-labeled 42-nt DNA
  primer to leave an equimolar mixture of A, C, G, or T single-nucleotide 3′
  overhangs”. DM 2015 instead selects a single `T` overhang and does not state
  the DNA length.
- 🟡 41 + 1 = 42: in the cited predecessor the DNA primer is the full complement
  of the RNA plus the overhang. This supports the DM page's minimal DNA
  reconstruction but does not establish it for the 2015 starter, which stays
  marked inferred. The label position is again not given.
- 🟢 Different enzyme and reaction: “2 μM (10 U/μL) TeI4c-MRF RT with a C-terminal
  truncation of the DNA endonuclease domain (TGIRT)”, 1 mM DTT, extension
  “at 60 °C for 10 min”. DM 2015: 500 nM GsI-IIC MalE rigid fusion RT, 5 mM DTT,
  60 °C for 30 min. Both use 450 mM NaCl, 5 mM MgCl2, 20 mM Tris-HCl pH 7.5,
  30 min room-temperature preincubation, NaOH/95 °C termination and HCl
  neutralization.
- 🟢 Same downstream steps with small differences: D-tube electroelution with
  glycogen carrier (DM: linear acrylamide), CircLigase II “with an extended
  incubation time of 5 h at 60 °C”, phenol-chloroform-isoamyl extraction, ethanol
  precipitation, Phusion-HF from New England Biolabs (DM: Thermo Scientific),
  “15 cycles of 98 °C for 5 s, 60 °C for 10 s, and 72 °C for 10 s” (DM: 12 cycles).
- 🟢 Same PCR primers, verbatim: multiplex
  `AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGACGATC` and barcode
  `CAAGCAGAAGACGGCATACGAGAT BARCODE GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT`
  (computed equal to `illumina.P5 + TRUSEQ_SMALL_RNA_RA5` and
  `P7 + [BARCODE] + TRUSEQ_READ2`; the self-test checks the transcription).
- 🟢 Gel selection specific to the predecessor: cDNA pools “∼55–82 and 84–200 nt,
  excluding only the 83-nt cDNA products from template switches to Read1,2 RNA”.
  DM 2015 gives no interval.
- 🟢 Sequencing in the predecessor: “Illumina MiSeq … 250-nt paired-end reads …
  only read 1 was used for analysis”. This does not describe the DM HiSeq run.

Model consequence: the drawn DM route is unchanged (single `T`, GsI-IIC,
12 cycles). The starter caveat now cites the predecessor's 42-nt primer, and
a closed comparison table on the page lists these differences. Still open:
the 2015 DNA length and label position, the selected barcode, the loaded HiSeq
primer and cycle mask.
