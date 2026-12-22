# SLIC-CAGE

Cvetesic et al.2018, *SLIC-CAGE: high-resolution transcription start site mapping using nanogram-levels of total RNA*, [DOI10.1101/gr.235937.118](https://doi.org/10.1101/gr.235937.118).

This is a capped source-qualified note and private incomplete graph. Two published originals were inspected: VORPMC6280763 Methods169–201, and the published Supplemental Material, selected TablesS1/S2/S5/S6 plus FigS20. Original TableS6p8 and FigS20p52 were rendered and read. The mandatory oligo scraper was rerun after text conversion; its sequence hits were followed to the source. Automatically discovered preprint368795 is superseded and excluded. The downloaded processing-code archive and unrelated result tables were not chemically inspected.

🟢 The manufactured carrier is distinct from biological RNA of interest. Source PCR creates variable-length templates from a synthetic gene in pJ241; T7 IVT, purification and partial capping produce the carrier stock. I-SceI/I-CeuI recognition sequences are embedded in the synthetic gene so that later DNA copies can be selectively cut. PCR templates have five random5′ and six random3′ nucleotides; identifier function is unassigned, and these are not called UMIs. The386–1034bp range refers to PCR templates, not asserted transcript lengths. Upstream complete plasmid/PCR/IVT/cap chemistry remains unassembled. Capping-efficiency polyphosphatase/Terminator assays are diagnostic and do not replace the production stock.

🟢 Main Methods specify a nominal90%uncapped/10%capped carrier mixture. TableS5 gives approximately44µg uncapped plus5µg capped, described as approximately50µg mix. These are recipe mass descriptions, not exact fractions of capped molecules. The local graph uses the source’s illustrative10ng RNA plus4990ng carrier recipe, without assigning a specimen or assuming its full cap composition.

The source explicitly follows Murata2014 nAnT-iCAGE for RT/cap-trapping/library steps. The model uses the chapter's linker and second-strand oligos for the regional PCR reference. The full inherited reactions remain unassembled. Child-specific exceptions are retained: libraries are kept separate until sequencing, samples are never completely dried and redissolved, and the final inherited AMPure product is concentrated/adjusted to15µl. The initial Bioanalyzer consumes1µl, leaving14µl for carrier digestion. A molecule’s classification as carrier does not itself imply that every recovered library fragment has a cuttable site or that no biological target contains such a site.

🟢 First I-SceI/I-CeuI treatment is37°C3h followed by65°C20min heat inactivation. Cut fragments, uncut/partial molecules and enzymes remain until actual1.8×AMPure purification. Source42µl elution is concentrated to20µl. Separate whole-library and carrier-selective KAPA SYBR qPCR assays use1µl input per reaction; technical replicate/scaling details are unassigned. The production PCR receives its own18µl allocation, both adapter primers and KAPA HiFi HS ReadyMix. Its cycle count follows whole-library Ct rather than a universal fixed count. Diagnostic products never become production template.

🟢 Production PCR is followed by1.8×AMPure cleanup,42µl elution and concentration to14µl. A second carrier digestion is followed by stringent1×AMPure purification,42µl elution and concentration to12µl. Bioanalyzer measurements decide whether an additional0.8×AMPure step is needed for fragments below300bp, with repeat assessment. The default graph leaves that outcome unassigned; explicit positive/negative branches preserve whether this physical separation occurs. Final leftover-carrier qPCR and FigS20 PicoGreen measurements consume independent analytical aliquots. Only then are independently prepared libraries pooled. Source yeast libraries useMiSeq and mouse librariesHiSeq2500, SE50; full index/linker/read-primer geometry remains unassembled.

🟡 The selected-cut reference accepts caller-supplied DNA and explicit internal cut coordinates, preserves every fragment and is inferred by default. It predicts neither recognition/offsets nor complete carrier depletion, target survival, yield or short-fragment partition. New PCR molecules remain distinct from original templates. Source-read filtering does not physically remove DNA.

The three complete Table S6 primer bodies are source-transcription checked. The Murata chapter's §2.3 lists the second-strand oligo and the 3′ linker downstream strand. Figure 1 and §3.21 establish the second-strand synthesis direction. Those orders give a reference duplex with both inward-facing production primer sites. Complete inherited linker attachment, the actual post-depletion mixture, and the carrier-selective contact remain open. No reads were sampled.
[Cited Murata chapter](https://doi.org/10.1007/978-1-4939-0805-9_7)

Murata's Figure 1 and §§3.15–3.18 place the first linker on released
single-stranded cDNA. Two successive AMPure XP recoveries precede
ligation of the opposite linker. Each ligation receives a separate
aliquot of DNA Ligation Mighty Mix. The occupied linker registers and
native junction bases remain open.

The page 73 table in §2.3 was independently rechecked online in the
publisher-formatted chapter. Its full second-strand oligo matches the model.
The Springer PDF route and the displayed-volume mirror both returned access
challenges to the source fetcher. The local bundle still lacks a validated
copy, so the automated source guard remains open for this oligo.
[Displayed chapter mirror](https://www.scribd.com/document/696354784/Transcription-Factor-Regulatory-Network-LIBRO-2014)


🟡 Both carrier digestions retain their DNA mixture through enzyme heat
inactivation and hand it into bead cleanup. The qPCR and preparative PCR
views distinguish the whole-library 5′ and 3′ linker targets from the
carrier-specific 5′ target. The exact landing sequences in the retained
molecules and the inherited linker assembly remain open.

## Second-strand synthesis and recovery

The cited nAnT-iCAGE method gives the second-strand oligo, its use by
DeepVent polymerase, and the Exonuclease I and AMPure handoffs that
follow. The private schematic displays the primer retained on a
representative second strand. SLIC-CAGE keeps the libraries separate
and adjusts the final eluate to 15 µL without drying before QC.
[SLIC-CAGE Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6280763/),
[Murata et al. 2014, §§2.3 and 3.21–3.23](https://doi.org/10.1007/978-1-4939-0805-9_7)

Murata's chapter places phosphatase treatment, USER digestion and
AMPure cleanup before second-strand synthesis. SLIC-CAGE applies its
sample-separation exception at this handoff. The printed common 5′
linker end provides a 17-base complementary site for the 3′ end of
the second-strand primer. The regional diagram checks this contact
and leaves the sample barcode and linker-to-cDNA junction open.
[Murata et al. 2014, §§2.3 and 3.19–3.21](https://doi.org/10.1007/978-1-4939-0805-9_7),
[SLIC-CAGE Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6280763/)


## Archive match for the 10 ng yeast library

The ArrayExpress sample table maps 10 ng yeast SLIC-CAGE preparations
to ENA experiments ERX2372893 and ERX2372895 among the reported runs.
Both records identify MiSeq. The main Methods supply the 50-base
single-end setting. These records do not establish which prepared
contributions were combined in the modeled pool or a fixed deposited
span.
[Original ArrayExpress sample table](https://www.ebi.ac.uk/biostudies/files/E-MTAB-6519/E-MTAB-6519.sdrf.txt)
[ENA ERX2372893](https://www.ebi.ac.uk/ena/browser/view/ERX2372893)
[ENA ERX2372895](https://www.ebi.ac.uk/ena/browser/view/ERX2372895)

## Final library quality checks

After the second carrier-depletion round and any indicated size selection,
the final whole-library and carrier-selective qPCRs have separate aliquots.
Figure S20 also shows a PicoGreen concentration check. These are separate
from the earlier qPCR used to choose the production cycle count.

## Release after cap trapping

The cited Murata chapter §§3.9–3.14 shows two successive releases from the same
beads. The pooled supernatants enter an RNase H and RNase ONE digestion.
AMPure recovery precedes a distinct RNase ONE digestion and a further AMPure
recovery. The selected single-stranded cDNA proceeds into linker ligation.
SLIC-CAGE Methods line 185 gives the local exception to complete centrifugal
drying. The original chapter's precursor quantification and optional qPCR stay
outside the depicted production branch.
[Murata et al. 2014, chapter 7, pp. 76–79](https://doi.org/10.1007/978-1-4939-0805-9_7)

## Random-anchor primer in the selected native yeast library

The delegated nAnT-iCAGE chapter prints the RT primer as `5′-Phos-TCTNNNNNN-3′` in §2.3 and uses it in §3.1. Figure 1 follows the primer in the first-strand cDNA through cap trapping and linker ligation. The native yeast preview preserves the 5′ anchor and random priming interval through cDNA release. It shows the distal linker on the anchor end and derives `AGA` in the copied strand. The drawing leaves the selected hexamer, exact RT landing and distal ligation contact unassigned. The chapter's written order and the child Methods' explicit delegation support the primer assignment. The child study also names TCTN6 in the separate mouse paired-end analysis. The modeled yeast 50-base single-end route uses the cap-proximal read to locate transcription starts. The retained regional DNA view survives the optional size-selection stage while its sample-specific QC decision and fraction recovery remain open. [Murata et al. 2014, Fig. 1 and §§2.3, 3.1](https://doi.org/10.1007/978-1-4939-0805-9_7) [Published SLIC-CAGE Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6280763/)

## Carrier-depletion handoffs and observed read length

The open workflow shows the first restriction digest and bead cleanup,
preparative PCR, and the second digest and recovery as successive
molecular stages. The ReadyMix contributes polymerase, nucleotides and
buffer to that one reaction. The two diagnostic assays remain separate.

The original archive records for the selected 10 ng yeast preparations
ERR2321827 and ERR2321829 each store one populated fixed 48-base field.
The paper and repository construction descriptors report single-end 50
on MiSeq. The archive fields leave the reason for the difference and any
index read unassigned. [ERR2321827](https://www.ebi.ac.uk/ena/browser/view/ERR2321827) · [ERR2321829](https://www.ebi.ac.uk/ena/browser/view/ERR2321829)

## Murata chapter access, 2026-12-20

The `pending` hold rests on the Murata et al. 2014 nAnT-iCAGE chapter
(10.1007/978-1-4939-0805-9_7). Earlier passes read Fig. 1, §2.3, §3.1 and
§§3.9–3.23 in a rendered mirror. The chapter is not in the local source
store. The Springer PDF route returned a challenge page, and the Scribd mirror
is under a fetcher cool-down. The sections not yet read (§§3.2–3.8 and any
sequencing section) may answer the linker-barcode and acquisition-primer
questions. The hold stays until an interactive download places the chapter
in the source store.

## User-supplied documents, 2026-12-20 (second delivery)

Four `user_*` files arrived. Three are byte-identical (same md5) to
originals already reviewed: the Genome Research article PDF
(`user_slic_cage_1943.pdf`), the Supplemental Material PDF and the
Supplemental code archive. They add no new evidence. The fourth,
`user_nihms-2057918.pdf`, was supplied as the SLIC-CAGE Methods in
Molecular Biology 2025 chapter, but its printed identity is Ibrahim and
Mourelatos, "Defining the True Native Ends of RNAs at Single-Molecule Level
with TERA-Seq", Methods Mol Biol 2025;2863:359–372
(doi:10.1007/978-1-0716-4176-7_21). It mentions neither SLIC-CAGE, CAGE nor
the carrier and is outside this protocol's procedural scope. The Murata et
al. 2014 nAnT-iCAGE chapter therefore remains required and unread in full:
[10.1007/978-1-4939-0805-9_7](https://doi.org/10.1007/978-1-4939-0805-9_7).
The `pending` hold stays.

## Murata chapter access, 2026-12-22

The delegated Murata et al. 2014 chapter is still absent from the source store. After the host cool-down expired, the Springer chapter PDF route again returned a Client Challenge page. Europe PMC lists the chapter (PMID 24927836) without PMC full text. The SLIC-CAGE Methods hand RT, cap trapping, linker ligation and second-strand synthesis to this chapter, so the `pending` hold stays and the protocol remains disabled. The chapter is on the user download list.
