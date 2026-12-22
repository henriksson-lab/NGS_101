# i-BLESS — research notes

Biernacka et al., *Communications Biology* (2018), [doi:10.1038/s42003-018-0165-9](https://doi.org/10.1038/s42003-018-0165-9), PMCID: PMC6208412.

## Sources read

- 🟢 Full text and Methods from the PMC article.
- 🟢 Supplementary Information from the PMC Cloud copy (`42003_2018_165_MOESM1_ESM.pdf`), especially Supplementary Table 4.
- 🟢 Rubicon Genomics, *ThruPLEX DNA-seq Kit Manual*, QAM-108-003 (revised September 2016), Appendix 1B and Fig. 9, [archived vendor PDF](https://www.takara.co.kr/file/manual/pdf/ThruPLEX-DNA-seq-Kit-Manual-QAM-108-003-updated-9_16_16.pdf).
- 🟡 [Takara's later ThruPLEX adapter FAQ](https://help.takarabio.com/36168/kb/article/110112/what-are-the-index-adapter-sequences-after-preparation-using-thruplex-dna-libraries) has a locally fetched 2023-updated landing page. Its substantive content/source-child identity requires reconciliation; the title and navigation alone are not evidence for historical 2018 reagent geometry.

## What makes this i-BLESS rather than BLESS

1. 🟢 Yeast cells are embedded in agarose beads before spheroplasting, lysis and protein removal. The beads permit reagent diffusion while protecting very small yeast nuclei and long DNA from handling-induced breaks.
2. 🟢 Break ends are blunted in the beads and ligated to the same biotinylated proximal hairpin used by BLESS.
3. 🟢 Encapsulated DNA is first sonicated, recovered from agarose and sonicated again to about 400 bp. Streptavidin capture therefore still separates the pre-labelled native end from a later fragmentation end.
4. 🟢 The captured free end is blunted, phosphorylated and ligated to the BLESS distal hairpin. I-SceI linearization, PCR and XhoI digestion retain the proximal and distal 11-nt tags.
5. 🟢 Final sequencing libraries were prepared with the ThruPLEX DNA-seq Kit and run 2×75 bp on HiSeq 2500 and HiSeq 4000.
6. 🟢 The 2016 kit guide says repaired DNA receives a blunt-ended, 5′-blocked stem-loop adapter; extension and cleavage of that adapter occur during PCR. Its single-index kit has an **8-nt Sanger index**. Appendix 1B gives all 12 index *bases* (for example, Tube 1 `ATCACGTT`), and Fig. 9 places the index at the library's 3′ end.
7. 🟡 Study-specific ThruPLEX product, revision, index member and exact final geometry remain open assignments. The 2016 guide also offers dual-index products (Appendix 1D), so its single-index example is not a universal study configuration. The schematic now uses an unassembled role-level endpoint and a conditional dated-guide reference, while retaining the exact public i-BLESS hairpins and insert-PCR primers. No missing-information claim is accepted.

Supplementary Table 4 prints the proximal and distal adapters, their modifications, and the two insert-amplification primers. It explicitly states that the adapters are identical to those of original BLESS.


## Source-owned reconstruction checkpoint

The model now declares the workflow locally. It no longer imports the generic
`dsb_capture` endpoint/PCR recipe or a generic TruSeq construction.

- 🟢 Methods labeling paragraph (article text 131): sonicate encapsulated DNA,
  recover with Zymoclean, sonicate again to about 400 bp, capture on streptavidin,
  blunt/phosphorylate and ligate distal hairpin, I-SceI linearize, PCR amplify,
  purify PCR products, then XhoI digest. The earlier graph omitted the first recovery
  and insert PCR; these were repository modeling errors, not publication errors.
- 🟢 Supplementary Table 4 (text 217–239) supplies both whole hairpins with 5′
  phosphates, proximal internal biotin-dT, and both whole insert-PCR primers.
  All four are now molecular graph inputs. Exact intermediate duplex assembly and
  primer-binding coordinates remain unassembled; the model does not substitute the
  final sequencing library as the initial insert-PCR template.
- 🟢 BLESS original Methods (PMC3651036 text 131–141) establishes related hairpin
  capture/release chemistry. Its actual Table 5 is cached as
  `nmeth.2408_supp_NIHMS449608-supplement-6.xls`, not `supplement-5.xls`.
  Its L1/L3/P1/P3 agree with the i-BLESS table. Its HaeIII fragmentation,
  nuclei preparation and TruSeq endpoint are not transferred to i-BLESS.
- 🟢 September 2016 ThruPLEX guide Principle/Workflow (294–327): repaired blunt DNA,
  blocked-5′ stem-loop ligation leaving a genomic-3′ nick, extension/cleavage and
  indexed amplification. This conditional reference replaces the earlier generic
  dA/Y-adapter diagram. Whole study kit geometry stays unassembled.
- 🟢 The guide distinguishes an eight-base reagent index from acquired cycles:
  the TruSeq LT IEM example reads only the first six bases (1458–1465).
  The page declares only the study's positive **2×75** genomic read lengths,
  leaving its index-cycle configuration unassigned.
- 🟢 Methods primary analysis (139) trims and selects proximal-tagged reads
  computationally. That is not physical purification of a molecular pool.

## Actual linked-source scope remains open

The original calls Mitra *et al.* 2015,
[10.1371/journal.pone.0120520](https://doi.org/10.1371/journal.pone.0120520),
for low-diversity acquisition. Its actual Methods (383–457) concerns image-template
cycles, cluster analysis and read preprocessing, with a separate HiSeq 2000/TruSeq
library example. That example does not establish i-BLESS ThruPLEX reagent identity.
Its Instant Sequencing page and cited historical Illumina technical documents remain
actual linked scope to resolve.

The identified Overhauser 1992 encapsulation predecessor
([10.1385/0-89603-229-9:129](https://doi.org/10.1385/0-89603-229-9:129))
has no retrieved full original in the current registered route. The original BLESS
supporting page `http://www.breakome.eu` and i-BLESS software links
`http://breakome.utmb.edu/software.html` and `http://breakome.eu/software.html`
remain actual targets, alongside deposited study SRP125409. Remaining original
supplement visual scope and vendor-linked documents have not passed a complete
independent two-reader gate. These are concrete obligations, not evidence that an
unassigned study value was unpublished.

## Bounded pass 2026-10-17 (round breadth-first-11)

- 🟢 Re-read Methods "i-BLESS labeling" (article text 131) and "Library preparation
  and sequencing" (135). Reagent identities now declared in the graph: Reducta agarose
  bead emulsion, lyticase spheroplasting, sarkosyl/EDTA and overnight 50 °C proteinase K;
  Quick Blunting Kit (NEB) for 2 h in beads; T4 ligase with 100 nM proximal adapter for
  up to 2 days at 16 °C; streptavidin beads (Invitrogen); Quick Blunting Kit blunting and
  phosphorylation of the distal end; I-SceI (NEB); XhoI (NEB).
- 🟡 Model correction: the proximal step was labelled "blunting and phosphorylation";
  Methods name only blunting there (phosphorylation is stated for the distal step). The
  label now follows the source wording. The distal ligase is not named and stays unassigned.
- 🟢 Supplementary Table 4 (text 217–239) re-checked: all four oligos and the `[Phos]`,
  `[BtndT]` positions match the declarations.
- Open: the optional in-bead restriction-enzyme branch (BamHI, NotI, SrfI, AsiSI or
  I-SceI, 1 h at 37 °C, before blunting) is not drawn; the guide's statement that free
  stem-loop adaptors are destroyed is not modelled as an off-product.

## Sequence-bearing insert amplification and XhoI products

The insert PCR panel now displays the published primer-derived ends on a
representative proximal-to-distal amplicon. The subsequent XhoI drawing
derives both opposed 5′ `TCGA` overhangs from the vendor cleavage
specificity. The retained suffixes of PCR primers 1 and 2 give exactly
the two 11-base tags reported in the article's Primary i-BLESS data
analysis section. These tags are shown in the final library, while
the exact outer ThruPLEX sequences, study index and orientation of the
tagged insert relative to those adapters remain open. No public sequencing
reads were sampled.
[NEB XhoI cleavage specificity](https://www.neb.com/en-us/products/r0146-xhoi)

Figure 3 and the Principle section of the dated ThruPLEX guide describe a
blunt stem-loop adapter with a blocked 5′ end. The adapter joins the
repaired DNA’s 5′ end and leaves a nick at the genomic 3′ end. The
schematic draws the paired, blunt reagent end and a separate local product
with one sealed strand and one interrupted strand. This is a reference for
the named kit family. The exact study revision, adapter bases and nick
register remain open.
[ThruPLEX DNA-seq guide QAM-108-003, Principle and Figure 3](https://takara.co.kr/file/manual/pdf/ThruPLEX-DNA-seq-Kit-Manual-QAM-108-003-updated-9_16_16.pdf#page=7)

## The two hairpins before opening

The native yeast route shows the proximal hairpin between the two
genomic strands at the labelled break. Its internal biotin remains on
the retained fragment through sonication and affinity capture. The
distal hairpin joins the fragmentation-created end. The selected
two-tag molecule is circular before I-SceI opens it. The display
follows that molecule, with the opposite genomic interval left as a
paired placeholder. Completeness of either end ligation and the
precise released termini remain open.
[Published Methods and Supplementary Table 4](https://doi.org/10.1038/s42003-018-0165-9)

## ThruPLEX finishing for the yeast library

The original i-BLESS Methods name the Rubicon ThruPLEX DNA-seq Kit.
The September 2016 guide QAM-108-003 prints the complete P5 and P7
ends and TruSeq read arms in its single-index drawing (Figure 9,
printed p. 27) and dual-index drawing (Figure 14, printed p. 30).
The single-index drawing has a fixed AGGCGAAG beside P5 and an
eight-base variable i7 beside P7. The dual-index drawing has
variable eight-base indexes at both positions. The two configurations
share the full distal ends. The exact study stock, index member and
technical index cycles remain open.
[Rubicon ThruPLEX guide, Figures 9 and 14](https://www.takara.co.kr/file/manual/pdf/ThruPLEX-DNA-seq-Kit-Manual-QAM-108-003-updated-9_16_16.pdf)

The published Methods remove the tags TCGAGGTAGTA and TCGAGACGACG
from the actual reads. The model preserves both windows through
the blunt repair of the XhoI ends. Filling is compatible with their
recovery. The guide specifies blunt repair and blocked stem-loop
adapters. The representative ligated material shows sealing to both
insert 5′ ends and the remaining adjacent 3′ nicks. Extension and
stem cleavage carry both tags into the indexing PCR, which yields
the complete distal ends. Takara/Rubicon do not print the stem-loop
adapter body or its cleavage positions.

The study acquired 2 × 75-base reads on HiSeq 2500 and 4000.
The proximal end tags the native break. The distal end tags the
fragmentation end. Either library arm may face the proximal end.
iSeq identifies proximal-tagged reads by sequence and maps them to
locate breaks. The pictured i7 contact is compatible with the
printed constant arm. The instrument index masks remain open.

Study archive SRP125409 identifies the untreated wild-type G1 yeast
library as sample SAMN08042305, experiment SRX3413578 and paired
HiSeq 2500 run SRR6313645. This pass verified the archive metadata.
The cited low-diversity procedural dependencies remain to be scoped
before inspecting preserved mate orientation and index information.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC6208412/)
[Study archive](https://www.ebi.ac.uk/ena/browser/view/SRR6313645)

## ThruPLEX index PCR and insert-PCR reagents (2026-12-20)

🟡 Takara's ThruPLEX FAQ "What are the index adapter sequences after preparation using ThruPLEX DNA libraries?" (updated 2023-09-28, local copy in the source bundle) prints the two indexing oligos as 5′-AATGATACGGCGACCACCGAGATCTACAC-N8-ACACTCTTTCCCTACACGACGCTCTTCCGA\*T\*C\*T-3′ and 5′-CAAGCAGAAGACGGCATACGAGAT-N8-GTGACTGGAGTTCAGACGTGTGCTCTTCCGA\*T\*C\*T-3′ (P5/P7, eight index bases, full TruSeq Read 1/Read 2 arms, three 3′ phosphorothioates). These give the same finished arms as the 2016 guide figures. Under the standard-vendor-chemistry rule the model now uses them as the inferred index-PCR primer family (index positions variable, study member unreported) with exact geometry. Each opened stem-loop end is drawn only as the 18-base TruSeq-arm 3′ window that the primer 3′ end anneals to. 🔴 Takara/Rubicon do not print the stem-loop adapter body, its cleavage positions or how much of each arm the adapter carries.

🔴 The i-BLESS Methods name no polymerase or purification method for the insert PCR. The cited original BLESS Methods (Crosetto et al. 2013, Nat. Methods 10.1038/nmeth.2408, Online Methods) used Phusion (NEB), 18 cycles at Ta 55 °C and gel purification (Qiagen). The page labels say exactly this; i-BLESS cites BLESS for the adapters, not explicitly for this PCR.

