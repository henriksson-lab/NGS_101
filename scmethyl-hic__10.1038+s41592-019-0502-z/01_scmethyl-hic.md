# scMethyl-HiC — single-nucleus source notes

Defining paper: Li et al., *Nature Methods* (2019), [doi:10.1038/s41592-019-0502-z](https://doi.org/10.1038/s41592-019-0502-z). This page covers the separately named **scMethyl-HiC** branch of the paper; [bulk Methyl-HiC](../methyl-hic__10.1038+s41592-019-0502-z/01_methyl-hic.html) has a different library-preparation path.

## Sources read and source scope

- 🟢 Original article, PMC6765429 JATS XML, Results paragraph on the single-cell adaptation (extracted line 67), sequencing analysis (line 113).
- 🟢 Original Springer Supplementary Protocol `41592_2019_502_MOESM1_ESM.pdf.txt`, oligo table lines 212–258; single-cell branch lines 640–795. The independent PMC copy `NIHMS1532780-supplement-5.pdf.txt` prints the same families near lines 59–105. The oligo scraper was run on the full source bundle; its family hits were verified in the original PDF text.
- 🟡 The article's single-cell Methods (extracted line 85) calls the conversion kit Zymo **D5020**, while the Supplementary Protocol reagent list (lines 202–204) calls it **D5023** and the procedure (lines 651–658) specifies the EZ-96 DNA Methylation-Direct deep-well format. The model records the shared kit family and does not choose a catalogue number; the authors' actual kit variant for each preparation remains unresolved.
- 🟢 [IDT xGen Adaptase Module successor guide](https://sfvideo.blob.core.windows.net/sitefinity/docs/default-source/protocol/xgen-adaptase-module-protocol.pdf?sfvrsn=a5a7e007_10), 2022, local `xgen-adaptase-module-protocol.pdf.txt`: lines 150–164, 523–532 and 1235–1243 describe related tailing plus R2 stub attachment and an average eight-base synthetic tail. This later guide supports mechanism only; it does not establish the sequence or exact length of the 2019 Swift reagent product.
- 🟢 [Official 2021 Swift-to-IDT product notice](https://sfvideo.blob.core.windows.net/sitefinity/docs/default-source/miscellaneous/swift-change-notification---090721.pdf?sfvrsn=a9f4e007_2), opening letter and Appendix A: maps Swift 33096 to IDT 10009826 and says formulation did not change during that branding transition. Both source reviewers followed and checked this product link; the notice does not print the proprietary adapter sequence or establish any earlier formulation history.
- 🟡 The linked 2019 Swift Accel-NGS Adaptase Module 33096 manual itself has not been obtained. Both source reviews therefore leave the historical junction unresolved.

### Source checklist and linked information

Two independent readers checked the original article, the Springer Supplementary Protocol,
its PMC copy, and each of the following local attachments: MOESM2 reporting summary
(brief single-cell workflow); PMC supplement 1 (figures), 2 (contact tables), 3
(per-cell metrics), 4 (compartment data), and 6 (background notes). The latter
five contain no additional oligo table or library construction details in the
sections inspected. Both readers also followed Swift product 33096 to the
official 2021 Swift-to-IDT mapping and checked the 2022 IDT successor guide.
The version-matched 2019 Swift manual remains unavailable, so the historical
Adaptase junction is **blocked**, not confirmed absent. Exact file locators and
the two located findings for every item are recorded in the repository's
`catalogue/source_reviews/scmethyl-hic__10.1038+s41592-019-0502-z.json`.

## Protocol path

1. 🟢 DpnII digestion, biotin fill-in and in situ proximity ligation generate contact junctions, as in the bulk branch (original article Results; supplementary protocol, in situ Hi-C procedure).
2. 🟢 **After proximity ligation**, single nuclei are sorted into individual 96-well bisulfite reactions (MOESM1 lines 640–660). This timing distinguishes the branch from bulk Methyl-HiC.
3. 🟢 Each well is bisulfite-converted before library construction. One of four P5L random primers, AD002/006/008/010, is used when four-plex pooling is planned (lines 665–668).
4. 🟢 Klenow exo-minus extends the random primers. Exonuclease I and shrimp alkaline phosphatase treat remaining primers/dNTPs. SPRI beads are added, then four solution/bead mixtures are combined if multiplexing, before washing and elution (lines 671–730).
5. 🟢 Swift Adaptase Module 33096 treats the pooled single-stranded products; selected P5L and P7L primers perform indexing PCR (lines 735–790).

## Oligos and molecular boundaries

- 🟢 The four random primers are `/5SpC3/TTCCCTACACGACGCTCTTCCGATCT` followed by one of `CGATGT` (AD002), `GCCAAT` (AD006), `ACTTGA` (AD008), `TAGCTT` (AD010), then `(N1:25252525)(N1)(N1)(N1)(N1)(N1)(N1)(N1)(N1)` as written in the original table (lines 213–216). The first parenthesized synthesis symbol plus eight `(N1)` symbols is modeled as a random nonamer, not a UMI. The 5′ spacer is a modification, not a DNA base.
- 🟢 The source prints eight full P5L_D501–D508 and twelve full P7L_D701–D712 PCR primers (lines 218–258). For the representative D501 and D701, the model derives full oligos from canonical P5/P7 arms, the published eight-base index and their published annealing tails. D501 carries `TATAGCCT` after P5; D701 carries `CGAGTAAT` after P7. A source-text self-test checks **every** full family member against the original supplement.
- 🟡 The page shows exact source members AD002, D501 and D701 as examples, without asserting that this combination was used in a particular well. The P5 primer and copied random-primer handle overlap by 18 bases, giving a computable Read 1 site. The bisulfite-converted genomic contact insert is symbolic because its original DpnII `GATC` bases need not survive conversion unchanged.
- 🔴 The 2019 Adaptase-added P7 junction's exact sequence and length remain unresolved from the checked paper and supplement. The 2022 IDT guide describes a variable synthetic tail of average length eight bases. Its completed adapter and matching P7L family support an inferred fixed stub. The historical reagent identity, the variable tail sequence and length, and acquisition of the indexing reads remain open.

## Readout

🟢 The paper uses paired-end contact reads; its single-cell analysis notes G-to-A treatment for Read 1 and C-to-T treatment for Read 2 (article extracted line 113). The source identifies P5L and P7L indexed PCR families and a four-way inline primer index, but does not assign one member combination to each nucleus in the checked material. The page computes Read 1 on the published primer-derived arm and a compatible Read 2 site on the inferred stub. Read 2 faces the variable tail before entering the genomic insert.

## Shared-source notice — 2026-10-17

The bulk Methyl-HiC bounded pass inspected the defining article Methods and
published Supplementary Protocol. The article and protocol reagent list specify
DpnII, but shared “Biotin Fill-in” step1 says “Inactivate MboI” (protocol
`supplement-5.pdf.txt`191–192). Both public pages now state this difference,
retain DpnII as declared in the main Methods, and leave the intended
heat-inactivation instruction unresolved. This limited notice preceded the branch-specific pass recorded below; it
alone does not establish equal preparation routes.

## Bounded single-cell source pass — 2026-10-17

Independently read this branch in published PMC6765429 JATS79–93, including
the bulk-only/WGBS boundaries. Read original published supplementary protocol
`supplement-5.pdf.txt` single-cell487–634, and four modified random primers
and representative D501/D701 oligos at58–87. Source manifest identifies the
PMC original; scraper hits from the publisher duplicate were cross-checked
in this original. Ran the full bundle oligo scraper. Later IDT successor
manual hits were not used to replace the 2019 reagent. Remaining family rows
were not newly read, although the existing source test checks their transcription.

🟢 Exonuclease I digests unused primers and SAP inactivates dNTPs. The
original graph prematurely treated this as physical removal. It now separates
enzymatic treatment from SPRI binding and physical wash recovery. For the
selected four-plex route, the solution/bead mixtures from four plates are
combined before three ethanol washes and elution, followed by Adaptase.
No unbound material is declared physically discarded before pooling.

🟢 The graph now includes the sonicated lambda control in the detailed
protocol's proteinase-containing well mixture, preserves /5SpC3/ in the
random-primer strand state, specifies 17 index-PCR cycles and adds two final
0.8x SPRI purifications. Other nuclei outside the traced well have unresolved
fate instead of an assumed discard. Adaptase-added bases remain unresolved.

🟡 Article single-cell Methods specify 9ul PBS per well, whereas the detailed
protocol specifies 10ul lysis buffer containing proteinase K and sonicated
lambda DNA. The public page now states both descriptions and follows the
detailed well preparation, without claiming equivalence. The existing D5020
versus D5023 kit-format and DpnII versus MboI instruction notices remain.
The bulk branch's adapter-ligation and bead/column handoff are not imported
into this single-cell route.

Deferred: full single-cell precursor/vendor sources, especially the historical
2019 Swift manual; remaining primer-family rows and source tables/figures;
complete conversion/recovery/Adaptase molecular products, exact per-well
primer/index choices and acquired cycle counts. This capped pass neither
closes those source obligations nor establishes full chemistry validation.


## Index-PCR precursor audit

The published single-cell Methods identify the Adaptase-treated product as a single strand with
the initial P5L random-primer handle at its 5′ end and the Adaptase-added region
at its 3′ end. The diagram retains the /5SpC3/ native strand in the indexing PCR.
The first P7L copying event uses the inferred fixed stub. The historical
Swift 33096 reagent order and tail distribution remain unassigned.

On the opposite copy, the 3′ end of the published D501 primer pairs to 18 bases
copied from the published AD002 handle. The model checks that pairing, preserves
the inline index and contact insert as the P5L primer extends, and shows both early
copies as part of the one 17-cycle indexing PCR. The 2022 IDT successor manual
supports this orientation and mechanism. Its R2 stub and synthetic tail do not
establish the exact 2019 sequence.

The four-plex branch washes the pooled SPRI beads three times before eluting the retained DNA in EB. The eluate carries the representative indexed strand into the pre-Adaptase denaturation step. [Li et al., Supplementary Protocol, Step 9](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765429/).

### Inferred fixed Adaptase sequence and a junction-spanning copy

🟡 Appendix B of the 2022 IDT guide prints the same P7L family used in the paper. Appendix C prints the completed P7 adapter. Subtracting the reverse complement of the 27-base P7L pairing tract leaves the adjacent seven-base interval `AGATCGG`. The schematic keeps that fixed candidate separate from the variable synthetic tail, follows its copying by P7L and P5L, and checks the full compatible Read 2 contact on the inferred library. The 2021 product mapping supports the relationship between Swift 33096 and this guide. The exact 2019 reagent order and tail distribution remain unassigned. [Published protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765429/) · [IDT successor guide, Appendices B–D](https://sfvideo.blob.core.windows.net/sitefinity/docs/default-source/protocol/xgen-adaptase-module-protocol.pdf?sfvrsn=a5a7e007_10)

🟡 The selected DpnII ligation junction starts as `GATCGATC`. In the illustrated class both junction cytosines convert to physical deoxyuridine. The P5L random-primer copy contains the complementary DNA tract `AATCAATC`, which the diagram follows through Adaptase, early PCR and the library. Real fragments can have other conversion states or omit the junction. The inferred Read 2 binds before the variable tail, so its deposited biological sequence would not directly read the entire fixed primer footprint. No public raw reads were sampled because the historical delegated source review remains open.
