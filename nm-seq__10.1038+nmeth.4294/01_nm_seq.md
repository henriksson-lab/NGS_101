# Nm-seq

Defining original: https://doi.org/10.1038/nmeth.4294

Dai et al. (2017), *Nm-seq maps 2′-O-methylation sites in human mRNA with base precision*.

🟢 Publisher Supplementary Protocol1 original `nmeth.4294_41592_2017_BFnmeth4294_MOESM3_ESM.pdf`, steps1–19, printed DOI verified. Available `nmeth.4294_PMC5712428.xml.txt` is explicitly an accepted author manuscript (NIHMS922173), not the VOR: chemistry overview71–77, Methods117–133 and Fig1 caption341 were inspected. Published article procedure remains to be reconciled before promotion. Full-bundle scraper run; model-oligo/fluorescent adapter hits checked in manuscript Methods117–121, not transferred into the library recipe.

The discovery ledger previously pointed to nmeth0318-226b as a purported Nm-seq correction. The actual publisher original identifies an unrelated protein-crosslink-structure paper, DOI10.1038/nmeth.3838. It is excluded, and establishes no Nm-seq correction. This is a discovery identity error, not a published chemistry discrepancy.

The actual [2018 corrigendum](https://doi.org/10.1038/nmeth0318-226c), first
three paragraphs and Fig. 1, identifies primer misannealing in the original
small-RNA library as a source of false-positive mRNA calls and the original
AGAUC motif. The authors retained the rRNA application and reported a refined
mRNA library with redesigned adapters. The diagram here traces the original
preparation and keeps the corrected mRNA route distinct.

## Terminal chemistry

🟢 Mechanistic description: periodate oxidizes a terminal2′,3′vicinal diol to dialdehyde; beta elimination removes the terminal nucleoside, leaving the shortened RNA3′monophosphate. Dephosphorylation restores3′OH for another cycle. Terminal2′OMe lacks the required vicinal diol and resists the selected pathway. These are conditional molecular relations; no cycle efficiency, quantitative Nm fraction or absence of other products is inferred.

🟢 Publisher protocol steps7–13 performs eight OED cycles, with rSAP directly after quench and a column purification each cycle. Steps14–15 uses final OE without phosphatase. Thus susceptible RNA becomes3′phosphate and incompatible with3′adapter ligation, whereas terminalNm retains3′OH. Released products stay in molecular material until actual column cleanup. The local constructor enforces reaction order, modified-site positions, terminal chemistry and residue conservation before separation.

🟢 Steps16–19: T4PNK3′phosphatase-minus plus ATP,37°C30min, column cleanup, NEBNextSmallRNAE7330S kit with overnight3′ligation16°C. The manuscript Methods125 says60min for PNK. This is a source-version comparison pending final publication reconciliation; no within-publication contradiction has been established. The module uses the publisher supplementary protocol's30min condition. Within that original, step16 is printed as a “5’ dephosphorylation reaction” beneath the5′PHOSPHORYLATION heading, with ATP and T4PNK3′phosphatase-minus. The model follows the heading/reagents as5′phosphorylation; the contradictory step label is recorded here rather than silently adopted as a different reaction.

## Oligos, readout and boundary

🟢 Manuscript model assay: `ACGCGCACCCCCU` / terminal `Um`; fluorescent ligation assay adapter `5′-rAppAGATCGGAAGAGCACACGTCT-Alexa488-3′`. These are calibration/model assay reagents, not established as the preparative library adapters. They are deliberately not substituted for the E7330S library.

The source reports paired-end HiSeq2500 and an asymmetric read pileup whose RNA3′end corresponds to Nm (manuscript Methods125–129/Fig1). The model does not invent a fully acquired read plan from trimming strings. It covers eight OED cycles, finalOE, physical cleanups and5′phosphorylation, with an explicit downstream boundary at post-PNK cleanup/historical kit/adapters/PCR/read geometry. Notes status. Publisher SI figures, workbook, cited ProtocolExchange DOI10.1038/protex.2017.088 and applicable historical kit guide remain deferred; no information is claimed absent.

🟡 The associated manuscript's *Identification of Nm sites in the transcriptome* section reports different first-pass adapter trimming targets for Read 1 and Read 2 (XML text line 133). The amplified-library view shows them separately in their respective read orientations. Since 2026-12-20 both targets are matched by the inferred NEBNext library ends (section below). No reads were sampled.

No explicit catalogue-parent lineage established. Manuscript Introduction cites periodate/nucleoside chemistry predecessors and compares2OMe-seq/RiboMeth-seq, but conceptual comparison is not derivation of their library components. Do not infer family inheritance from shared small-RNA adapters.


## Source-qualified public preparation, 2026-10-30

Two originals: associated NIHMS922173manuscript nmeth.4294_PMC5712428.xml.txt chemistry71–77/Methods117–133; published SupplementaryProtocol1 MOESM3 fullSteps1–19, actualprintedPDFpp2–3 tables/Step16wording inspected. Publishedsupplementcontrols selectedtreatedpreparation; associatedmanuscriptprovidesqualifiedmechanism/inputcontrol/HiSeqcontext, notcompleteAM/VOR procedural equivalence. OtherSI/ProtocolExchange/correction pointers notopened/adopted thispass.

The graph now starts with source10µgDNase-treated totalRNA, fragmentation and Antarctic3′repair/columns, then eight OED rounds and a ninth finalOEwithout dephosphorylation. Actual periodate/lysine/ethylene-glycol supplies are molecular inputs, rSAP and5′PNK are catalysts, ATP is separate from PNK. Released residue-derived products stay copresent until actual column separation, without a quantitative debris/recovery claim. SourceStep18post-PNKcleanup elutes8µL before the actualStep193′adapterligation16°Covernight and sourcekitfinishing. The source-positive kit continuation constructs DNA-library material; sequencing is not attached to the RNAintermediate. Historical adapters, downstream dual-ligation/RT/PCR/workups, exact kitstockcount and wholeDNA remain unassembled. Synthetic fluorescent control-adapter sequence is not borrowed into the sequencinglibrary. RNA3′OH/3′Pclasses are preserved through finalPNK/columnmetadata. A separately reported associated-manuscript untreated-input library branch is retained as an opaque sourcekit/controlloading interface; its earlier end handling is unknown and does not borrow treated OED/PNKconditions. Selected library-to-run contributions and untransferred stocks are explicit; actualtreated/controlrun grouping and rawlength/indexmask remain unknown.

PublishedProtocolStep16literally says5′dephosphorylation, while its sectionheading says5′PHOSPHORYLATION and the table suppliesATP plusT4PNK3′phosphataseminus. The model uses sourceheading/ATP-supported5′kinase direction and preserves the printed wording difference. Selectedpublishedprotocoluses20mMperiodate and30minPNK. The associatedmanuscript gives10mMperiodate in the synthetic-model context and60minPNK in Nm-seq; those values are not merged into this selectedpublishedsupplementary route or called a confirmed final-paper error. CompleteAM/VORreconciliation remains open.

The normal graph publication gate passes for this source-qualified preparation,
with unknown kit geometry/states computed as unresolved. This does not establish
whole-library sequence, assay performance, purity or complete molecular validation.
No required source item was excluded or covered without evidence. Earlier prefix-only
notes describe history. Mandatory bundle scrapers ran during this capped pass; no
negative sequence-disclosure or complete linked-source audit is claimed.

## Molecular presentation review — 17 November 2026

Re-read published SupplementaryProtocol1 MOESM3, printed PDFpp1–3, steps1–19
and reagent tables, and associated manuscript XML71–77/117–133 for conditional
terminal chemistry, the source synthetic13-mer model and qualified readout context.
Mandatory whole-bundle primer scraping was rerun. The source's synthetic fluorescent
adapter remains a calibration reagent, not a substituted E7330S library oligo.
No extra historical kit or ProtocolExchange original was opened in this bounded pass.

The page now leads with a connected molecular class walkthrough: fragmented RNA,
3′repair, eight OED cycles, final OE without dephosphorylation, 5′phosphorylation
that preserves the3′block, source3′ligation, opaque directional DNA-library
completion and sequencing. The full repeated reagent/fraction graph remains in
an expandable detail. Actual biological sequence, modified sites, quantitative
cycle efficiency and complete kit polymers remain unassigned.

A separate mechanism view uses the **published synthetic13-mer pair**
`ACGCGCACCCCCU` / terminal `Um` to show one conditional oxidation → elimination →
dephosphorylation cycle. It reuses EndPath rather than manually deleting bases.
This is an inferred mechanism illustration of source model oligos, not the tissue
RNA library, a new genomic example or a claim that all assay reactions convert
quantitatively. The synthetic assay's10mM periodate context is not imported into
the preparative protocol's20mM recipe. Released residue-derived material remains
copresent until physical cleanup; source shape/amounts of those products are not
invented. Published wording/version differences remain visible. No missing-
information conclusion or full chemistry certification is claimed.

The step 18 column eluate is the step 19 ligation precursor. The graph now carries its two 5′-phosphorylated RNA classes into ligation. In the conditional product view, the Nm-ended class receives the 3′ adapter and the susceptible class retains its blocking 3′ phosphate. The diagrams leave biological sequences, actual ligation occupancy and exact kit adapter ends unresolved. [Dai et al., Supplementary Protocol 1, steps 14–19](https://doi.org/10.1038/nmeth.4294)

## Primer annealing and the 5′ adapter step

Published Supplementary Protocol 1, step 19, names NEBNext E7330S and
retains the study’s overnight 3′ ligation. The later NEB E7330 manual
v9.0 (July 2025), sections 2–3, explains how RT primer annealing makes
excess free 3′ adapter less available to the following 5′ ligation.
These are now separate graph steps. Annealing leaves the complexes in
the reaction mixture. The manual serves as a reference for reaction
order. Historical oligo identities, exact conditions and occupied joins
remain open.
[Published supplementary protocol](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.4294/MediaObjects/41592_2017_BFnmeth4294_MOESM3_ESM.pdf)
[NEB small RNA manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7300_e7330_e7560_e7580.pdf)

### Scope of the differential ligation validation

Supplementary Note 1 compares modified and unmodified model RNAs
after oxidation and elimination without dephosphorylation. It supports
showing a ligation junction for the selected retained Nm-ended class
and a blocked 3′ phosphate on the shortened class. The model
reaction uses a fluorescent validation adapter. The preparative
adapter is drawn as the inferred NEBNext 3′ SR adaptor (section below).
[Published supplemental figures and notes](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnmeth.4294/MediaObjects/41592_2017_BFnmeth4294_MOESM1_ESM.pdf)

## Untreated-input library

The associated manuscript applies the named NEBNext Small RNA kit
and overnight 3′ adapter ligation to both treated and untreated
fragments. The diagram now starts the control branch with its own
RNA and kit supplies. The same later NEB guide reference used for
treated RNA shows 3′ ligation, primer annealing, 5′ ligation, reverse
transcription and PCR in the control branch. The control's earlier
end handling, ligation temperature, exact oligo orders and run
grouping remain open.
[Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC5712428/) ·
[NEB small RNA manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7300_e7330_e7560_e7580.pdf)

### Treated and untreated library inputs to the sequencer

The associated manuscript, Nm-seq Methods, reports HiSeq 2500 cluster generation at 10 pM per sample with TruSeq Rapid PE Cluster, Rapid SBS and Multiplex Sequencing Primer kits. Both branches now show the physical transfer of the selected library. The diagram leaves template hybridization, primer loading and study pool membership unresolved. [Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC5712428/)

## Inferred NEBNext small-RNA oligos (2026-12-20)

🟡 Supplementary Protocol 1 step 19 names the NEBNext Small RNA Library
Prep Set (E7330S) with an overnight 16 °C 3′ ligation. Its oligos are
standard vendor chemistry. The NEB E7300 manual v5.0 (May 2018) oligo
table (bundle `source_pdf_6eacc5a50f5893acd9df.pdf.txt`, lines 1170–1300)
prints the shared SR oligos verbatim:

| Oligo | Order |
|---|---|
| 3′ SR adaptor | `5′-rAppAGATCGGAAGAGCACACGTCT-NH2-3′` |
| SR RT primer | `5′-AGACGTGTGCTCTTCCGATCT-3′` |
| 5′ SR adaptor (RNA) | `5′-rGrUrUrCrArGrArGrUrUrCrUrArCrArGrUrCrCrGrArCrGrArUrC-3′` |
| SR primer | `5′-AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCG-s-A-3′` |
| Index primers | `5′-CAAGCAGAAGACGGCATACGAGAT-[6-nt index]-GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC-s-T-3′` |

Three study-specific observations support these as the drawn
oligos. The manuscript's fluorescent ligation-assay adaptor has the same
`rApp` 3′ SR body. The Read 1 trimming target
`AGATCGGAAGAGCACACGTCTGAACTCCAGTCA` is the 3′ adaptor plus the index-primer
arm. The Read 2 target is the exact reverse complement of SR primer plus
5′ adaptor. The model therefore draws these adapters, the RT primer and
both PCR primers as inferred through ligation, RT and PCR, in both the
enriched and untreated-input libraries. The index member, cycle numbers and
loaded sequencing primers are not reported. The 2018 corrigendum's
mispriming concerns this original adapter set and does not change the
drawn bases.
