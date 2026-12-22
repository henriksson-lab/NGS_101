# NEAT-seq

Defining original: **NEAT-seq: simultaneous profiling of intra-nuclear proteins, chromatin accessibility and gene expression in single cells**, DOI[10.1038/s41592-022-01461-y](https://doi.org/10.1038/s41592-022-01461-y).

Capped source/model pass,2026-10-29. Private and incomplete;structural graph validity is separate from source completeness. No missing-information claim has passed the two-reader gate.

## Originals inspected

- `s41592-022-01461-y_41592_2022_1461_MOESM1_ESM.pdf`: Published SI Protocolv1.0 pp4–6, AppendixIVp10: fixation/permeabilization/block/wash, fiveNPC hashing aliquots/pool/TF stain, Multiome transposition/continuation, preamp primer spike,22uL reporterPCR,0.6x/75uL transfer/1.2xSPRI, terminalddC block, reporter/index oligos and phosphorothioates. Rendered originalp10 verifies all displayed oligo notation.
- `s41592-022-01461-y_41592_2022_1461_MOESM3_ESM.xlsx`: Published TableS4: antibody barcode36nt members and separate HTO/antibody-concentration contexts. Table values not assigned to generic protocolv1.0 unknown hash members.
- `s41592-022-01461-y_PMC11192021.xml`: Explicit author manuscript (not finalVOR); Methods94–144: source antibody–streptavidin/biotin versus BDdirect conjugation, EcoSSB/no intermediatepurification, blocked DNA ddC, MultiomeRevA/35uL continuation, barnyardversusCD4 handles/run contexts. Used only separately qualified,not to override publishedSI22uL orHTONextera design.

## Chemistry and scope

🟢 The default local graph follows the published supplementary protocolv1.0. It fixes cells1.6%PFA2min,quenches withglycine5min,washes,permeabilizes with NP40/Tween/digitonin and performs actual pellet/wash separations. DNA blocking uses source random30mer material with a terminal dideoxycytidine. The local strand retains an actual terminalC nucleotide with blocked sugar/no3′OH,not a C3 spacer or backbone deletion. Whether the source30mer designation includes the finalddC is left unassembled; no31nt orN29C whole string is silently invented.

🟢 Antibody DNA is pre-associated with EcoSSB. The local state carries that qualitative protein association and physical source oligo;it does not calculate saturating occupancy,nuclease resistance or perfect retention. Source incubation/staining buffer is carried directly into staining without an invented intermediate purification. Initial free DNA block is washed before subsequent staining;it is not replenished where the source warns it may compete forSSB.

🟢 Five disjoint nuclei aliquots receive five distinct NPC hashing antibody preparations,then are washed and pooled. They are not five copies of every nucleus,nor five aliquots receiving one identical hash reagent. TF staining follows pooling,then washes,nuclei buffer and Flowmi filtration. The generic sourcev1.0 protocol is not assigned a specific accepted-manuscript cell sample or concentration experiment.

🟢 Source Multiome transposition precedes its historical partition/RT/recovery continuation. ADT/HTO preamp primers are added during step4.1. Separate manufacturer GEX/ATAC continuations remain coarse and source-qualified. ReporterPCR uses22µl preamp+25µlNEBNextHiFi+3µlprimers in the publishedSI,not35µl from the accepted manuscript. Source first0.6xSPRI keeps supernatant;75µl is transferred,untransferred material remains explicit. Added28µlSPRI yields source1.2xfinalselection;ethanol wash and20µlEB elution recover reporter libraries. No ideal class purity or universal molecule recovery is assumed.

🟢 Published ADT oligo `CAGACGTGTGCTCTTCCGATCT[12bp UMI][36bp Barcode]AAAAAAAAAAAAAAAAAAAAAAA*A*A`;HTO `GGCTCGGAGATGTGTATAAGAGACAG[12bp UMI][36bp Barcode]AAAAAAAAAAAAAAAAAAAAAAA*A*A`. The25A tail has the two printed terminal phosphorothioate bonds. Reporter UMI12,antibody identity36,HTO sample identity,library8bp indexes and kitcellbarcode are distinct meanings. N36 represents an unassigned source member,not random de novo antibody identity.

🟢 Published preamp primers `CAGACGTGTGCTCTTCCGATC` and `GGCTCGGAGATGTGTATAAGAGACAG`. Index primers: P5 `AATGATACGGCGACCACCGAGATCTACAC[8bp index]ACACTCTTTCCCTACACGACGCTCTTCCGAT*C*T`;ADT P7 `CAAGCAGAAGACGGCATACGAGAT[8bp index]GTGACTGGAGTTCAGACGTGTGCTCTTCCGAT*C*T`;HTO P7 `CAAGCAGAAGACGGCATACGAGAT[8bp index]GTCTCGTGGGCTCGGAGATGTGTATAAGAGAC*A*G`. These modifications belong to supplied oligos,not all amplified copies. Full PCR junctions,kit strand geometries and read-primer landings remain unassembled.

Version scope: the inspected main is an accepted author manuscript. It describes35µl preamp for reporterPCR and Truseq handles for barnyardHTOs,whereas publishedSIv1.0 uses22µl and generic NexteraHTOs. Those are separately qualified versions/contexts,not a confirmed publication error and not a merged recipe. Its barnyardADT MiSeq28/48/8/8 and NextSeq550 ATAC/RNA contexts are recorded as conditional source information;no run is assigned to the generic publishedSI graph without verifying applicability. Published main and historicalMultiomeRevA remain pending.

Component ancestry: publishedSI explicitly directs continuation of10xMultiome with local reporter modifications. Source EcoSSB–oligo association and intracellular blocking/staining are independently source-owned; no DOGMA/TEA/ASAP recipe is imported from endpoint similarity.

## Deferred originals and questions

- Full published main finalMethods and accepted-manuscript applicability; no whole-version equivalence assumed
- Historical 10xMultiome RevA original and source-specific whole capture/product/end/read geometry
- Actual experimental index members and exact randomblock/terminalddC count convention
- Remaining directly linked sources and independent source review

## Validation

Local source transcription and physical branch/state checks are recorded in the source-review JSON. Full chemical products,library completion and complete source coverage are not established.

## Bounded unlinked-page adjudication (2026-10-30)

🟢 Published protocolv1.0 specifies one1ul20uM preamplification primer mix. The model now consumes that actual prepared mixture and produces its known ADT and HTO primer components, rather than treating them as independent fresh additions. Each reporter PCR separately receives its actual3ulF+R primer mix and25ul2xNEBNextHiFi master stock. Known PS-modified P5/P7 primers and co-present enzyme/nucleotide/buffer classes arise from those stocks, without duplicate doses or a new undocumented premix. Exact source experimental index values remain unassigned.

Antibody-DNA reagents are now typed as molecular conjugates with source-known partial DNA states, rather than plain oligos. EcoSSB association, distinct disjoint hash tubes, wash/pool order and absence of an intermediate antibody-SSB purification are retained. Final TapeStation/Bioanalyzer analytical material is separated from the retained reporter production library; assay amounts and loaded fraction remain unassembled.

The runtime all-node source declaration was removed: enumerating model nodes is not independent evidence review. No replacement source coverage was generated, and the original explicit unassembled SourceItem remains required and uncovered. Full historical Multiome/whole-library obligations remain unresolved. PublishedSI22ul versus separately qualified AM35ul and HTO-handle/experiment differences are preserved; no source recipe is merged or promoted. This remains a private incomplete preview, not a finished public page.


The private model now follows the ADT and HTO tag regions into their separate 22 µl reporter PCR aliquots. Appendix IV’s P7 indexing primers end in sequences that match the corresponding reporter handles. The model calculates those reporter-side matches on conditional duplex precursors. It retains a symbolic Multiome-side region because the source-reviewed material does not establish a complete P5 footprint or full library junction. The two indexing reactions retain their independently prepared reagent mixes. [NEAT-seq Supplementary Protocol v1.0, steps 10–11 and Appendix IV](https://www.nature.com/articles/s41592-022-01461-y)

The private v1.0 workflow retains the inferred P7 primer-derived end and
reporter features after ADT and HTO indexing PCR, through selection and
library QC. The selected index value and the opposite Multiome-side
junction are still unassigned. The phosphorothioate links belong to the
supplied primers and are not assigned to copied DNA.

## Rev A pre-amplification handoff

NEAT-seq Supplementary Protocol v1.0 step 10 adds the ADT/HTO primer mix to
step 4.1 of the Multiome workflow. The historical 10x Genomics CG000338 Rev A
guide identifies the kit Pre-Amp Mix and the separate Pre-Amp Primers in
step 4.1, then specifies PCR in step 4.2 (p. 44). The private model now follows
both vendor stocks and the locally added reporter primers into that PCR.
The exact native primer sequences, occupied precursor strands and
Multiome-side reporter structure remain open. [10x Genomics CG000338 Rev A](https://assets.ctfassets.net/an68im79xiti/5tnYerYC4FdDwYK0hlcfWj/cc46120ef02327249b5c42f24f44d699/CG000338_ChromiumNextGEM_Multiome_ATAC_GEX_User_Guide_RevA.pdf#page=44)

## Delegated Multiome ATAC library and CD4 readout

The published Supplementary Protocol v1.0 continues the ATAC branch
through the standard Multiome protocol. The associated Methods specify
Rev A and its recommended ATAC sequencing configuration on NextSeq 550.
The exact guide CG000338 Rev A, §5.1–5.2, separates sample-index PCR from
two successive SPRIselect fractions. The first step retains the supernatant
and the second recovers DNA from the beads. Appendix p. 80 gives the
P5-to-P7 ATAC architecture with the 16-base cell barcode, spacer,
genomic fragment and 8-base sample index. The selected index identity
and occupied contacts in the NEAT pre-amplification mixture remain open.

Rev A recommends 50-base Read 1 and 49-base Read 2. On NextSeq 550 the
i5 stage has eight dark cycles followed by 16 imaged barcode bases.
The i7 read is eight bases for sample assignment. The native CD4
memory ATAC lane GSM5396332 links SRR14882988 on NextSeq 550. Its RunInfo
spots average about 59 deposited bases, which cannot assign the original
cycle mask or allocation across application and barcode reads. The
generic ATAC guide route, its archived experiment and the separate
reporter workflows retain their respective source scopes. No reads were
sampled.
[Defining article](https://www.nature.com/articles/s41592-022-01461-y)
[Exact delegated Rev A guide](https://assets.ctfassets.net/an68im79xiti/5tnYerYC4FdDwYK0hlcfWj/cc46120ef02327249b5c42f24f44d699/CG000338_ChromiumNextGEM_Multiome_ATAC_GEX_User_Guide_RevA.pdf)
[Exact CD4 ATAC record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5396332)
[Official RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=GSE178707)

## Separate gene-expression library readout

The associated study Methods specify the recommended Multiome RNA
sequencing configuration. CG000338 Rev A §7.5–7.6 separates dual sample
indexing from the final two-stage SPRIselect recovery. Its Appendix p. 81
specifies the standard regional cDNA architecture. The private model
carries that inferred architecture through the two cleanup fractions.
The recommendation gives a 28-base Read 1 covering the 16-base cell
barcode and 12-base UMI, a 90-base Read 2 for transcript sequence, and
two ten-base sample indexes. Actual native index members and occupied
primer sites remain open.
[10x CG000338 Rev A](https://assets.ctfassets.net/an68im79xiti/5tnYerYC4FdDwYK0hlcfWj/cc46120ef02327249b5c42f24f44d699/CG000338_ChromiumNextGEM_Multiome_ATAC_GEX_User_Guide_RevA.pdf)

## Antibody reporter readout and retained library

The associated manuscript’s “Single cell library preparation and sequencing”
section reports the barnyard ADT MiSeq configuration (28-base R1, 48-base
R2, and two 8-base index reads). The matching 12-base reporter UMI and
36-base reporter identity after the partial R2 handle support the inferred
reporter assignment to R2. The Multiome-side R1 assignment is also
inferred. The exact local landing remains open. This configuration is
presented as a separate experiment beside the generic supplementary v1.0
P7-side copy. Accessibility and gene expression retain their own read
assignments and diagrams.

## Complete reporter library and remaining source hold (2026-12-20)

🟡 The ADT and HTO reporter libraries are now assembled end to end. The
Multiome gel-bead primer (CG000338 Rev A Appendix: partial Read 1,
16-base cell barcode, 12-base UMI, dT30VN) pairs with the reporter
poly(A) and copies the reporter. The Appendix IV P5 index primer lands on
the partial Read 1 and the ADT or HTO P7 primer lands on the reporter
handle, giving P5–i5–Read 1–cell barcode–UMI–dT30–reporter identity–reporter
UMI–Read 2 site (TruSeq for ADT, Nextera for HTO)–i7–P7.

The `unassembled` hold stays uncovered. Only the PMC accepted manuscript
of the main article is cached; the published version of record
(Nature Methods 2022, https://doi.org/10.1038/s41592-022-01461-y,
PDF https://link.springer.com/content/pdf/10.1038/s41592-022-01461-y.pdf)
returned a challenge page and the host is in cool-down. Under the
2026-12-20 rule the accepted manuscript cannot substitute for it.
