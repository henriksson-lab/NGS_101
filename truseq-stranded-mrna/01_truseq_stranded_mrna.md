# TruSeq Stranded mRNA

## Sources read and version scope

🟢 Illumina, *TruSeq Stranded mRNA Reference Guide*, document **1000000040498 v00, October 2017**. The source defines the workflow, optional controls and both HS/LS handling branches. Located readings include overview 174–258; capture/fragmentation and first strand 595–1004; SMM and cleanup 1005–1240; A-tailing and ligation 1245–1677; PCR and final cleanup 1775–1885; separately purchased components 2099–2135; inline controls 2490–2567. Line references are to the registered PDF's text twin.

🟢 Illumina, *Illumina Adapter Sequences*, document **1000000002694 v22, September 2025**, CD section 21090–21244. It prints both complete adapter templates and D-index members. This is positive source information, not a claim that an historical reagent lacked sequences. Its later revision does not establish the exact adapter revision in a 2017 preparation.

🟢 Illumina, *Index Adapters Pooling Guide*, **1000000041074 v17**, [TruSeq Kits](https://support-docs.illumina.com/SHARE/IndexAdaptersPooling/Content/TruSeqPoolingGuidelines.htm), local body 135–259 and footer 299 onward. This current page identifies compatible UD, CD and single-index component families, plate versus tube formats, and CD single- or dual-index use. Compatibility does not select a particular component, D member or acquisition recipe.

The full source-bundle oligo scraper was run before these readings. It is a reading aid; the sequence templates were checked in the original adapter-guide section.

## Selected workflow

The schematic selects the standard **HS handling branch**, **SuperScript II** from the listed reverse-transcriptase options, and omits optional inline DNA controls. Protoscript II is another option in the source. HS/LS handling and the separately purchased adapter component are distinct choices: the overview illustrates LS single indexing and describes HS dual indexing, while Appendix A names RNA UD, CD and single-index components.

1. Oligo-dT magnetic beads capture poly(A)-containing RNA twice. Supernatants and washes are discarded. Their composition is not equated to all and only non-polyadenylated RNA.
2. Elevated-temperature divalent-cation fragmentation and random priming occur during the second elution (Elution 2-Frag-Prime program, 94 °C for 8 min; v00 lines 716–719). The source does not establish a universal fragment length; Appendix B offers alternate fragmentation conditions.
3. Random-hexamer reverse transcription with FSA/Actinomycin D makes antisense first-strand cDNA (Synthesize 1st Strand program 25 °C 10 min, 42 °C 15 min, 70 °C 15 min; lines 944–948).
4. SMM removes the RNA template and uses RNase H/DNA polymerase I with dUTP to make the marked second strand (16 °C for 1 h; line 1147). The source states that the resulting cDNA is blunt-ended. **There is no additional standalone end-repair reaction between this step and A-tailing.** The inline-control table assigns end repair and 5′ phosphorylation to SMM.
5. AMPure purification retains cDNA, discards nonretained supernatant/washes and elutes the recovered material.
6. ATL adds one 3′ dA to the blunt ends (37 °C 30 min, then 70 °C 5 min; ATAIL70, lines 1284–1300). The source describes complementary single 3′-T adapter ends; 🟡 the adapter reagent is drawn as the complete v22 TruSeq CD forked adapter (P5–i5–Read 1 strand ending in the 3′ T, paired over 12 bases with the Read 2-side–i7–P7-complement strand), inferred standard Illumina chemistry under the 2026-12-20 rule.
7. LIG ligates the separately purchased **indexed adapters**. Ligation runs at 30 °C for 10 min (LIG program, lines 1486–1488); STL stops it. Two sequential AMPure cleanup rounds precede PCR.
8. PPC anneals to adapter ends and PMM selectively enriches adapter-bearing fragments using the source's PCR program: 98 °C 30 s; 15 cycles of 98 °C 10 s, 60 °C 30 s, 72 °C 30 s; 72 °C 5 min (lines 1781–1786). Polymerase does not copy past dUTP. Indexes were installed by ligation; this is not an additional generic index-PCR recipe.
9. A final AMPure purification recovers the library. Quantification, normalization and pooling follow outside the construct-changing schematic.

The RNA degradation products, residual single-strand/under-adapted material and individual cleanup losses are not assigned complete physical removal. The guide says zero-adapter fragments do not hybridize to flow-cell primers and one-adapter fragments cannot form clusters; that functional exclusion is not a demonstrated physical discard at ligation or PCR. Marking the second strand quenches its amplification; it does not prove immediate destruction of the complete strand.

## Conditional CD reference and readout

🟢 The v22 source gives these full CD templates, with placeholder indexes as printed:

- i5 adapter: `AATGATACGGCGACCACCGAGATCTACAC[i5]ACACTCTTTCCCTACACGACGCTCTTCCGATCT`
- i7 adapter: `GATCGGAAGAGCACACGTCTGAACTCCAGTCAC[i7]ATCTCGTATGCCGTCTTCTGCTTG`

The preceding insert-derived dA is shown separately in the source's parenthesized example. D701–D712 and D501–D508 give 8-nt families. The molecular features identify i5/i7 as sample indexes; no individual D member, pairing or uniqueness claim is selected.

🟡 The schematic's complete **RNA CD reference duplex** uses those later source-positive templates as a compatible endpoint. Historical reagent-version assignment remains conditional, and constructor defaults preserve inferred styling. The biological interval is variable, not a literal 42-nt insert.

🟢 The workflow guide states that Read 1 maps antisense to the original RNA and Read 2 maps sense. It delegates cluster generation/sequencing to the chosen platform. The model has not selected acquired read lengths, single- versus paired-end acquisition, index masks or a physical index-2 priming mechanism. It therefore does not turn adapter compatibility into an acquisition claim or assign one universal index-2 primer.

🟡 The v00 guide names PCR Primer Cocktail (PPC) without bases. Under the 2026-12-20 standard-vendor-chemistry rule the graph draws the standard P5 (`AATGATACGGCGACCACCGA`) and P7 (`CAAGCAGAAGACGGCATACGA`) amplification primers, inferred. The P7 contact is checked on the 3′ P7 complement of the ligated antisense strand; the P5 primer binds the copied P5 fork.

## Linked-source obligations

The review remains **in progress**, with no accepted missing-information claim. Fresh inspection of actual PDF annotations and text identifies:

- Pooling text names document 1000000041074, but the PDF's annotation also targets the older `truseq-library-prep-pooling-guide-15042173` landing page. The current v17 topic is read; comparison with that actual older linked target remains pending.
- The guide names a NextSeq/MiniSeq pooling bulletin, the sequencing-library qPCR guide 11322363, IEM guide 15031335 and quick card 15037152, Custom Protocol Selector, Local Run Manager/BaseSpace documentation, and a customer-sequence-letter endpoint. These targets are not counted as read merely from their titles or links.
- The checklist link literally contains `150XXXXX`; no exact completed checklist identifier or unavailable document is invented from that placeholder.
- Supporting platform dilution/denaturation/system guides depend on a platform selection that has not been made. That selection question is not an identified unavailable historical primer document.
- Remaining supporting sections, optional controls and alternative index families retain source-specific review boundaries. A read of the CD section does not exclude an entire vendor manual or support site.

The source checklist preserves earlier independent readings and records fresh bounded checks. Neither an unselected index nor a source-compatible reference endpoint closes the linked-source gate.

## CD fork geometry before PCR

The v22 RNA CD reference oligos pair through a 12-base stem and leave one
3′ T. Joining this reference at both insert ends produces two forked strands.
The example marks both dA junctions, retains both index regions, and keeps
the dUTP-marked strand in the ligated material before selective PCR. The
inferred PPC P7 primer contact is placed on the antisense strand; each library's
D5xx/D7xx index pair is a per-sample choice.

## Ligation stop and transfer to PCR

The version 00 reference guide's ligation procedure adds Stop Ligation
Buffer after incubation. Its cleanup procedure then specifies two
AMPure rounds and transfer of 20 µl of the cleared second-round
eluate into the PCR plate. The schematic now records the quench
and the transfer as separate transitions and leaves the fate of
any untransferred eluate unassigned.
[Illumina reference guide](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqstrandedmrna/truseq-stranded-mrna-workflow-reference-1000000040498-00.pdf)


The guide carries random-hexamer priming from the FPF fragmentation
mixture into first-strand synthesis. Library enrichment uses the one
named PPC cocktail. Its two priming roles share that stock and are drawn as
the inferred P5/P7 amplification primers.

### Analytical aliquots and normalization

The v00 guide separates qPCR quantification from the size and purity
check. The schematic uses its Agilent DNA 1000 option for sizing and
uses the qPCR concentration to normalize the selected DCT aliquot to
10 nM. It follows the unpooled branch before instrument-specific
denaturation and loading.
[Illumina Sequencing Library qPCR Quantification Guide, Rev. C](https://jp.support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/qpcr/sequencing-library-qpcr-quantification-guide-11322363-c.pdf)
