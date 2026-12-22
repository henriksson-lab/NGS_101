# GBS — original genotyping-by-sequencing

Elshire et al.(2011), *A Robust, Simple Genotyping-by-Sequencing (GBS) Approach for High Diversity Species*, defining DOI https://doi.org/10.1371/journal.pone.0019379 .

## Inspected originals

🟢 Published PMC3087801 main Methods79–109, Fig1/2 captions and Discussion195–203; published TextS1 (`pone.0019379.s001.docx`, optimization/adapter-titration sections); published TableS1 (`pone.0019379.s004.docx`, complete96barcode list). Three originals substantively read within the capped pass. Mandatory scraper rerun after acquisition; full strings, lowercase placeholder notation and absence of adapter5′phosphate checked against those originals. FigureS1/S2 alias downloads failed; these uninspected electrophoresis figures are not claimed to omit chemistry. No recursive predecessor/vendor chase or two-reader absence audit.

## Source adapter chemistry

🟢 GBS uses two different, fully complementary adapter types, not a divergent Y adapter. All four ordering strands are **unmodified without5′phosphate**, as explicitly stated in Discussion197. ApeKI makes5′cohesive ends compatible with source `CWG`; W denotes A/T. The private component view selects CAG, one allowed member, without assigning its fraction or predicting which genomic sites were cut. Methylation sensitivity/sequence alone does not establish quantitative cleavage.

The barcode top has canonical `illumina.TRUSEQ_READ1` plus4–8nt sample barcode. Its bottom is `CWG` plus reverse-complement barcode and reverse-complement canonical body. CTCC, a4nt member from published TableS1, is selected for the component example; no experimental sample/well assignment is inferred. The common-adapter bottom is `C` plus canonical `illumina.PE_READ2_ARM`; top is `CWG` plus its reverse complement. PCRA is canonical `illumina.NEBNEXT_UNIVERSAL_PRIMER`; PCRB is `illumina.P7` plus `CGGT` plus the common-adapter bottom. Whole printed equations, common strands and PCR bodies are original-dependent checks that skip when originals are absent.

Three precisely scoped sourceguard exemptions are explicit: two CTCC barcode-adapter strands assembled from the main's equations and TableS1, and the common-top CAG member of the printed CWG class. They are source-defined component expansions rather than contiguous literal resolved strings. Strict global matching remains unchanged; no synthetic source twin or claimed study-specific molecule/ratio. Independent review verified the complete barcode equations,CTCC TableS1 membership,CAG as a valid CWG member,both common strands and both PCR primers,with no study-specific molecule/ratio inferred. This critical implementation review is not an absence audit. The common bottom and both PCR primers are checked directly.

🟢 Selected ligation seals the genomic5′phosphate–adapter3′OH junction; the opposing adapter5′OH–genomic3′OH junction remains unsealed. The local `NickedFragment` represents that selected class, not universal ligation success. Its selected PCR descendant is a different object: copying does not ligase-seal the original5′OH nick. Original templates and displaced/unligated adapter strands persist physically until actual recovery. Unknown whole genomic ends, displacement/copy products and exact run-primer geometry remain unassembled.

Barcode/common, barcode/barcode and common/common end-type classes remain possible; both orientations of the heterotypic class are retained. Input1:1adapter mixture is not a predicted50%yield or population distribution. Source homotypic flowcell/readout limitations are historical qualitative statements, not inferred physical purification of homotypic molecules or a universal modern-instrument rule.

## Operational route and fractions

🟢 Barcode and common stocks are annealed separately, quantified through separate PicoGreen analytical aliquots, mixed1:1 and dried into wells before genomic DNA is added and dried. Thus adapters are already present during ApeKI digestion75°C2h. T4 ligase/ATP is added afterward for22°C1h;65°C30min inactivation follows. The source explicitly distinguishes this sequential single-well route from simultaneous digestion/ligation because the enzyme temperatures differ. No fresh adapters are introduced after the digestion in the local graph.

Five microlitres from each50µl well enter the48/96plex pool, leaving independent remainders with unassigned later fate. Main105 specifies QIAquick PCR purification and50µl elution; Fig2 caption instead calls the step a size-exclusion column to remove adapters. Both source wordings are retained: the local model selects explicit main105, without asserting cartridge equivalence or treating the caption as a proven publication error. TextS1 titration cleanup also names Qiagen PCR cleanup; its separately optimized200ng/adapter-titration conditions are not copied into the100ng multiplex route.

Two microlitres of pooled DNA enter Taq PCR, with an independent eluate remainder. Initial72°C5min supports source fill/copy before98°C and18cycles; Discussion197 also allows displacement during assembly/early heating, so the model predicts no universal fill-time or efficiency. New copies, original nicked templates and all end-type backgrounds remain distinct. PCR purification/30µl elution precede a separate1µl Experion aliquot. The size profile/dimer assessment determines acceptance or reconstruction; it is **not a fragment-size excision**. Source170–350bp profile and∼128bp dimer observations do not become exact molecule lengths or a selection filter.

## Readout and provenance limits

🟢 Main109 reports GenomeAnalyzerII single-end86nt sequencing and inline4–8nt sample tags; no separate indexing read is added. Later64nt computational trimming/polyA padding, genotype filtering and imputation do not physically modify DNA. Discussion203's source explanation of homotypic limited-readout/cluster behavior remains separate from the local selected-copy relation and does not establish yields.

Main71/Discussion191 explicitly contrasts and develops the earlier Baird2008 RAD barcoding strategy, while removing its random shearing, size excision and divergent-Y path. This supports a scoped developmental relationship, not import of that molecular recipe. Historical Illumina/Bentley2008 and source product guides remain deferred. The private graph/source class model is incomplete; no finished schematic, accepted source absence or complete chemical-validation claim.

## Bounded operational follow-up

🟢 Published main Methods105–109 and Discussion197 were reread for the actual operational supplies and fractions. The added30µl ligation solution supplies both T4 ligase and ATP, with its buffer; functional components are views of that same solution, not extra doses. The50µl PCR contains the actual Taq master mix and25pmol of each primer; polymerase, nucleotide and buffer functions derive from that mixture. ApeKI buffer and the source3.6U enzyme are explicit inputs.

The1µl Experion aliquot is separated from the30µl PCR eluate. A later loading allocation derives from the retained material; its quantity and unused remainder are unassigned. The acquired Read1 length is86nt. These operational declarations do not resolve the original historical-readout/whole nicked-library geometry hold. No source-absence claim is accepted.

## PCR contacts after end filling

Published Methods 105–107 prints PCRA and PCRB and describes the initial extension. Discussion 197 describes filling from recessed genomic 3′ hydroxyls after displacement or dissociation of the unligated adapter strands. The graph now consumes the actual nicked PCR aliquot in a recessed-end extension and passes the resulting mixture directly to thermal cycling. The representative filled barcode/common duplex preserves the two locally known ApeKI boundaries and leaves the genomic interior unspecified. Both primers pair inward on that duplex. Extension copies the ligated adapter templates into the newly continuous strands. Residual nicked molecules and free or displaced adapters can remain in the mixture. The source leaves the timing and extent of end filling open. The timing mechanism cited to [Vos et al. 1995, reference 33](https://doi.org/10.1093/nar/23.21.4407) was reviewed on p. 4410. Vos proposes both heat-driven adapter-strand dissociation and polymerase displacement. The copied GBS duplex is compatible with either route. The source does not assign which route operates for the selected molecule.

## The common-adapter junction, 2026-12-04

Methods and Figure 1 print the two common-adapter orders, and the Discussion specifies that the adapters lack 5′ phosphates. For the selected CAG adapter stock, ApeKI cleavage at `G/CWGC` leaves the compatible CTG genomic overhang and the adjacent genomic C:G pair. Both local postligation views now preserve that pair, the sealed adapter 3′-OH–genomic 5′-phosphate junction, and the separate genomic 3′-OH and adapter 5′-OH ends at the nick. The common stock has the cohesive end on its opposite ordering strand from the barcode stock. These component views leave actual fragment identities, end-class frequencies and first-copy timing open. No reads were sampled. [Elshire et al., Methods and Figure 1](https://doi.org/10.1371/journal.pone.0019379) · [NEB ApeKI cut site](https://www.neb.com/en-ca/products/r0643-apeki)

The conditional Genome Analyzer II view uses the period PE1 sequence to place the primer immediately upstream of the example inline barcode. The check uses the [Illumina v22 obsolete paired-end DNA oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsPairedEndDNA.htm) and the [cited Bentley method](https://doi.org/10.1038/nature07517), printed pages 53–54, Figure 1b,c. The actual run stock, surface strand inventory and homotypic product occupancy remain open. Elshire’s 86-base acquisition precedes the 64-base analysis boundary.

### Inferred molecular continuity

🟡 The alternative source CWG adapter produces the second compatible ApeKI remnant. The page derives the inferred alternate read-through of CAGC or CTGC after the same sample barcode without changing the PE1 register. Bentley delegated Supplementary Methods and actual flow-cell chemistry remain open. No reads were sampled before delegated source review.
## Bentley cluster preparation supplement

The NLM archive links the original Experimental Methods directly to
Bentley et al. Its cluster-creation and processing sections distinguish
single-read surface oligos A/B from paired-read oligos C/D and describe
Read 1 priming with the same PE1 sequence printed by Elshire. This makes
Bentley's PE1 route a relevant reference for the selected heterotypic
cluster. The model separately tracks cleavage of the surface tether,
blocking exposed 3′ ends, and strand separation before transfer. It
keeps the common–common class available in a supplementary view.

Elshire reports one 86-base acquisition. The exact GBS flow cell,
cleavage stock and native occupied surface strands remain unassigned.
Bentley sends the reader to a Genome Analyser operating manual for
instrument handling. The cited revision is unresolved, so this pass
did not sample reads.
[Bentley Experimental Methods, NLM archive](https://pmc-oa-opendata.s3.amazonaws.com/PMC2581791.2/NIHMS2586-supplement-1.doc)

A period forum post lists two candidate manuals by filename,
`11251649_Genome_Analysis_User_Guide.pdf` and
`GenomeAnalyzer_Operations_15009918_A.pdf`. The PDFs could not be opened
through their attachment endpoints. Neither printed identity nor
applicability to Bentley's delegated instructions or Elshire's flow cell
was established.
[Candidate attachment listing](https://www.seqanswers.com/forum/sequencing-technologies-companies/illumina-solexa/4299-user-manual-request-for-gaii)

## The maize IBM archive and the 64-base analysis tag

The original IBM maize run SRR072252 (SRX030788) is a Genome Analyzer II
deposit with a single forward application read. Its stored field is
fixed at 86 bases, in agreement with the paper. The 64-base tag starts
at the ApeKI remnant after the inline sample barcode is removed.
When an internal ApeKI site or common adapter ends the useful span
early, the analysis trims the span and pads the tag with A bases.

The separate Oregon Wolf barley run SRR072188 (SRX030801) also lists
one fixed 86-base forward application read on the Genome Analyzer II.
The archive records do not supply the exact native surface or
cluster-linearization stock for either run. The two located historical
Illumina manual attachments returned HTTP 404. Their relation to
Bentley’s unnamed operating-manual revision remains open.
[Maize IBM record](https://www.ncbi.nlm.nih.gov/sra/SRR072252) ·
[Oregon Wolf barley record](https://www.ncbi.nlm.nih.gov/sra/SRR072188)

## Readout hold discharged — 2026-12-20

🟡 The flow-cell surface, cluster-linearization stock and Genome Analyzer
operating manual are standard Illumina GAII single-read chemistry that the
study does not modify. Under the 2026-12-20 user rule for standard vendor
chemistry, the schematic draws them as inferred and names the instrument.
It does not wait for an exact manual revision, and the 404 manual
attachments are not queued again. The PE1 contact (Fig. 1b) and the 86-base
single-read mode (Methods) come from the study. The graph's `readout` source
item is now covered on the loaded library. The page places the graph-driven
readout after the open workflow.
