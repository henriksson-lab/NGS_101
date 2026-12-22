# QuantM-tRNAseq — selected HEK293 preparation

The representative amplified library retains a truncated HEK293 cDNA and has source-derived P5 and P7 ends. The selected Read 1 footprint is inferred from the PCR and RT oligos and the reported two-base trimming. The exact loaded primer, sample-index member and index-acquisition settings remain open.

Pinkard et al., *Quantitative tRNA-sequencing uncovers metazoan tissue-specific tRNA regulation*, [defining paper](https://doi.org/10.1038/s41467-020-17879-x).

The original review inspected the published PMC7428014 article (JATS lines 59, 189 and 193, plus Figure 1), Supplementary Information and Supplementary Data 1. The sequencing-ends pass revisited published Figures 1a and 2e, the library preparation and read processing, and the original Supplementary Data 1 oligo rows. It also checked the exact Protocol Exchange v1 mirror for the selected preparation. No source information is declared absent.

🟢 The mature-CCA-compatible double-stranded adapter captures **both5′ and3′ tRNA termini**. Following SSIV, RNA hydrolysis and PAGE, truncated and full-length cDNAs enter ssDNA circularization and PCR (main59/Fig1). This combination of terminal capture and product-fate architecture distinguishes the method from YAMAT's full-length adapter-defined amplification and from DM/mim's different entry/substrate schemes. Circularization alone is not the admission boundary; neither tissue choice nor demethylase comparison is another method.

🟢 Select untreated HEK293 totalRNA, deacylate37°C45min in20mMTris9 at1µg/µl; optional demethylase/IVTspike-in branches remain separate. Use1µg deacylatedRNA,10pmol3′adapter and10pmol total four-member5′adapter mix (2.5pmol each). Denature95°C2min; anneal37°C15min in5mMTris8/.5mMEDTA/10mMMgCl2; Rnl2 at5U/µl37°C60min/4°C60min. Ethanol/GlycoBlue/two75%washes;10µlwater. RTprimer10pmol/.5pmolµl:70°C2min then.1°Cs cooling37°C. SSIV55°C60min. Detailed nucleotide/enzyme supply packaging remains unassembled, not silently replaced with a kit default.

🟢 HydrolyzeRNA with.1NNaOH98°C20min, precipitate/GlycoBlue/ethanolwashes/12µlwater. Run7Murea6%PAGE; stainSYBRGold15min, excise tRNA-derived cDNAs, crush into400µl300mMNaCl/10mMTris8/1mMEDTA, dryice30min thenRTnight; isopropanol/GlycoBlue/ethanolwashes/12µlwater. CircLigase.5Uµl60°C1h/80°C20min, ethanol/GlycoBlue/12.5µlwater. NEBNextUltraIIQ5PCR seven cycles for selectedHEK293; mouse7–9 differs. Purify100–250bp on2%agarose/EtBr, Qiaquick atRT, ethanol/GlycoBlue/10µlwater. Qubit/DNAHSBioanalyzer/qPCR-directed multiplexing thenNextSeq550v2.5 SE110. Actual normalized pool/loading aliquots and other libraries remain explicit without invented volumes. Mapping minimum10nt is computational, not physical10nt selection.

🟢 Data1 library orders: 5′AD `TTCCAACTGGATACTGrGrA`, `TTCCAACTGGATACTGrGrG`, `TTCCAACTGGATACTGrGrU`, `TTCCAACTGGATACTGrGrC`;3′AD `/5'Phos/GTATCCAGTTGGAATTCTCGGGTGCCAAGG/3ddC/`;RT `/5'phos/NNGATCGTCGGACTGTAGAACTCTGAACGTGT/iSp18/CCTTGGCACCCGAGAATT`;PCR `AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA`;indexedPCR `CAAGCAGAAGACGGCATACGAGAT[BARCODE]GTGACTGGAGTTCCTTGGCACCCGAGA`.

The terminalddC is a physical nucleotide, and iSp18 is a nonnucleotide spacer. Figure 2e and its Results discussion identify the 5′ RT-primer NN as engineered degeneracy used to assess junction bias. They are tracked as structural bases. The PCR barcode is a sample index, with actual value/length unassigned in the inspected template. Main189 writes a variant endingrGrT while the corresponding Data1 RNA order endsrGrU. The model retains Data1's explicit order and both published notations; actual used ordering is not established by normalizing T/U. Quantitative ligation/selectivity claims are not validated by a local matching diagram.

The95°C denaturation and37°C anneal consume the actual RNA together with all adapter oligos. A subsequent same-tube inventory decomposition supplies the retained RNA and adapter components to ligation; this does not assert physical separation, fresh adapter addition or a full occupied adapter/RNA state. The drawn local adapter geometry is a reference, not the whole reaction mixture.

The main article cites Kurschat2005 (reference27, DOI10.1261/rna.2170705) for optimizing splinted ligation. YAMAT is reference 25 and a comparator. The model uses the reported QuantM capture and does not inherit a YAMAT construction.

## Selected terminal-capture schematic

🟡 Figure 1a and Supplementary Data 1 support a selected rGrA-adapter product. Its overhang is compatible with a U discriminator followed by mature CCA. The diagram marks the sealed joints from the adapter to the tRNA 5′ end and from tRNA CCA to the phosphorylated 3′ adapter. It also shows the 18-base RT primer landing on the 3′ adapter, with the RT tail and iSp18 spacer outside the paired region. The discriminator is inferred for this representative pairing, and the tRNA body varies.

Reference 27, Kurschat et al., Figure 1 and Materials and Methods, uses a separate DNA splint and T4 DNA ligase to join RNA fragments. Pinkard et al. cite the splint strategy, then specify their own double-stranded adapter and RNA ligase 2. The predecessor contributes conceptual precedent without supplying the QuantM-tRNA-seq reagents or reaction conditions. [Kurschat et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC1370878/)

The selected single-stranded cDNA carries the RT primer, copied adapter segment and copied mature CCA into the CircLigase junction. Its last templated base varies with the RT stop. The original circle preserves the nonnucleotide iSp18 spacer and provides a known forward PCR contact. The full reaction and library pools contain additional molecular classes. Exact study stock revisions and the vendor-specific conditions not specified by the sources remain open.

The Data 1 PCR oligos support two local sequence matches. The forward
primer's 3′ 25 bases are complementary to the last 25 bases of the
RT-derived DNA upstream of iSp18. The indexed primer's 3′ 15 bases
match the first 15 bases of the RT priming arm, placing its complementary
site on the copied strand. Both ordered primers contribute their 5′ ends
to the derived amplified duplex.

## CircLigase source follow-up

The published Methods name Epicentre CircLigase and specify 0.5 U/µL,
60°C for 1 h and a separate 80°C heat termination for 20 min. The
original CircLigase ssDNA Ligase manual (EPILIT222 Rev. A, October 2012,
§§4–5) describes ATP-dependent closure of a strand with 5′ phosphate
and 3′ hydroxyl termini. Its gel analysis distinguishes circular DNA
from linear DNA and an adenylated intermediate. The model now
preserves these possible classes through heat termination and the
study’s ethanol recovery. The manufacturer’s optional nuclease treatment
is outside the depicted study route.

The manual’s reference reaction uses a different enzyme concentration
and heat termination. The schematic uses the publication’s settings and
leaves the study’s ATP amount, buffer and MnCl₂ use unassigned. The
exact enzyme lot and completeness of closure remain open. [Epicentre EPILIT222 Rev. A](https://cambio.co.uk/library/images/html_images/2022%20protocols/manual__circligase-ssdna-ligase.pdf)

## Conditional first copy and indexed-primer contact

In the orientation shown in published Figure 1a, a forward primer
extended on the closed cDNA can copy the remaining RT handle, the
junction NN, the captured cDNA and the RT binding arm in that order.
That route approaches iSp18 from the other side. The calculated primer
contact requires copying the DNA up to the indexed site within the
RT arm and places no requirement on copying through the spacer.
The indexed primer copies back from that contact. The forward primer
supplies P5, and the indexed primer contributes P7 and the sample-index
region. The two PCR copies account for the selected duplex boundaries
as an inference from the source orders and the circular geometry.

The known sequence before the copied NN ends in the small-RNA RA5
motif on this reference. Published preprocessing removes the first two
bases before trimming the adapter motifs, consistent with an RA5-derived
read entry and the junction analysis in Figure 2e. GSM4202814
lists adapter trimming without describing that initial cut. The exact
loaded sequencing oligo, PCR index member and index-cycle count remain
open. Read 1 alone cannot observe the primer footprint upstream of its
first sequenced base or the separate PCR index. No reads were sampled.
[Defining paper, Figs. 1–2 and read alignment Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7428014/) · [Protocol Exchange locator](https://doi.org/10.21203/rs.3.pex-1031/v1)

## Selection and recovery of amplified library DNA

The published Methods specify excision of the 100–250 bp region from
an agarose gel after amplification. The excised slices feed QIAquick
recovery with room-temperature dissolution and the kit’s optional steps.
The recovered DNA is ethanol-precipitated
with GlycoBlue before the analytical and loading allocations. The private
workflow now shows the excised and excluded gel fractions and follows
the recovered preparation through library loading.
[Published library preparation Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7428014/)

The cited Protocol Exchange v1, library preparation steps 12–15, confirms
PAGE excision, extraction of cDNA from crushed slices by freeze and overnight
elution, then a distinct isopropanol precipitation before circularization.
The graph follows the recovered cDNA through those two workups.
[Protocol Exchange v1 mirror](https://www.researchgate.net/publication/351872428_Quantitative_tRNA-sequencing_uncovers_metazoan_tissue-specific_tRNA_regulation)


The inferred duplex survives gel selection, recovery, analytical allocation
and submission as the selected contribution to the multiplexed pool.
The variable tRNA span and exact index member remain symbolic.

The study delegates ligase conditions to NEB and names the QIAquick
gel extraction kit with local exceptions. The vendor instructions have
been identified for a follow-up source pass. The precise historical
instructions and optional cleanup details remain open.

## Unresolved-primer prose round (2026-12-20)

Re-read Methods (PDF lines 2552–2590). The library qPCR is described only as "library multiplexing directed by qPCR": no kit, primers or aliquot are given, so no qPCR oligos are drawn and the input label now says so. SuperScript IV RT at 55 °C for 60 min is printed; the dNTP concentration is not. The RT programme moved from prose into a condition input. The NextSeq 550 Read 1 primer actually loaded, the HEK293 index member and index cycles are not named in the publication; the visible text now states that instead of "unassigned".
