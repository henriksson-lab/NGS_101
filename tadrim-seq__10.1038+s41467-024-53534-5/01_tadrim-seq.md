# TaDRIM-seq

[Published defining article](https://doi.org/10.1038/s41467-024-53534-5).

🟢 Two originals: published PMC11811046 main69–71/169–193 and published SI1 SupplementaryNote1 detailed protocol, source oligos/stock tables at originalPDF13/14 and downstream selected recipe through final200ng library input. Original modified oligos and tables were rendered/read. Mandatory scraper45candidates/four files; two large source-data files skipped its normal cap, not absence. FISH targets, comparator RT&Tag/ChRD-PET/CUT&Tag and result workbooks remain separate scopes, not imported recipes. No complete source/absence audit.

TaDRIM-seq combines antibody-targeted proteinG-Tn5 DNA tagging with RNA3′ bridge ligation, RT and in-nucleus proximal DNA ligation. The same preparation produces RNA-DNA and RNA-RNA proximity reporters; these are not proof of direct RNA-RNA binding or separate target-panel protocols. Selected model scope is mammalian cells; no plant extraction values are imported.

## Whole source stock orderings

pG-Tn5 A: `5′phos-CTGTCTCTTATACACATCTT-3′`; B: `5′phos-AAGATGTGTATAAGAGACAG-3′`. Both actual terminal bases and5′ phosphates are retained, without replacing them by generic Nextera ME sequences. SI's heading calls its reagent “circularization mixture”, but the actual operation mixes20µl pG-Tn5,3.5µl annealed A/B and14µl coupling buffer30°C1h to form TTE; no DNA circularization is inferred from that heading. A5µl selected TTE aliquot has an untransferred37.5µl-stock remainder.

Bridge forward precursor: `5′[5Phos]CCTCGATAC/iBIOdT/TGAGCTGAC-3′`; reverse: `5′[5Phos]GTCAGC/iBIOdT/CAAGTATCGAG-3′`. Each internal biotin-dT is a real T nucleotide, not an omitted token or extra free biotin molecule. SI adenylates the forward precursor using12µl10×buffer,12µl1mMATP,6µl100µM forward,12µlMthRNA ligase and78µlwater65°C1h/85°C5min. Add6µl reverse, source stepped anneal, column/elute50µl. The final forward5′App stated in main185 follows this preparation; it is not a contradictory phosphate claim. The bridge used for this method ends `GAC`, whereas the separate ChRD-PET comparator forward includes an extra terminalT: versions/components are not merged.

🟡 The local RNA3′OH acceptor class is an inferred intended substrate after PNK, with constructor inference enabled by default. Actual RNA end distribution, bridge priming occupancy and complete sealed products are unassembled. Source-known bridge bases and biotin-dT positions remain explicit.

## Selected sequence of operations

Crosslink cells1%formaldehyde10min/0.2Mglycine5min, wash. Isolate~one million cell nuclei with lysis buffer, bind10µg target antibody4°C2h, wash, add5µl preloaded TTE4°C1h and wash. Retained transposase/adapter components, rather than re-added free stocks, perform Mg-initiated tagging37°C1h. EDTA stop, wash, SDS62°C10min and Triton quench follow. RNaseIf37°C3min/ice5min precedes PNK/ATP37°C40min.

Use prepared biotinylated bridge in400µl truncatedRnl2 RNA-ligation mixture16°Covernight. Washfive times, then MMLVRNaseH-minus RT with0.5mMdNTP42°C1h; full priming/ligation products remain unassembled, and any primer component must come from the existing bridge rather than an invented new RT oligo. Washthree times, DNA ligase/ATP16°Covernight for proximal joining.

ProteinaseK/SDS65°C3h reverses crosslink/protein context; SI specifies organic aqueous-phase recovery, explicit2µlGlycoBlue molecular-carrier addition followed by acetate/isopropanol precipitation and ethanol washes,50µl recovery. Gap-fill with T4DNApolymerase/dNTP40min; main says1mMdNTP while SI's table gives8µl10mM stock in100µl mixture. Preserve the source table and label this concentration convention/difference unresolved rather than silently normalize it. SI thenAMPure/elute50µl, second-strandE6111S16°C1h,AMPure/elute50µlEB. Select200ng for historicalTruePrepTD501 library preparation, preserving other stock; M280 capture of biotin-bridge fragments precedes PCR, thenAMPure size selection and HiSeqX-Ten2×150. Whole TruePrep components, capture fractions, indexed PCR oligos and final read landing remain unassembled.

The model must preserve source molecular contributions of nucleotides/bridge strands and actual selected stocks, and retain noncaptured/residual material separately. Entire sealed chimera sequence, linkage efficiencies/physical recovery and complete source-linked predecessor/vendor applicability remain open. No complete-reaction or source-absence acceptance.


### TruePrep-to-capture handoff

The original main and supplement use TruePrep TD501 on a 200 ng DNA–cDNA aliquot and place M280 bridge capture before PCR. The TD501 V2 manual v6.2 supplies the reference tagmentation, pre-PCR fragment cleanup and indexing primer families. The private model follows that order and passes the M280-retained fragments into indexing PCR. The study does not report how it scaled the manual’s 50 ng input workflow, which index oligos it selected, or the exact adapter and primer-binding geometry. [Original protocol](https://doi.org/10.1038/s41467-024-53534-5) · [TruePrep manual v6.2](https://cellagentech.com/content/product_files/Vazyme/TD501_TD502_TD503_TruePrep_DNA_Library_Prep_Kit_V2.pdf)

## Local RNA–bridge handoff into reverse transcription

The published overview and mammalian in situ ligation Methods, together
with Supplementary Note 1, steps 14–17, establish that the RNA 3′ end
receives the forward bridge and the washed ligation product enters
reverse transcription. The private page now shows the inferred local
bond to the first forward-bridge C, with the reverse bridge still
paired. The terminal 5′ adenylate of the ligation-ready stock is no
longer terminal on the covalent product. The graph carries this same
representative template through the washes and into RT, using the
co-retained reverse-bridge component. Actual RNA ends, productive
priming occupancy, complete proximity-ligated molecules and indexing
oligo contacts remain open. The structured sequencing plan records
the published paired 150-base reads. No public reads were examined.

### PCR primer stocks in the TD501 reference workflow

Supplementary Note 1 places PCR after M280 enrichment of the
200 ng TD501-derived library. The Vazyme TD501 manual v6.2
(“Mechanism of Library Preparation with TruePrep” and step 2.1)
specifies both the sample-index primer pair and a separate PCR
Primer Mix with universal P5 and P7 primers. The preview
represents those as two reference stocks with two oligo
components each. The manual's index-kit options are alternatives.
They do not assign a kit, index member, or exact primer contact
to the study's captured precursor. No public reads were sampled.


## Retained bridge primer and contact readout

The defining Methods and Supplementary Note 1 place reverse transcription after the forward bridge is covalently joined to RNA. The inferred local product preserves the original reverse primer and its extension across the one-base forward overhang. The unknown-length cDNA is attached to that primer through proximity ligation. The exact other recipient ends and full junction remain open. Paired reads supply reporter flanks around the source-defined RNA–DNA or RNA–RNA analysis linkers.

The authors’ later detailed protocol describes the same overall TD501 and M280 sequence in section I. Its fragmentation table lists 50 ng and its General notes recommend 200–300 ng per tagmentation. The graph follows the published defining Supplementary Note, which allocates 200 ng. Its cleanup also stays with the defining preparation.

[Published TaDRIM-seq](https://pmc.ncbi.nlm.nih.gov/articles/PMC11811046/) · [Authors’ later Bio-protocol](https://doi.org/10.21769/BioProtoc.5430)

For the selected K562 CTCF branch, the matched official SRA record stores two fixed 150-base mates on HiSeq X Ten. The physical biotin-bearing bridge strand remains visible in the inferred duplex and in the captured fragment. Library PCR copies the bridge interval. [Selected archive SRR24837574](https://www.ncbi.nlm.nih.gov/sra/SRR24837574) [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11811046/)

## TruePrep library ends and publication-hold review (2026-12-21)

The Vazyme TD501 V2 manual v6.2 prints the finished library structure
(Library Structure, p. 3): P5, an 8-base i5, `TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG`,
the insert, `CTGTCTCTTATACACATCTCCGAGCCCACGAGAC`, an 8-base i7 and the P7
complement. This is the standard Nextera layout. Under the 2026-12-20
standard-vendor rule, the schematic now draws 🟡 inferred TruePrep adapters as a
canonical gapped Tn5 product, N5XX/N7XX index primers (members unassigned), the
PPM P5/P7 primers and the standard Nextera read primers, with TD501 named. The
captured fragment keeps the biotinylated bridge between the contact and cDNA
intervals. Proximity-ligation partners remain a population and are not drawn.

🟡 Published discrepancy: the Methods give 1 mM dNTP for gap filling, while
Supplementary Note 1 step 24 lists 8 µL 10 mM dNTP in 100 µL (0.8 mM). The model
follows the supplement table. Whether the stock is per dNTP or total is not stated.
The difference does not change the drawn molecule. It is shown on the page and
declared in the protocol graph.
