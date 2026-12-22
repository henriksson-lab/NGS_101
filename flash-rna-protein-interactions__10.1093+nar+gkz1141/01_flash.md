# FLASH RNA-protein interactions — selected XF2

[FLASH: ultra-fast protocol to identify RNA–protein interactions in cells](https://doi.org/10.1093/nar/gkz1141), a method distinct from full-length single-cell RNA FLASH-seq.

Three published originals inspected: PMC7026646 main76–126/150/170–176 and actualFig1PDFp2; actualTableS1 library s-oligos/qPCR rows; SI1XF blueprint. This is a private partial model, not complete chemical or source-absence validation.

🟢 Select the tagged-QKI XF2 branch: preparedinduced3×Flag-HBH cells→literal0.15mJ/cm²UV-C→NLBlysis/sonication/clarification→His capture/250mMimidazoleelution→streptavidin capture. AlternativeFLAG-only/endogenous/transient/MonsterScript/NaOH-PNK branches remain separate, and upstream engineered-cell construction is unassembled. Source0.15mJ value is retained without silently replacing it with150mJ. Elution carries RNA–protein complexes, not naked RNA; unbound/residual bead fractions remain distinct.

🟢 After LDS/PLB/HSB/NDBwash, partialRNA trimming andDNase use2µlTurboDNase+10µlRNaseI(1:2000) in1mlNDB37°C3min/ice2min. Afterwash,20µlATP-freePNK-MESreaction contains10µl2×buffer/.5µlRNasin/1µl.1MβME/1µl10UµlPNK/7.5µlwater;37°C20min. Source intended3′cyclicphosphate healing is qualified, not perfect recovery. Rnl1 ligates the s-oligo at25°C1h (2µl10×buffer/4µlPEG/1µl10µMoligo/2µl1mMATP/.5µlRNasin/1µlRnl1/9.5µlwater). Wash and pool uniquely tagged samples; freshPNK usingtheabove20µlsetup removes the adapter3′phosphate, followed bywash.

🟢 XF2 releasesRNA with100µlPKmix including10µl20mgmlPK at37°C (durationunassigned), thenZymoOligoCleanConcentrator200µlbindingbuffer/400µlethanol/9.5µlwater. Select9µlRNAfor20µlSSIII reaction (2µl10×buffer/1µl10mMdNTP/4µl25mMMg/2µl.1MDTT/1µlRNaseOUT/1µlSSIII),42°C10min/50°C10min/55°C10min. The covalently retained s-oligo3′DNA end is the RT primer; no fresh external RT primer is introduced.

🟢 Add1µlRNaseH37°C20min then54µlwater to75µl. Source174 describesRNAhybrid digestion leaving an intended first-DNA5′phosphate class; sourceRNA UMIs/indexes are copied intoDNA before the originalRNA segment is removed. Complete digestion/end distributions/off-products remain unassembled. Zymo150µlbindingbuffer/300µlethanol/elute6.5µl. Select6µlcDNAplus1µl10×CircLigaseIIbuffer/.5µl50mMMn/2µl5Mbetaine/.5µlCircLigaseII,60°C~16h,10µltotal. Select the qPCR-guided path:1µlcircleanalyticalaliquot and9µlproductionPCR; actualqPCR cycle decision remains unassigned. ProductionPCR lists20µl2×NEBNextQ5/1µl10µMP5/1µl10µMbarcodedP3/9µlcDNA/8µlwater. Do not silently repair its listed total. Source1.5×AMPure twice removes primers; Tris8/.1%Tweenelution, QubitDNAHS/BioanalyzerHS andpaired-endsequencing. Exact platform/cycles are unassigned in selectedsource scope. No gel purification or linearization is invented.

🟢 An exact s-oligo example is `/5Phos/rNrNrCrArCrUrUrGrNrYrYrNrNAGATCGGAAGAGCGTCGT/iSp18/ACGTGTGCTCTTCCGATCT/3Phos/`. The input has13RNA residues, a nonnucleotideiSp18 spacer andDNA priming arms. Only the13bp stem nexttoRNA is source-compatible as a perfect localpair; the remaining5+6DNA residues around the spacer are not forcibly repaired into an18bp duplex. iSp18 is not18bases. The Methods call this an eight-atom spacer and elsewhere use C18; the order code and supplier identification below establish the modeled connector.

🟢 Main172's generaldesign describes7randompositions flanking a6ntRNAindex. For the selectedXF1–8 pipeline, main150 instead distinguishes5N random-tag positions used forPCRdeduplication, twoRY-space semirandom positions that distinguish biologicalreplicates, and a6ntregular tag forpurificationcondition. The model preserves these scoped meanings rather than labelling all seven positions as one uniform UMI. ActualRNA/cDNA/read orientation and fullread cycles remain unassembled. TableS1s-oligosA/B carryYY/RR classes literally. Known410a/b are qPCR primers; they are not silently substituted for productionP5/P3 whose wholeorders are unassembled.

The cited [FLASH v1 XF2 recipe](https://www.protocols.io/view/flash-zv9f696.pdf) identifies protocol integer 22177 and is dated 16 April 2019. Step 18 maps PrimerL/R explicitly to Table S1 410a/b. Step 19 offers NEBNext E7600 and NEBNext Index Primers Set 1 as compatible options; neither identifies the oligo pair purchased for the selected study library. The recipe and publication give different production PCR formulations (10 µL Q5 and 19 µL water in v1 versus 20 µL Q5 and 8 µL water in the article). The private display follows the article and retains its listed components. The v1 recipe also changes the default adapter deprotection and PK conditions, so those remain article-specific in the model. Step 21 places the general tag pattern `NNNNNXXXXXXNN` at the start of Read 2. That v1 pattern does not resolve the selected study processing coordinates or its five-random, two-replicate tag roles.

Follow-up originals are the applicable NEBNext multiplex oligo guides for the candidate production primer families and the cited SuperScript III kit manual (18080051) for the delegated mix. Study-specific production primer/index use and sequencing run settings remain open. Public reads were not analyzed in this pass.

Main150 literally prints the processing pattern `NNB1B2NT1T2T3T4T5T6NN`; TableS1 literally orders RNA as `NN+[fixed6]+N+[YY/RR]+NN`. Both are retained. The source-qualified tag roles do not establish an actual processing-coordinate map or sequencing read mask in this partial model. The Scene shows nucleotide tracts on either side of iSp18 as parts of one covalent oligo, with no direct nucleotide adjacency across that nonnucleotide spacer.

## Selected XF2 circularization

The paper's Figure 1 and mechanism description identify a 5′ phosphate
at the first DNA residue after removal of the RNA adapter tract, with a
3′ hydroxyl at the other end of the cDNA. Lucigen's July 2019 MA298E
manual identifies both termini as substrates for direct intramolecular
ligation by CL9021K. The model now follows the compatible, representative
linear cDNA through purification into a circularization step and carries
that selected topology into both analytical and production allocations.
The spacer is shown as a nonnucleotide component. The copied condition
and replicate codes and molecule identifier retain their separate roles.
The actual insert, any residual linear material, primer occupancy and
physical read layout remain open. No reads were sampled.
[Defining article, Figure 1 and XF2 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7026646/) ·
[Lucigen CL9021K manual, Introduction and General Considerations](https://www.cambio.co.uk/library/images/html_images/2022%20protocols/manual_CircLigase-II-ssDNA-Ligase.pdf)

## Human QKI-A XF2 replicate A acquisition

Author deposit [GSM3323934](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3323934)
identifies QKI-A XF2 replicate A and a NextSeq 500. The linked experiment
SRX4519265 and [SRR7657635](https://www.ncbi.nlm.nih.gov/sra/SRR7657635)
give 75 archived bases for each mate with zero length standard deviation.
The published Methods describe removing 13 bases at the 3′ end of the first
mate downstream. Native sequencing primer geometry and cycle mask remain open.

## Internal Spacer 18

The published Methods identify Integrated DNA Technologies as the supplier.
Supplementary Table S1 prints the supplier's internal Spacer 18 code, which
identifies an 18-atom hexaethylene glycol spacer separating the nucleotide
tracts. The schematic follows the order code and records the article's
eight-atom description as a discrepancy.
[IDT internal Spacer 18 catalogue](https://www.idtdna.com/site/Catalog/Modifications/Product/1393)
This records one exact experiment within the selected XF2 branch. No reads were sampled.

## RNA removal and tag retention in the private XF2 preview

In the published FLASH article, Results and Figure 1D distinguish the
original RNA portion of the s-oligo from the complementary cDNA made
during self-priming. The selected hybrid shows the locally paired RNA
tag tract using the published Table S1 example. The ends and occupancy
outside that local contact remain unresolved. RNase H removes the
original RNA. The cDNA keeps its copied tag positions and now has an
exposed 5′ phosphate for closure. The selected production duplex carries
the same DNA tags and a separate, unassigned PCR index interval.

The published processing clips 13 bases from the 3′ end of the first
mate to remove possible readthrough. The exact instrument cycles that
first report each tag role remain unassigned for the paired 75-base
SRR7657635 deposit.

## Production primers and publication review — 2026-12-21

Sources read: the article Methods lines 96 and 126, Supplementary Table S1 and the
[XF2 v1 recipe](https://dx.doi.org/10.17504/protocols.io.zv9f696) steps 1, 18, 19 and 21.
The recipe PDF is now cached with the source bundle.

🟢 The article PCR uses a universal P5 primer and a barcoded P3 primer without printing
their sequences. XF2 v1 step 19 names NEBNext E7600 and NEBNext Index Primers Set 1 as
compatible primer sets. The s-oligo DNA arms are the standard Illumina Read 1 and Read 2
ends.

🟡 Under the standard vendor chemistry rule (2026-12-20), the schematic draws the
production primers as inferred NEBNext bodies: the Universal PCR Primer for P5 and a
P7–barcode–Read 2 primer for P3. The study barcode stays a placeholder. The P5 primer
3′ end pairs with the first s-oligo DNA arm of the circle. Polymerase cannot cross iSp18,
so the product runs P7–barcode–Read 2 arm–tags–insert–Read 1 arm–P5. Read 2 therefore
starts with the tags, which agrees with v1 step 21.

🟢 Both the article (0.15 mJ/cm²) and v1 step 1 (0.15–0.2 mJ/cm²) print the UV-C dose in
mJ/cm². The literal value is kept and is not treated as a published error. The article and
v1 PCR formulations differ (20 µL Q5 and 8 µL water versus 10 µL and 19 µL); these are
revision differences, and the article formulation is drawn.

Open: the study P3 barcode member, whether an index read was acquired and the RNA insert.
