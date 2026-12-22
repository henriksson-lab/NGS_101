# TAm-Seq: source-qualified bounded chemistry notes

[Defining DOI](https://doi.org/10.1126/scitranslmed.3003726).

Forshew et al. (2012), **Noninvasive Identification and Monitoring of Cancer Mutations by Targeted Deep Sequencing of Plasma DNA**, Science Translational Medicine4,136ra68. The public PTAB exhibit contains the actual final published article and its actual supplementary Methods,FigS1,TablesS1/S2. Printed title, DOI and30May2012date were checked; the evidence is the reproduced research originals, not legal argument. Superseded or later commercial recipes are not substituted.

Positive chemistry: limited multiplex preamplification preserves scarce allele representation before separate AccessArray singleplex amplification, followed by two opposite-orientation, sample-indexed libraries. It is not an RNA TAm/eTAM protocol. The final10base tags label samples after target amplification; they are not molecule UMIs despite the main text's historical “unique molecular identifier” terminology.

Sources read: main amplification description extracted421–439; SI Methodspp2–3 extracted2588–2673;FigS1originalPDFp20/SIp5 rendered and read;TableS1literal handle definitions andTableS2wholeheader/firstFLD0001row originalPDFp26/SIp11 rendered and read. Oligo scraper was run; other target/barcode rows and unrelated Sanger/digital-PCR experiments were not fully audited. One PDF contains two originals, the final article and SI, within the cap.

🟢 CS1 `ACACTGACGACATGGTTCTACA`;CS2 `TACGGTAGCAGAGACTTGGTCT`, both appended5′to respective target-specific primers. TableS2 PE1 `AATGATACGGCGACCACCGAGATCT`,PE2 `CAAGCAGAAGACGGCATACGAGAT` are imported as exact canonical Illumina substrings. FLD0001 `GTATCGTCGT`. Selected TableS2/FigS1 barcode-primer inventory5′→3′: PE1-CS1 andPE2-FLD0001-CS2 for one orientation; PE1-CS2 andPE2-FLD0001-CS1 for the other. The fixed sample feature is attached explicitly; these stock oligo inventories do not establish full target-specific PCR geometry.

🟢 Preamplification: source1–5ul targetDNA in10ul,50nM each forward/reverse target primer,0.5U FastStartHighFidelity,1xbuffer,200uMeachdNTP,4.5mMMgCl2,5percentDMSO.95°C10min→15cycles95°C15s/60°C4min. Add4ulExoSAPit,37°C15min→80°C15min, then fivefold dilution in water.1ul goes into4ul AccessArray presample mix; unused stock is retained unresolved. Individual primerpairs enter IFC separately;33nl chambers each represent source0.7percent of5ul input. The model retains a separate unallocatedIFC fraction and does not assign all loaded DNA to one chamber.

🟢 AccessArray/Biomark35cycle programme uses the source FastStart mixture; exact staged80°C cycling is described in SIp3, not borrowed from another protocol. Harvest with0.05percentTween20;1ul harvested stock into99ulwater. Two separate1ul aliquots enter20ul barcode-PCR reactions, sharing the same sample barcode while swapping orientation. SourceSI15cycles95°C15s/60°C30s/72°C4min follow95°C10min and end72°C3min. Bioanalyzer analysis precedes physical pooling; pooled products undergo1.8:1AMPureXP cleanup then Bioanalyzer quantification. GAIIx SE100 followed by10base index read uses custom CS1/CS2 read1 primers and reverse complements for the index. This produces both target orientations from a single-end run, not paired-end reads.

Published discrepancies remain explicit. (Correction 2026-12-20: an earlier pass read the main text's "additional 10 cycles using the barcode sequencing primer" (extracted 437) as ten barcode-PCR cycles. In context it is the 10-cycle index read that follows the 100-base read, matching SI p. 3. It is not a publication discrepancy; the barcode PCR uses the SI p. 3 fifteen cycles.) SIp3 places the barcode in PE1-BC-CS1/CS2 (2648–2650), whereas SIp2example,TableS2 and renderedFigS1 put it on PE2-BC-CS2/CS1. The selected inventory follows TableS2/FigS1; actual experiment-level choice remains unresolved. FigS1caption says sequencer adapters are at the3′end, contrary to its diagram and the5′→3′primer arrangements; the model preserves the source5′adapter inventory, without silently repairing the caption. Both are publication-original inconsistencies, not inferred sequencing complements. Both are declared as source discrepancies on the schematic page and in the central register.

The graph tracks independent orientation reactions, unused stocks/IFC material, separate analytical aliquots and actual pool/cleanup. It does not invent PCR purification between ExoSAP and AccessArray or between final orientation PCR and prepool QC. Full target/pool membership, exact custom primer landing/run geometry, source discrepancy resolution and historical instrument/kit originals remain unassembled/unread. No information is claimed confirmed absent, and no predecessor chemistry is inherited without source scope.

## Barcoding PCR precursor

Both barcoding reactions take aliquots of the same harvested singleplex product. The graph now tracks its CS1/CS2-tagged duplex through harvest, dilution and allocation, with its genomic interval left variable. Using the Table S2 primer orderings and the FLD0001 example, it computes both exact tag footprints in each reaction. Reversing the primer pair moves the PE2-indexed tail to the other end. This describes the two selected primer configurations. Complete sample-specific target sequences and PCR products remain open. [Published article and supplement](https://doi.org/10.1126/scitranslmed.3003726)

## Indexed products and separate read orientations

Supplementary Methods p. 3 reports a 100-base single-end read
followed by a 10-base index read with custom primers targeting
the CS tags. The two selected Table S2 arrangements now show
their indexed products separately. On each representative
product the unindexed-side CS primer reads into the target.
The reverse CS primer at the indexed end reads the complement
of the FLD0001 barcode. Both strands are represented across
the two selected arrangements. Their genomic interiors and
the experiment-level assignment remain open, as does the
published PE1/PE2 placement discrepancy. No reads were sampled.

```
{{duplex: chem.indexed_reference("forward")}}
```

```
{{duplex: chem.indexed_reference("reverse")}}
```

## Example EGFR plasma target

Supplementary Table S1 gives both EGFR exon 19 primer footprints. The exact hg19 reference shows a 164-base primer-bounded product. From the two conditional CS priming sites, the 100-base reads cover a 36-base shared portion of the target. The study allele and exact implementation of the conflicting PE1/PE2 orders remain open.
[egfr exon19 hg19 reference](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr7;start=55242371;end=55242538)

## Hold review for publication (2026-12-20)

The remaining hold named historical kit, vendor and predecessor originals and the full
molecular and read geometry. Rereading the published article and Supplementary Methods
pp. SI 2–3, the Fig. S1 caption and Tables S1–S2 shows that every reaction is specified
locally. No predecessor protocol is delegated. The named vendor items (FastStart High
Fidelity, ExoSAP-IT, Access Array sample loading solution, the IFC-AX controller and Biomark,
AMPure XP, GAIIx) are used at printed amounts and programmes. The PE1/PE2 bodies are printed
and are standard Illumina sequences. The custom Read 1 and index primers are specified by
their CS1/CS2 targets. The hold is discharged as modelled at the sequenced library.

Open questions remain open on the page: the exact custom primer lengths, the experiment-level
PE1 versus PE2 barcode placement and the sample allele. Reaction programmes were moved from
step titles into condition inputs. The page now shows the workflow before the sequencing readout.
