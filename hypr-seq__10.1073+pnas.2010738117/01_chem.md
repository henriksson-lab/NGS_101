# HyPR-seq: source-qualified DNA-reporter preparation

Marshall et al. (2020), **HyPR-seq: Single-cell quantification of chosen RNAs via hybridization and sequencing of DNA probes**. [Published primary article](https://www.pnas.org/doi/full/10.1073/pnas.2010738117), DOI10.1073/pnas.2010738117. Primary HTML Methods250–304/overview and computational310–320 were read. PubMed33376219 identity is the other original. Actual SI Appendix link failed; no original was obtained. Standard ePMC/PMC/declaredCloud acquisition supplied no local text. Mandatory scraper0sequences/0files is an availability observation; local source guards correctly skip rather than claim absent sequences. Detailed cited protocol59rg956 and datasets remain uninspected.

🟢 Adjacent RNA-targeted initiators recruit B1H1 and an adapted B1H2 readout, followed by readout-to-5′-initiator ligation. The reporter DNA is sequenced; the RNA itself is not copied by reverse transcription or directly sequenced. This is not the conventional repeated HCR chain used by the separate smFISH comparator.

🟢 The5′ initiator is5′-phosphorylated `GGAGGGCAGCAAACGG` +`AA` +25nt target homology +10N UMI +`CTCGACCGTTAGCAAAGCTC`. The3′ initiator is25nt target homology +`TA` +`GAAGAGTCTTCCTTTACG`. For a supplied52nt target reference, the3′ probe reverse-complements positions1–25; the5′ probe reverse-complements28–52, leaving2nt unbound. `SelectedProbePair` computes hypothetical source-layout primers from explicit caller DNA and defaults to inferred; it is not inserted as an actual experimental panel.

🟢 Source whole B1H1: `CGTAAAGGAAGACTCTTCCCGTTTGCTGCCCTCCTCGCATTCTTTCTTGAGGAGGGCAGCAAACGGGAAGAG`. Readout: `CTTACGGATGTTGCACCAGCAAGAAAGAATGCGA`. Bead oligo:5′-bead-linker-PC-linker-`CAAGCAGAAGACGGCATACGAGATJJJJJJJJJJJJGTTGGCACCAGGCTTACGGATGTTGCACCAGC`-3′. Twelve Js denote the bead identifier, not a molecule UMI. UMI meaning is one hybridization/ligation event; multiple probes per RNA do not guarantee one UMI per native RNA.

🟢 Fix4%formaldehyde1h; PBST washes;70%EtOH4°C10min; washes/prehybridize;20nM initiators37°Covernight; four10min washes. B1H1 and readout are separately95°C90s/30minRT-cooled, then added **sequentially**,75nM37°C1h each with intervening washes. T4ligase1hRT; PBSTwash/filter. Count cells. Load2000cells/20000beads/indexing primer500nM/EvaGreen into25ul; **only20ul** enters cartridge with70uloil. UV365nm5min releases bead primers; droplets undergo30PCRcycles. The graph's known compound operation consumes already-co-loaded stocks once; it does not add primers again merely to satisfy typed-PCR ports. Unused cell stock and5ul premix remain physical remainders. Default is source-allowed one-well breakage; two-to-four-well pooling is a separate option. PFO breakage recovers top aqueous phase;1.8×SPRI, gelQC and Qubit follow. Gel206bp check is analytical, not invented preparative gel extraction.

**Published indexing discrepancy:** sequencing Methods303 states Index1=8bp/Index2=12bp, while the same main's12J bead and computational310–320 assign bead barcode to Index1 and well/sample label to Index2. Custom primers are Read1 `GACACATGGGCGGAGCTTTGCTAACGGTCGAG`, Index1 `GCTGGTGCAACATCCGTAAGCCTGGTGCCAAC`, and additional NextSeq Index2 `CTCGACCGTTAGCAAAGCTCCGCCCATGTGTC`. The recovered Dataset S3 lists eight-base Ad1 indexes. The recovered SI Figure S2 labels Index 1 as the 12-base bead barcode and Index 2 as the eight-base well index. The displayed reference follows the figure and pipeline. The selected archive's actual cycle mask remains open. Source also prints50%ramp as2°C/min; this literal wording is retained without inventing an instrument correction. MiSeq/NextSeq550, Read1=35bp; exact source read/junction geometry remains incomplete.

The main explicitly adapts HCRv3 probes; complete parent/version review and library geometry remain deferred. Computational bead-barcode merging is not physical DNA fusion. Independent coordinator review checked model accounting and the discrepancy notice, **but could not access the HyPR original independently**; no two-reader source/absence audit is claimed.

## Reporter ligation geometry

The original paper's Figure 1A and probe-design Methods show a single DNA readout ligated to the 5′-phosphorylated initiator. The printed B1H1 sequence contains consecutive 18-base, 16-base and 15-base complementary sites for the 3′ initiator, the 5′ initiator and the 3′ end of the readout. The private model now checks this register and shows the readout's 3′ hydroxyl and initiator's 5′ phosphate adjacent on B1H1. T4 ligase joins them into a single DNA reporter that retains the event UMI and primer-binding arm. Its target-specific 25-base segment remains symbolic. [Defining PNAS article](https://doi.org/10.1073/pnas.2010738117)

The article-specific probe panel, full droplet-PCR geometry and index acquisition remain open. The cited protocols.io page resolves to a v1 landing without readable steps, and the recovered SI Appendix supports the representative amplicon.

## Conditional bead-primer contact in droplets

The published probe-design and emulsion Methods name the reporter
primer-binding site, the photocleavable bead primer and a separate
indexing primer from Dataset S3. The recovered workbook's Ad1.1 row
gives the complete example order. Its 3′ 20-base interval matches the
reporter's primer-binding site. In the next modeled copy, the terminal
20 bases of the printed bead primer pair with the copied readout.
The resulting duplex carries the eight-base well index and twelve-base
bead identifier at opposite ends and retains the reporter UMI.
The study's selected Ad1 member and occupied products remain open.
No reads were sampled.
[Defining HyPR-seq, Experimental Protocol](https://doi.org/10.1073/pnas.2010738117)
[Published Dataset S3](https://www.ebi.ac.uk/biostudies/files/S-EPMC7776864/pnas.2010738117.sd03.xlsx)

```
{{scene: chem.bead_primer_reference(chem.protocol_graph().materials["primer_released_droplets"].state)}}
```


## Selected readout evidence

The institution-hosted published reprint, pp. 33410–33411, gives the printed acquisition lengths and the separate pipeline field assignments. The endogenous K562 high-expression panel GSM4783936 links to NextSeq 550 run SRR12646008. Its run statistics report variable stored fields averaging 41.84 and 11.77 bases, with standard deviations of 0.64 and 0.61 respectively. The fields have no assigned roles in the XML. The conditional reporter product carries the bead-barcode and UMI regions and supplies the full published Index 1 primer footprint. Dataset S3 establishes the Ad1 primer orders. Figure S2 gives the NextSeq 500 reference readout. The cited protocols.io revision and the instrument configuration for the selected NextSeq 550 deposit remain unresolved. No reads were sampled. [Published reprint](https://www.broadinstitute.org/files/publications/2021/04/HyPR-seq-%20Single-cell%20quantification%20of%20chosen%20RNAs%20via%20hybridization%20and%20sequencing%20of%20DNA%20probes.pdf) [Native sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4783936) [NCBI run](https://www.ncbi.nlm.nih.gov/sra/SRR12646008)

The full graph now carries the already loaded soluble primer through
photorelease and transfer of the intact emulsion to the sealed PCR
plate. The matching bead and soluble primer contacts support the
illustrated copy. The printed Methods and computational index assignments
still differ for the acquired field lengths.

Figure S2, p. 14, shows a 35-base Read 1 spanning the 10-base UMI
and 25-base probe interval. It calls Read 2 optional. The drawing and
computational field assignments agree on the 12-base bead and eight-base
well indexes. Actual acquisition of an optional read remains unassigned.
[Published supporting information](https://ftp.ebi.ac.uk/pub/databases/biostudies/S-EPMC/864/S-EPMC7776864/Files/pnas.2010738117.sapp.pdf)
