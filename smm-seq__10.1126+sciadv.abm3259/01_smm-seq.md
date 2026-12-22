# SMM-seq

Single-molecule, quantitative detection of low-abundance somatic mutations by high-throughput sequencing. Science Advances (2022), [doi:10.1126/sciadv.abm3259](https://doi.org/10.1126/sciadv.abm3259).

The published indexing-PCR total balances with separate P5 and P7 aliquots of 1 µL each. The aliquot volumes are inferred from the source total. Exact oligo orders and their occupied RCA product contacts remain open. [SMM library preparation Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8993124/)

🟢 Sources: published PMC8993124 main76/82/134–140; original PDFp4; publishedSI tablesS1–S3/FigS1–S4captions. TWO originals counted before opening; source investigation closed. SI tables are donor/results tables, not an accepted absence finding for linked oligo disclosures. Mandatory scraper reviewed6hits/2representations of main. Historical NEB/BIORON and cited predecessor originals remain unreviewed.

🟢 SMM-seq ligates hairpins at both ends to make dumbbell-like substrates, uses thermostable pulse-RCA to copy representations of both strands, and PCR-amplifies individual copied units. This differs from single-strand circle sequencing or vector-based CypherSeq. Exact copy number, independence, yield and error elimination are not guaranteed by this private incomplete graph; strand-family filtering remains computational.

🟢 Genomic DNA is Quick-gDNA-extracted/Qubit-quantified, digested AluI/MluCI37°Covernight and cleaned1.5×AMPure. PublishedFig1A/main82 explicitly identifies end-repaired/A-tailed DNA; this supports the broad NEBNextUltraII endprep operation, while its formulation/conditions/geometry remain unassembled. Ligation uses customP5_HP6N instead of kitadapter. Literal5′→3′ ordering:

```
TCTTC TACAGT NNNNNN AGATCG GAAGAG CACACG TCTGAA CTCCAG TC /ideoxyU/ ACACTC TTTCCC TACACG ACGCTC TTCCGA TCT
P5-RCA: GTAGGGAAAGAGTGTAGACTGGAGTTC
```

The6nt UID is structured as a UMI; `/ideoxyU/` remains DNAU, not T or N. Adapter preparation:86µl10µMoligo in0.1×TE,95°C5min/37°C5min;add10µlCutSmart/2µl10mMdNTP/Klenowexo-minus10U37°C30min; QIAquickNucleotideRemoval; HpyCH4III10U37°C1h; secondNucleotideRemoval/elute100µlEB. No undisclosed phosphorylation, phosphorothioate or precise cut/end geometry is invented.

🟢 After genomic adapterligation, double-sidedAMPure size selection precedes separateQubit/BioanalyzerHSQC. Source dilutionD=M×N_A×2/10^25 targets~8amol(~5million molecules)/µl underPE150/30Gb assumptions. Only1µl diluted preparation enters20µlpulse-RCA; unselected material remains outside this path. Mix:1µlP5-RCA,BIORONstrand-displacementpolymeraseHS25U(0.5µl),2µlbuffer,1µl10mMdNTP,0.6µl100mMMgCl2,13.9µlwater.

🟢 **Printed pulse program differs from the narrative:** main76 describes repeated denaturation/annealing/extension, but main138 and originalPDFp4 print92°C2min(step1),92°C30s(step2),60°C30s(step3),65°C150s(step4),“go to(3)ninetimes”,4°Chold. The model preserves that literal jump to step3; it does not silently repeat step2 or claim a corrected experimental program. The intended loop remains an open source discrepancy.

🟢1.5×AMPure/elute23µl; wholeRCAproduct goes to50µlPCR with25µlNEBNextUltraIIQ5 and listed1µlP5/P7dualindexoligos. Preserve source wording rather than assuming undocumented index identities or concentration. PCR98°C30s,98°C10s/65°C75s,go-to-step2eighttimes,65°C5min.0.7×AMPure/elute30µlTE; separateQubit, pool and NovaSeqPE150. The conventional control uses undiluted ligation material and USER before PCR; USER is deliberately not inserted into the selected SMM path, whose dumbbell U remains intact during pulse-RCA.

Whole hairpin text matching is exempted narrowly because the shared parser splits `TC /ideoxyU/` across hits. A local test normalizes the complete published modified ordering and checks every base; the explicit raw fixture and original page locator are in the module. This is not an exemption from source verification. Open: historical kit components, exact fold/Hpy cleavage/sealed junctions/RCA/PCR/read geometry and intended pulse loop. No confirmed missing disclosure, full validation or public schematic is claimed.

## PCR substrate after pulse-RCA

Figure 1A shows a single strand with alternating copies of the original strands separated by adapter spacers. The model carries this topology through cleanup into PCR. The adapter spacers contain the PCR priming sites. The exact dual-index primer registers and full library remain open.

## Derived P5_HP6N ligating end

The published ordering contains a fixed HpyCH4III site, `ACAGT`, at
the end of the prefix before the six random positions. The Methods
fill the 5′ extension before digestion. At that site, cleavage after
the central base on the ordered strand leaves the loop-bearing arm
starting at `GT`. The filled complementary arm retains a single 3′ dT.
The schematic follows that selected cut end through cleanup and checks
its compatibility with the genomic 3′ dA. The cut mixture may also
contain other products, including products from additional sites in
some random-sequence members. Complete occupancy and the exact sealed
dumbbell junctions remain open.
[Published Methods, SMM library preparation and sequencing](https://pmc.ncbi.nlm.nih.gov/articles/PMC8993124/)
[NEB HpyCH4III cut site and Product Notes](https://www.neb.com/en-gb/products/r0618-hpych4iii)

## Pulse-RCA primer contact

The selected route uses genomic DNA from the published healthy-donor
human hepatocyte preparation. The printed P5-RCA primer pairs across
a fixed interval of the P5_HP6N hairpin, including the source
deoxyuridine paired with primer A. Figure 1A identifies one such
site on each adapter of the successful dumbbell class. The private
view shows one local contact in the selected RCA aliquot. Actual
priming occupancy, sealed junctions and later PCR primer registers
remain open. The sequencing endpoint records the reported
NovaSeq paired-end 150-base acquisition.
[Published Figure 1A and SMM library preparation Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8993124/)


## Selected SMM-seq preparation and readout

The published Methods distinguish the pulse-RCA library and the undiluted conventional comparison. The pulse-RCA graph accounts separately for the primer, polymerase, dNTP mix, solution components and cycle program. The inferred selected duplex keeps a copied hairpin UMI and its adjacent genomic interval from the same RCA product. Exact dumbbell seals, occupied PCR primer sites and sample-index oligo orders remain open.

The normal human hepatocyte deposit DS2_L11 (SRX11966074/SRR15669412) confirms NovaSeq 6000 and two fixed 150-base archived reads. The analysis uses UMI families to compare evidence across original strands. The positions of the UMI bases in the reads and the instrument index acquisition remain open. [ENA experiment](https://www.ebi.ac.uk/ena/browser/view/SRX11966074) · [NCBI run](https://www.ncbi.nlm.nih.gov/sra/SRR15669412)

## Library unit and publication review, 2026-12-21

🟡 The representative fragment has AluI cuts (AG|CT, blunt) at both ends; MluCI fragments carry filled AATT ends instead and follow the same route. End preparation adds one 3′ dA per strand. The HpyCH4III-cut hairpin brings a 3′ dT, so each sealed hairpin reads, in the circle, 5′ GT, the six-base UMI, the stem and Read 2 arm `AGATCGGAAGAGCACACGTCTGAACTCCAGTC`, the deoxyuridine, the complete TruSeq Read 1 arm and then the filled UMI copy, AC and the dT that joins the next genomic strand.

🟡 The Methods name only “P5 and P7 dual index oligos”. Under the 2026-12-20 standard-chemistry rule the model draws them as the standard Illumina i5 (P5, 8-base index, TruSeq Read 1) and i7 (P7, 8-base index, TruSeq Read 2) primer families. The i5 primer pairs with the copied Read 1 arm; the i7 primer extends the hairpin Read 2 arm by AC, as for the NEBNext hairpin adaptor, whose sequence the P5_HP6N hairpin contains after its 17-base 5′ extension. Each amplicon therefore carries one genomic strand flanked by both hairpin UMIs: Read 1 and Read 2 each start with a copied UMI followed by ACT and the fragment end. The index values and index cycles are not reported; the archived L11 run stores two 150-base reads.

🟢 The Results (line 76) describe repeated denaturation, annealing and extension in pulse-RCA, whereas the printed program (line 138; PDF p. 4) loops to the 60 °C step. This is declared as a source discrepancy on the page; the model keeps the printed program.

The earlier hold (historical NEB/BIORON components, cleavage population, dumbbell junctions and RCA/PCR geometry) is discharged on that basis: the junctions follow from the printed hairpin and cut site (inferred, representative); NEBNext Ultra II, Q5 and the BIORON polymerase are standard vendor reagents; the Methods delegate no step to another paper (ref. 9 is background for the polymerase). No reads were sampled in this pass; a bounded check of SRR15669412 for reads starting with six bases plus ACT would test the inferred UMI position.
