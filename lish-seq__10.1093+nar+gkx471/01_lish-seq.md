# LISH-seq

[Credle et al., published defining article](https://doi.org/10.1093/nar/gkx471), *Multiplexed analysis of fixed tissue RNA using Ligation in situ Hybridization* (2017).

🟢 Sources read: published PMC5737328 Methods76–112; published supplement Additional Figure4 (originalp6), TableS1 hRPS19_2 (originalp7), TableS3 whole primers (originalp11). Mandatory whole-bundle oligo scraper run; original rendered table columns checked, rather than trusting interleaved extracted text. Two originals in this capped pass, no absence audit. Fixed-tissue immune-panel Plus-slide branch selected; LCM thermal release, analytical qPCR and fungal ONT adaptation remain alternatives of this method.

## Preparation

🟢 Source10µm formalin-fixed paraffin sections onPlus slides:60°C1h bake, Trilogy95°C2×30min,4water rinses,3×10minPBS/.1%Triton,2×5minprehyb2×SSC/20%formamide/.1%Tween. Hybridize250µlbuffer with5pMeach of an equimolar probe panel,60°C30min then45°C2h. Buffer includes2×SSC/20%formamide/.2mgmlBSA/2mMvanadyl/1mgmlE.colitRNA/.1gml dextransulfate. The tRNA is an actual molecular carrier contribution, not an inert omitted label.

🟢 Wash45°C2×SSC/2mMvanadyl/1mgmltRNA then37°CRnl2buffer. Ligate200µl1.5UµlRnl2,37°C2h,50mMTris/10mMMg/5mMDTT/1mMATP. Aspirate reaction mix and wash2×SSC. Release in150µlRNaseHmix6U,50mMTrispH8.3/75mMKCl/3mMMg/fresh10mMDTT,37°C30min. Aspirate released solution,20,000g15min4°C, collect cleared supernatant; tissue residue/pellet have distinct physical fates. OligoClean&Concentrator purifies released material. Exact recovery, RNA-cleavage spectrum and reporter preservation are unassigned.

## Whole source oligos and chemical distinction

🟢 TableS1 hRPS19_2 left3′-Diribo: `GGAGCTGTCGTTCACTCTAGAACCAGTTCTCATCGrUrA`; right5′-Phospho: `/5Phos/GGGAGCAAGCTCTTTGTGCTAGATCGGAAGAGCACAC`. Both probes contain37 nucleotides. The intended sealed reporter has two internal RNA residues, with a terminal RNA-A3′OH joined to the right DNA-G5′P. RNA-template cleavage does not itself turn these reporter RNA residues into DNA.

🟡 Fig. 1 and Table S1 support a representative nicked hRPS19_2 complex. The
model reconstructs the target RNA interval as the reverse complement of the two
20-base target arms and places both probes on that single interval. The outside
primer tails remain unpaired, and Rnl2 seals the RNA-A 3′-OH to DNA-G 5′-phosphate
nick while both arms are still bound. The selected sealed reporter retains the
original RNA chemistry. The target transcript accession and full occupancy of the
multiplex panel remain unassigned.

The PCR-copied DNA sequence and original chimeric probe class must be distinguished. Full target occupancy, other panel members, off-target ligations and residual unligated probes remain populations.

🟢 TableS3 OF `AGATCGGAAGAGCACAC`; OR `GGAGCTGTCGTTCACTC`. P5/i5 ordering `AATGATACGGCGACCACCGAGATCTACACBBBBBBBBACACTCTTTCCGATCTGGAGCTGTCGTTCACTC`; P7/i7 ordering `CAAGCAGAAGACGGCATACGAGATBBBBBBBBGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT`. B8 is explicitly “index nts”, not an IUPACB degenerate pool. Actual sample index values remain unassigned. The model retains the literal orderings and represents the index window as a typed sample-index placeholder.

🟢 CustomRead1 `ACACTCTTTCCGATCTGGAGCTGTCGTTCACTC`; customNextSeqi5 `GAGTGAACGACAGCTCCAGATCGGAAAGAGTGT`; standardi7 primer `GATCGGAAGAGCACACGTCTGAACTCCAGTCAC`.

## Source orientation discrepancy and sequencing

🟡 TableS1 prints the right probe3′tail identical to TableS3 OF. These literal strands do not provide opposed outside primers on the expected sealed hRPS19_2 reporter: an opposed primer at that end requires the reverse complement of the printed OF. TableS3 indexed P7 primer does end in that reverse complement. AdditionalFig4 is a schematic, and does not resolve the full effective preamplification ordering. The rendered Additional Fig. 4 (p. 6) draws opposed outside primers, one at each reporter end, with the labels OF and OR swapped relative to the Table S3 sequences. The 2026-12-21 review therefore models the preamplification with OR as printed and the reverse complement `GTGTGCTCTTCCGATCT` of the printed OF as an 🟡 inferred opposed primer, and draws the preamplified DNA copy of the reporter (T and A at the former RNA positions) as inferred. The printed sequences remain recorded, the comparison is shown on the schematic page as a published discrepancy, and the order actually used remains an inference, not a source value.

🟢 SourceHerculaseII preamplification20µl:95°C2min,20cycles95°C20s/59°C30s/72°C30s,72°C3min (30cycles for very small/LCM specimens, not merged into selected routine branch). Select2µl into20µlindexPCR10cycles. Pool actual indexed products, then twoQIAquickpurifications. SourceNextSeq500orHiSeq2500SE50, customRead1 and customi5 forNextSeq500. Source describes40nttarget-derived products; trim3′10readbases and align to possible probe-pair reporters. Mismatched ligation (~5%) is computationally filtered, not physically removed by an invented purification.

## Limits and linked sources

🟡 The bounded follow-up checked the [cited RASL precursor](https://doi.org/10.1093/nar/gku636), pp. 9147 and 9149 and Fig. 2D, for its design of adjacent 20-base arms and 3′-diribo/5′-phospho nick chemistry. The LISH-specific probe orderings come from Table S1. The predecessor uses its own amplification system and does not resolve the LISH OF orientation. Its linked Primer3 settings supplement and historical manufacturer column/polymerase instructions remain deferred. Main's ONTNSK-007 hairpin/leader fungal adaptation, LCM alternative and qPCR validation were inspected as boundaries but not modeled or split into extra protocols. Effective preamp primer, index landing, complete panel and other library allocations, and manufacturer internals remain unassembled. No missing-information claim has passed an absence audit.

### Indexed product pooling and serial column cleanup

The published Illumina sequencing Methods specify a physical pool of
the separately indexed PCR products followed by two QIAquick PCR
Purification Kit passes. The graph now identifies the preparations as
pool contributions, sends the first eluate to the second pass and
preserves the removed fractions for each pass. The April 2015 QIAquick
Spin Handbook (pp. 10–11, 18–19) supports the named kit family's
silica binding, wash and elution mechanism. The study-selected revision,
buffer choices, pool membership and molecular recovery remain open.
The indexed product is drawn on the inferred preamplified DNA copy.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5737328/)
[QIAquick Spin Handbook](https://manualzilla.com/doc/5682845/qiaquick%C2%AE-spin-handbook)

## Indexing-primer contacts on a reference copy

The published indexing Methods (JATS line 108) use a 2 µL aliquot
of the preamplification product. Additional Table S3 gives the
Dual_P5_BC and Full_RP_BC orders. The former ends in the OR arm and
the latter ends in the complement of the reporter's OF arm.
The model checks both inward-facing contacts on a conditional
full DNA copy of the Table S1 reporter. It distinguishes that
reference from the actual aliquot, since the printed OF
preamplification primer does not establish how the full copy
was produced. The NextSeq 500 library's 50-cycle single-end
acquisition is specified independently. Actual index assignments,
index cycle masks and the exact physical sequencing-primer
contacts remain open. No reads were sampled.

## Conditional NextSeq readout

In the version of record, “Illumina sequencing,” the author pipeline
removes ten bases from the 50-base single-end read. The conditional
copy of the hRPS19_2 reporter places the Additional Table S3
Custom_Read1_SP primer immediately before both target arms. Its
first 40 bases therefore reproduce the two probe-derived arms.
The figure and table also show read-primer contexts for the
two eight-base index regions. The selected tonsil instrument and
its exact index acquisition remain open. The founding
preamplification contact uses the inferred reverse complement of the
printed OF (see the orientation discrepancy above).
[Defining article and supplements](https://doi.org/10.1093/nar/gkx471)
