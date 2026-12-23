# o2n-seq

Ultrasensitive and high-efficiency screen of de novo low-frequency mutations by o2n-seq. Nature Communications (2017), [doi:10.1038/ncomms15335](https://doi.org/10.1038/ncomms15335).

Source scope: 🟢 published main PMC5458117 Methods121–151, Results65–67, analysis165–172; published supplement PDF Fig1 caption and remaining figure captions read. Two originals read; the Fig1 original graphical layout remains deferred because text extraction omits its strand drawing. Mandatory scraper reviewed (8 candidates/3 files). No complete linked-source or absence audit. The private graph selects the uncaptured o2n route, not comparator Cir-seq or AmpliSeq.

🟢 o2n-seq uses nick-controlled copying of a single-strand circle. It does not assert independent agreement of the two original duplex strands. The source contrasts controlled nick-directed strand displacement with unbounded RCA; importing Phi29/GenomiPhi from its separate Cir-seq comparator would change the method. Reported consensus is from the two tandem copies within PE reads, not cross-cluster barcode families.

🟢1–4µgDNA in130µlAE is shearedCovarisS220,10%duty/intensity5/100cyclesburst/600s below4°C, purifiedOligoCleanConcentrator,4%agarose80V70min,60–120bp bands extractedMinElute6×QG. The alternative900s/no-gel route remains separate. E7442S endprep:55.5µlDNA+6.5µlbuffer+3µlenzyme,20°C30min/65°C30min. AddE7445Sligasemix15µl+adapter2µl+enhancer1µl,20°C30min/65°C5min/ice. MinElute cleanup,65°C5min/ice,1.8×AMPure; QubitdsDNAHS is independent QC.

🟢 First-adapter orderings, both5′ phosphorylated:

```
/5phos/5′-GATCAGTCGTACGTGCTTACTCTCAATAGCAGCTT-3′
/5phos/5′-GTGGGCAGTCGGTGAACGACTGAUCT-3′
```

The internalU is DNA deoxyuridine, retained as a nicking substrate. Equimolar strands are annealed to50µM in10mMTrispH7.5/1mMEDTA/0.1mMNaCl,94°C5min then0.1°C/s cooling toRT. The published Y structure/full sealed ligation geometry is not reconstructed from the caption alone.

🟢30µlDNA<300ng is denatured95°C3min/ice3min;3µl10×CircLigaseIIbuffer,1.5µl50mMMnCl2,1.5µlCircLigaseII(stated100U) are added.60°C14h/25°C2h/95°C2min/ice3min. ExoI1µl+ExoIII1µl+Fpg1µl37°C1h; MinElute3×ERC, then independentQubitssDNAQC. No perfect linear/damaged-DNA digestion or recovery is imposed.

🟢 Second-strand annealing:15.8µlcircleDNA+1µlprimer+2µlNEBuffer4,95°C3min/45°C5min/ice3min. Add0.5µl2.5mMdNTP/0.2µl100×BSA/0.5µlT4DNApolymerase,25°C30min/75°C20min. USER1µl37°C30min/50°C4min/ice,1.5×AMPure. Bst2WarmStart strand displacement:16µlDNA+2µlisothermalbuffer+1µl2.5mMdNTP+1µlenzyme,60°C1h;1×AMPure. Exact primer identities, nick sites and products remain unassembled rather than replacing them with generic random priming or unbounded concatemer predictions.

🟢 Standard NGS finishing is another endprep/ligation:18.5µlDNA+2.17µlbuffer+1µlenzyme20°C30min/65°C30min, then5µlligasemix+0.33µlenhancer+0.17µlNEXTflex514102barcodeadapter20°C30min;0.8×AMPure.50µlPCR contains24µlDNA,1µlNEXTflexPrimerMix,25µlKAPAHiFiHotStartReadyMix.98°C45s;5–11cycles98°C15s/65°C30s/72°C1min;72°C4min/4°Chold. Twice0.8×AMPure or2%gel size selection precedes optional capture/sequencing. Source o2n acquisition is HiSeq2500PE125; comparatorCir-seqPE250 and validationAmpliSeqPE150 are separate. Computational first5base/internaladapter trimming and PE-copy consensus do not remove physical DNA.

## Selected laboratory K-12 library

The private workflow represents the ordinary W3110 and DH5α laboratory
K-12 benchmark prepared by o2n-seq. SRX2043271 identifies WD100BLP-1 as
an o2n replicate of those strains. Run SRR4053715 stores two fixed
125-base reads per spot on HiSeq 2500. The figure-derived interior shows two
copies of one original strand separated by the intervening adapter.
The archive does not assign the true NEXTflex index, occupied read-primer
contacts or the particular size-selection option.
[Matched SRA run](https://www.ncbi.nlm.nih.gov/sra/SRR4053715)

## First adapter and original-strand closure

The printed oligos pair through a ten-base stem, with a 3′ T on the
deoxyuridine-bearing adapter strand. The representative ligated strand
retains both adapter–insert bonds and transfers directly into the closed
ssDNA. The closed strand retains its dU. The exact second-strand primer and
downstream displacement geometry remain unresolved.

### Historical NEXTflex PCR comparator

Appendix A of the period Bioo NEXTflex DNA Sequencing Kit manual (5140-02)
prints the reference adapter and both PCR primer orders. The graph checks
primer 1 against a complete copy of the reference P5 arm's prefix and
primer 2 against the printed P7 arm's suffix. These contacts are a vendor
comparison for the study's NEXTflex 514102 barcode set. The study stock's
full orders, selected barcode and occupied contacts remain unresolved.
[Bioo 5140-02 manual, Appendix A](https://www.zoology.ubc.ca/~rieseberg/RiesebergResources/wp-content/uploads/2012/03/5140-02-NEXTflex-DNA-Sequencing-Kit.pdf#page=19)

## Wave-3 publication check (2026-12-21)

🔴 Open: the Methods add "1 µl of primers" for second-strand synthesis without naming them. Supplementary Fig. 1 step 5 draws the new strand with its 5′ end against the adapter-proximal AGATC and its 3′ end paired to TACTCTCAATAGCAGCTT, leaving a 12-nt gap, but prints no primer order. Read starts in SRR4053715 (after the five-base trim) may resolve it. 🟡 The NEXTflex 514102 adapters and primer mix are standard TruSeq-type chemistry and can be drawn inferred on the final library; that ends fix was not implemented in this pass. The `pending` hold stays.

## Second-strand primer reading (2026-12-22, drawing round)

🟢 Supplementary Fig. 1 step 5 (rendered original, inspected at 300 dpi) draws the new strand with its 5′ end `GATCT` opposite the `AGATC` formed by the insert dA and the first adapter strand. Synthesis runs from there into the insert, around the circle through the dU adapter, and ends at `…GAGAGTA-3′`, 12 nt short of its own 5′ end. The analysis section says intact reads begin with "5 bases from the primer used for second-strand synthesis" and then the target DNA. 🟡 Together these suggest a primer family with a 5′ `GATCT` anchor and a 3′ portion that pairs with the unknown insert, for example random bases. The Methods add only "1 µl of primers" and print no order. The 3′ composition, its length and any internal nicking base remain unassigned. The read starts of SRR4053715 could test the `GATCT` anchor and show whether the following bases match the genome. Read sampling was outside this round, so the `pending` hold stays. The NEXTflex primer mix components are now declared as the P5 and P7 PCR primers from the Bioo 5140-02 Appendix A, marked inferred under the 2026-12-20 rule.

Remaining for a publishable page: (1) bounded read-start check of SRR4053715 for the second-strand primer, then the inferred primer contact and Bst displacement drawn on the circle; (2) NEXTflex adapter ends (TruSeq-type P5 arm and indexed P7 arm, six-base index unassigned) on the final library, with a `SequencingReadout` and `assemble_page` marker.

## Read check of the second-strand primer and library ends (2026-12-23)

Bounded sample: the first 20,000 spots of SRR4053715 (SRX2043271, WD100BLP-1, laboratory K-12 o2n replicate 1), both 125-base mates. The download script, reads and manifest are in `/husky/temp/o2n-seq_reads/`, outside the repository. The cited library methods had already been reviewed: the published Methods and Supplementary Fig. 1 for the o2n steps, and Bioo 5140-02 for NEXTflex. No other library method is cited.

- 🟢 (read observation) Mate starts: in 14,822 of 20,000 spots one mate starts with `GATCT` and the other with `CT` (7,934 with GATCT in mate 1, 6,888 in mate 2). Only 6 spots start GATCT in both mates and 154 start CT in both. Over all 40,000 reads, 16,605 start with GATCT and 17,986 with CT.
- 🟢 (read observation) In GATCT reads the internal adapter is the reverse complement of the dU strand, `AGATCAGTCGTTCACC` (4,207 reads, against 3 with the first-strand arm). In CT reads it is the first adapter strand, `AGATCAGTCGTACGTG` (6,154, against 88).
- 🟢 (read observation) In 7,644 pairs where the CT mate's copy is bounded by the adapter, the GATCT mate's sequence from base 6 is the reverse complement of that copy in 7,324 pairs, at the same register (offset 5). The mismatch rate is about 0.1 % and flat over the first 30 positions. No NEXTflex read-through (`AGATCGGAAGAGC`) is seen, because every molecule is longer than 125 bases.
- 🟡 Consequence for the primer: the new strand's 5′ end is `GATCT` immediately next to the copied insert. GATCT is the complement of the insert dA plus the first four first-adapter bases (`AGATC`). A random-primed start would fall anywhere in the insert, so the primer's 3′ end sits on the insert–adapter junction and the primer lies on the first adapter. No primer base 5′ of GATCT appears in the library. Supplementary Fig. 1 step 5 leaves a 12-nt gap between the new strand's 5′ GATCT and its own 3′ end. The model therefore draws the primer as `GCACGTACGACTGATCT` (inferred). Its 3′ GATCT is observed in the reads. Its 5′ 12 nt are complementary to first-adapter bases 5–16, which is the drawn gap. That portion is shown released before displacement synthesis. How it is removed (for example dU + USER) and its exact length are not reported, so both are marked inferred.
- 🟡 Consequence for the library: the reads confirm the Supplementary Fig. 1 step 6 tandem-copy molecule. One end has the new-strand 5′ GATCT; the other has the original strand's 5′ CT, the bases after the opened dU. Both ends occur in both mates, as expected for a Y adapter ligated in either orientation. The NEXTflex adapter and primers are drawn from the Bioo 5140-02 Appendix A reference orders (standard chemistry, inferred), with the six-base 514102 barcode as a placeholder.
- The `pending` item is covered by these reads and inferences, and the page now carries the complete marker. Still open: the primer's removal chemistry, its exact 5′ length and the study barcode member.
