# TELL-seq — research notes

## Defining source

Chen Z, Pham L, Wu T-C, et al. *Ultralow-input single-tube linked-read library method enables short-read second-generation sequencing systems to routinely generate highly accurate and economical long-range sequencing information.* Genome Research 2020;30:898–909. [doi:10.1101/gr.260380.119](https://doi.org/10.1101/gr.260380.119) (open full text PMC7370886).

## Sources read

- 🟢 Bounded pass 2026-10-17 (round breadth-first-20) used the published version. The PMC7370886 JATS and PDF were fetched with `python3 tools/get_sources.py --slugs tell-seq__10.1101+gr.260380.119`. Sections read: Results "Clonal barcoding with simultaneous capture and strand transfer reactions" and the Figure 1 legend (JATS lines 80–88); Figure 1A/B, inspected in the rendered PDF on p. 899; Methods "TELL-seq library construction and sequencing" and "Primary sequencing data processing" (JATS lines 178–188).
- 🟢 Supplemental Figure S1 was inspected in the rendered original. So was the Supplemental Code Tell-Read user guide, section "Sample index names" (pp. 11–12).
- The bioRxiv 852947 v1 preprint is superseded and is not used for current claims.
- Not re-read in this pass: the Universal Sequencing Technology TELL-Seq WGS Library Prep and Library Sequencing user guides. They are not in the source bundle.

## Evidence record

- 🟢 0.1–5 ng genomic DNA, 3–10 million barcoded TELL beads, non-barcoded beads and transpososomes are mixed in one 0.2-mL PCR tube (Figure 1 legend). Methods give 0.1 or 0.5 ng microbial DNA with about 3 million beads, and 5 ng human DNA with about 8 million beads.
- 🟢 MuA strand-transfer complexes (STCs) are captured onto bead barcode oligos while strand transfer is still happening. The Results describe this as strand transfer plus hybridization. Non-barcoded spacer beads and higher viscosity keep the barcoding clonal.
- 🟡 Supplemental Fig. S1A Method 1 lists transpososomes + barcoded beads + ligase + genomic DNA in one reaction. The Results text maps this simultaneous method to TELL-seq. The model therefore lists a ligase in the barcoding step, but the ligated junction is not described.
- 🟢 A second transpososome tags DNA between STCs and introduces the second amplification priming site. STCs are then broken and the magnetic beads washed. Methods: "TELL beads with captured barcoded DNA were amplified": 13–14 cycles for microbial samples, 8 for human. P5 and P7 are added in this PCR.
- 🟢 TELL beads are 3 µm and carry about 50,000 barcode templates each. About 1% of templates share a barcode with another bead. The molecular barcode is 18 degenerate bases (maximum homopolymer 6) drawn from a pool of more than 2.4 billion.
- 🟢 Sequencing: 2 × 146 paired-end reads, an 18-cycle Index 1 read (TELL barcode) and an 8-cycle Index 2 read (sample index), run on MiSeq/NextSeq (microbial) or NovaSeq (human) "based on the manufacturer's protocols". Reads are demultiplexed by I2, and I1 reads are the TELL barcodes.
- 🟢 The Tell-Read guide lists Index 2 primer names and 8-base sequences T500–T524, e.g. T501 `TGAACCTT`, T502 `TGCTAAGT`, and T500 `NNNNNNNN`. It does not say whether these are written in read orientation or primer orientation. The model keeps the sample index as a placeholder.
- 🔴 Neither the paper nor the inspected supplements print the bead adaptor, the transposon ends, the PCR primers or the Read 1/Read 2 region sequences. The schematic does not imply standard TruSeq or Nextera primer binding.
- 🟢 The [vendor sequencing guide Rev B](https://sagescience.com/wp-content/uploads/2020/10/TELL-Seq-Library-Sequencing-Guide_RevB.pdf), pp. 4–7, specifies custom R1, R2 and I1 primers. A multiplex Index 2 read requires the custom primer on NextSeq. MiSeq and NovaSeq use the onboard configuration described in the guide.

## Final construct

Figure 1B, read in the rendered original, gives the order P5 · 8-base sample index (Index 2) · Read 1 region · 100–400 bp insert · Read 2 region · 18-base TELL barcode (Index 1) · P7. In the arrows, Index 1 reads from the Read 2 region into the barcode and Index 2 reads from the Read 1 region into the sample index. In Figure 1A the bead barcode oligo is joined to the first (blue) transposon end, which is the Read 2 region. The second (red) transpososome supplies the Read 1 region.

**Model correction (2026-10-17):** the earlier model drew the 8-nt sample index on the P7 side after the barcode, with separate invented Index 1/Index 2 primer sites. It also swapped the Read 1/Read 2 roles of the two transposon ends. Both now follow Figure 1B.

Other changes in the same pass:
- After STC disruption the fragments stay on the beads. The bead wash is now the represented separation step.
- Fragments lacking one of the two different priming ends are now an unresolved candidate, not a discard.

Reads that share an I1 barcode are linked back to one long input molecule. The short genomic fragments themselves remain ordinary paired-end inserts.

## Open questions

- STC-disruption condition, wash buffer and PCR polymerase (kit reagents). These need the TELL-Seq WGS Library Prep user guide (deferred).
- Which ligase is used, and the exact junction it makes on the bead (Supplemental Fig. S1 only names "ligase").
- Bead adaptor, transposon-end sequences and complete PCR and sequencing-primer footprints.

## Native substrate and library amplification

Figure 1A shows the second transpososome supplying the distal priming region
before STC disruption and bead washing. The diagram carries this washed,
bead-associated fragment into PCR. The other target region is inferred on the
bead side of the linked barcode from the endpoint order in Fig. 1B. The diagram
labels regions and leaves individual footprints and adapter duplex geometry open.

The [vendor WGS library-prep guide v5](https://sagescience.com/wp-content/uploads/2020/10/TELL-Seq-WGS-Library-Prep-User-Guide_Doc100005v5.pdf),
pp. 17–19, lists Primer I and T5-series Primer II in the amplification mix. Its
paired sequencing guide places the T-series multiplex index at Index 2, on the P5
side in the paper. These sources identify the primer classes. The historical
primer bodies and exact sites used for the paper remain unresolved. The model
retains the study's eight human or 13–14 microbial cycles.

## Cited predecessor scope

The [stLFR paper](https://doi.org/10.1101/gr.245126.118) supplies linked-read context and a comparison for human structural variant calls. Its own branch-ligation library and BGISEQ acquisition do not establish the reagents or sequencing geometry of the human TELL-seq library.


The named WGS guide 100005 v5, Clean Up Library, separates the post-PCR supernatant from the TELL beads before AMPure recovery. The human library graph depicts that guide-qualified transfer and cleanup before the publication’s Qubit dsDNA BR assay. Exact study guide revision and recovery remain unassigned.


## Read-backed library tracts, 2026-12-20

Cited-method review was already complete (source checklist: paper, preprint, media, UST
WGS guide 100005 v5, UST sequencing guide Rev B, stLFR predecessor, all read), and the
bead adaptor, transposon and primer oligos are printed in none of them. A bounded public-read
check was therefore made.

- Sample: ENA SRR10584145 (BioProject PRJNA591637 of this paper; *C. jejuni* NCTC 11168
  TELL-seq library, Illumina MiniSeq, paired 146-nt FASTQ). First 4 MB of each gzip FASTQ
  (78,648 Read 1 and 76,656 Read 2 records), kept under `$CHEM_DATA/reads/<slug>/` with a
  manifest. The FASTQs hold genomic Read 1/Read 2 only (no index FASTQ, no barcode prefix).
- Method: per-position consensus (≥90% agreement) of adapter read-through after anchors.
- 🟡 Read 1, after the insert (26,544 reads with `GAAGCGGCGCACGAAAAACG`; the preceding T is
  constant): `TGAAGCGGCGCACGAAAAACGCGAAAGCGTTTCACGATAAATGCGAAAAC` (the complement of a
  transferred Mu end ending `…CGCTTCA-3′`), then
  `GGGAACGGATGGAGGTGGAGTAAGTGACCTGTCCCAGCGTCTCCACATGACCA`, then 18 variable bases (positions
  6–7 and 12–13 restricted to Y/R, about 1,400 reads), then
  `ATCACCGACTGCCCATAGAGAGGCTCTGG` and the P7 complement `ATCTCGTATGCCGTCTTCTG…`
  (≈450–800 reads reach these; 85–95% agreement).
- 🟡 Read 2, after the insert (25,891 reads with `GGGCCGGTGCAGTTAATG`; 7,769 reads also reach
  the P5 complement): `TGGGCCGGTGCAGTTAATGTAGGGAAAGAGTGT`, the constant sample index
  `AGAGAACA`, then `GTGTAGATCTCGGTGGTCGCCGTATCATT` (P5 complement). In library top-strand
  orientation the Read 1 region is `ACACTCTTTCCCTACATTAACTGCACCGGCCCA` and the index is
  `TGTTCTCT`, which is T503 in the Tell-Read guide, so that guide lists indexes in top-strand
  orientation.
- Model change: the final library, bead-captured states and PCR precursor now carry these tracts
  as inferred, read-backed segments. A 29-base tract between barcode and P7 is not drawn in
  Figure 1B but is observed. No Mu end is seen on the P5 side: the Read 1 region abuts the
  insert directly, so the second end's joining chemistry is not described; the model no longer
  calls it a MuA end.
- 🔴 Still not published (UST): the bead adaptor 5′ of the observed tract, Primer I and Primer
  II bodies, and the custom Read 1, Read 2 and Index 1 primers. The reads show the tracts the
  primers sit in, not their boundaries; the library PCR therefore carries a
  `PCR_PRIMER_EXCEPTIONS` entry. Scope: one microbial MiniSeq library from the same paper and
  kit; the human NovaSeq libraries were not sampled.
