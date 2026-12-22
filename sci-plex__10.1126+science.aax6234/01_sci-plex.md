# sci-Plex — source notes

Srivatsan SR, McFaline-Figueroa JL, Ramani V, et al. “Massively multiplex
chemical transcriptomics at single-cell resolution.” *Science* 367:45–51 (2020).
The schematic follows an endogenous transcript and a separate hash from the
human–mouse pilot, GSM4150376. The culture-well and index orders below
illustrate the reported chemistry. Their assignment to a particular
nucleus remains open.
[Defining article](https://doi.org/10.1126/science.aax6234)
[Published Supplementary Materials](https://www.ebi.ac.uk/biostudies/files/S-EPMC7289078/NIHMS1595611-supplement-Supplemental_Materials.pdf)
[GSM4150376](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4150376)

## Original evidence

The published Supplementary Materials pp. 4–5 describe preparation of the
two-level libraries. Figure S1B independently places the TruSeq Read 1
handle, UMI, RT index and dT tract on the RT primer opposite the
polyadenylated hash. The authors’ twelve IDT ordering workbooks carry 1,152
hash oligos with a shared Nextera Read 2 arm, a 10-base hash, a literal
`B` (C, G or T in the published Methods) and A32. Plate 1, well A1, gives
the order below without a printed modification.

```text
sciPlex_0  5′-GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGTTCTCGCATGBAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA-3′
```

[Author plate 1 order](https://raw.githubusercontent.com/cole-trapnell-lab/sci-plex/master/reagents/IDT_hash_oligo_order_forms/plate1_for_ordering.xlsx)

The published sci-Plex Methods cite Cao et al. 2017, ref. 25, for its
unique indexed dT and indexed P5/P7 oligos. The exact Cao Supplementary
Methods pp. 37–39 give the two-level orders below. Variable widths follow
the order and native acquisition declaration. The displayed families
retain variable index members. The 2017 preparation conditions do not
supply the study-specific sci-Plex settings.

```text
RT  5′-ACGACGCTCTTCCGATCT[8N][10-base RT index][dT30]VN-3′
P5  5′-AATGATACGGCGACCACCGAGATCTACAC[i5]ACACTCTTTCCCTACACGACGCTCTTCCGATCT-3′
P7  5′-CAAGCAGAAGACGGCATACGAGAT[i7]GTCTCGTGGGCTCGG-3′
```

[Cao 2017 Supplementary Methods](https://www.ebi.ac.uk/biostudies/files/S-EPMC5894354/NIHMS956226-supplement-supplement_1.pdf)

## Retained molecular route

1. A distinct polyadenylated DNA hash accompanies nuclear lysis in each
   culture well. The nuclei are fixed, pooled, pelleted and stored frozen.
   The source does not assign a quantitative fate to free hash molecules
   during the pellet recovery.
2. Thawed nuclei are permeabilized and washed before indexed oligo(dT)
   priming. The primer independently copies endogenous RNA and the
   associated DNA hash and supplies an eight-base UMI and 10-base RT
   index to both classes. In the illustrated register, dT30 pairs to
   the hash poly(A), V pairs to B, and the terminal N pairs to the last
   hash base. RT copies the other nine bases and the complete distal
   Nextera handle. The exact priming register is inferred.
3. RT is stopped and the nuclei are pooled and sorted into second-round
   wells. The written two-level workflow reports 150 nuclei per well,
   while Figure S1I shows varying loads for the separate doublet test.
   Second-strand synthesis gives both duplex classes before custom TDE1.
4. The transcript’s productive distal cut is inferred to acquire an
   S7–mosaic end with a nine-base stagger because its reported P7 primer
   uses S7. The exact cut and the complement’s full modification and
   stock identity remain open. The hash already carries a compatible S7
   region. The modeled intact hash retains it through exposure to the
   tagmentation mixture, whose cleavage outcomes remain open.
5. The native source stops tagmentation with Zymo DNA-binding buffer
   and transfers AMPure XP-purified material to the PCR plate. The
   initial 75 °C hold can fill the recessed transcript end. In the
   following 18 cycles, the P5 primer copies from the RT-derived handle
   and the P7 primer from the compatible S7 footprint. The two
   amplicon classes receive the same well-level PCR index pair.
6. Well libraries are pooled, concentrated with Zymo DNA Clean &
   Concentrator and recovered by 0.8× AMPure XP. The study measures
   concentration by Qubit and library size by TapeStation before
   sequencing on NextSeq 500. The bead procedure cites Beckman’s
   standard handling and leaves the historical vendor revision open.

## Sequencing readout

The published pilot Methods report **Read 1 18, Index 1 10, Index 2 10,
Read 2 52 cycles**. Read 1 carries UMI8 and RT-well barcode10. The two
indexes encode the PCR well. Read 2 reports cDNA for a transcript
molecule or the 10-base hash followed by the intervening B and
poly(A) for a hash-derived molecule. The depicted primer contacts
are inferred from the inherited orders.

The published analysis checks Read 2 bases 1–10 against the hash
panel and examines poly(A) at bases 12–16. The released parser checks
AAAA at bases 12–15. Its two-level Read 1 script extracts bases 1–8
and 9–18, parses the PCR-well pair from the demultiplexed name and
moves those annotations onto the Read 2 record. These operations
follow sequencing. No raw reads were sampled.

[Two-level Read 1 parser](https://github.com/cole-trapnell-lab/sci-plex/blob/079639c50811dd43a206a779ab2f0199a147c98f/process_from_raw/sci-RNA-seq-pipeline-scripts/put-read1-info-in-read2.awk#L46-L72)
[Released hash parser](https://github.com/cole-trapnell-lab/sci-plex/blob/079639c50811dd43a206a779ab2f0199a147c98f/process_from_raw/sci-RNA-seq-pipeline-scripts/parseHash.awk#L48-L56)

## Source limits

The selected route relies on the recovered Science Supplementary
Materials and the exact Cao two-level oligo families. The earlier
placeholder outer arms and preprint-only P7 comparison were superseded
once those originals were available. The complete custom TDE1 stock
composition, selected RT and PCR members, exact transcript cut positions
and historical AMPure XP guide revision remain unassigned. The cited
lysis-buffer predecessor and Beckman procedural reference remain for a
follow-up source pass. The three-level workflow is outside this pilot.

[Lysis-buffer predecessor, ref. 24](https://doi.org/10.1126/science.aab1601)
[Beckman AMPure XP protocol locator](https://www.beckman.com/reagents/genomic/cleanup-and-size-selection/pcr/ampure-xp-protocol)
