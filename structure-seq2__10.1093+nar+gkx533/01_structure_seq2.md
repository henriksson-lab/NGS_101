# Structure-seq2

**Defining source:** Ritchey *et al.*, *Nucleic Acids Research* (2017),
doi:10.1093/nar/gkx533. The PMC text, main figure and nucleotide-explicit supplementary
Figure S1 were read.

## Evidence used

- 🟢 The paper specifies in-vivo DMS probing, random-hexamer RT and matched −DMS controls.
- 🟢 Methods publish the phosphorylated/blocked six-degenerate-base hairpin donor, T4 DNA
  ligation, both PCR primers, 220–600-nt selection and 150-cycle MiSeq endpoint.
- 🟢 Nucleotide-explicit Supplementary Figure S1 gives the 27-nt RT primer and the
  custom primer used to skip the common 22-nt prefix; the custom primer is the terminal
  33 nt of the published forward primer.
- 🟢 PAGE and biotin-dCTP/streptavidin branches are alternative purification routes.

## Construct logic

Random priming samples transcript positions, DMS establishes the stop, and the degenerate
hairpin creates a ligatable duplex at diverse cDNA ends. The custom primer begins at the
unique boundary rather than consuming cycles on invariant adapter sequence.

The PCR endpoint is represented as a six-base-index member of the paper's stated
6–8-base index family. This makes both the custom 150-cycle Read 1 and the multiplexing
index-primer landing sites exact without pretending that every library used the same
index length or sequence.

## Bounded curation round 4 (2026-10-16)

Inspected: Published PMC5737731 JATS63–105, DMS treatment, RT, purification variants, T4DNA ligation and sequencing.

Added RNaseH digestion after SuperScriptIII55°C50min RT. Explicitly selected the PAGE branch and separated biotin/streptavidin and original-Structure-seq comparison variants. Confirmed published hairpin donor and single-read150.

Deferred: Published SupplementaryFigS1 and full primer geometry, two PAGE selection states, selected index width and ligation temperature wording; no new publication error asserted. This pass does not establish a complete source review or publication-wide absence.

## Reagent states (2026-10-17)

- 🟢 RT primer `rt_primer`: 5′-CAGACGTGTGCTCTTCCGATCNNNNNN-3′, read from the rendered
  Supplementary Figure S1 (File006 p. S2, step 1A, drawn 3′→5′); the extracted text has
  no bases, so the source-oligo guard carries a declared figure-only exception.
- 🟢 Hairpin donor `ligate_adapter`: Methods print
  5′-pTGAAGAGCCTAGTCGCTGTTCANNNNNNCTGCCCATAGAG-3′-Spacer (C3); the same donor is drawn in
  Figure S1 step 3A.
- 🟢/🟡 Indexed reverse primer `library_reverse`: Methods print
  5′-CAAGCAGAAGACGGCATACGAGAT-barcode-GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC-3′ with a 6–8-nt
  barcode. The fixed arms are verbatim; the six-base barcode window is the representative
  member already used for the final library, not a source-fixed length.

## Native graph migration (2026-10-18)

Replaced shared RNA-end recipe with native DMS/RNA extraction-polyA/RT/RNaseH/above50PAGE/hairpinligation/above90PAGE/Q5PCR/220-600PAGE graph. Actual RT-derived single-strand cDNA and full modified hairpin donor are covalently joined before PCR; PCR no longer uses final-library geometry. RNaseH cleavage products unresolved rather than discarded. Donor TGAA/TTCA four-base stem explicitly reconstructed by HairpinTopology using FigureS1 geometry; degenerate target pairing remains unvalidated. Custom R1 150 bases and selected representative six-base index retained as qualified member of source6-8 family.

Read Published PMC5737731 JATS Methods63-105 and Results119-147; published File006 supplementary PDF rendered Figure S1 pS2 and captions S1/S3/S4.. The source scraper was run; Figure S1 was inspected as a rendered original. Native ligation pairing and first-cycle conversion remain unvalidated even though the donor stem can pair. This bounded pass does not accept a missing-information claim.

## Critical implementation follow-up (2026-10-18)

Removed the acquired six-cycle index default. The drawn six-base barcode remains a representative physical member of the published six-to-eight-base family. Figure S1 shows an index primer, but the inspected scope does not assign six acquired index cycles; the structured read table leaves acquisition length unassigned.

The PCR endpoint retains the RT-primer random hexamer as an explicit copied N6 region
between the biological extension and the reverse-primer arm. It is not silently
absorbed into the biological insert or treated as an acquired index read.

## Initial library PCR

The forward primer pairs through 22 bases of the ligated donor arm and
loop. Its extension copies the RT handle, providing the 21-base
annealing site for the indexed reverse primer. The views show successive
copying on a representative native cDNA, keeping the terminal C3 block
on the original donor and the sample index in the reverse primer's 5′
extension. Other degenerate pairing configurations remain open.

## Hairpin-splinted cDNA ligation

The published Methods, Results on ligation bias, and Supplementary Figure
S1 step 3A show the four-base hairpin stem and the adjacent six-base
degenerate region. The model pairs that region to a compatible cDNA 3′
end and places its hydroxyl beside the donor’s 5′ phosphate. The donor
arms belong to one strand, with the C3 block retained at its 3′ terminus.
The [cited Kwok et al. ligation method](https://pubmed.ncbi.nlm.nih.gov/23399535/)
establishes the same hairpin-assisted joining principle. The model uses
the donor printed by Structure-seq2, and the bases of each occupied
cDNA–donor pair remain variable.

The production PCR checks the indexed reverse primer on the retained
forward-primer copy. This verifies the copied RT-handle contact on that
strand. The selected index and complete PCR product population remain open.

## Residual ligation classes (2026-12-20)

🟢 The Figure 2A legend says excess 27-nt RT primer can ligate to the
40-nt hairpin adaptor, forming a 67-nt by-product with no insert. The
Methods PAGE step targets the excess 40-nt donor and that 67-nt
by-product. The residual output of the ligation is now drawn as these
two source-defined molecules: the unreacted donor
(5′-phosphate, 3′-C3) and the RT primer joined directly to the donor.
It replaces the former "unassigned residual donor/primer-donor
population" placeholder. Carryover after PAGE remains unquantified.
