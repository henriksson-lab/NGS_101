# PAT-seq — capped source-qualified notes

Harrison et al. (2015), PAT-seq: a method to study the integration of 3′-UTR dynamics with gene expression in the eukaryotic transcriptome. DOI10.1261/rna.048355.114.

🟢 This is an NGS adaptation of the ePAT end-extension strategy, not merely a tail-length analysis applied to an ordinary RNA-seq library. The source directly credits Janicke2012 for the Klenow-mediated tagging component. The cited predecessor establishes the local extension principle, as described below.

🟢 Read sources: published main article PMC4509939, methodology/Methods; published `SuppMethods.docx`, steps1–7/reagent list. Mandatory whole-bundle primer scraper completed; adopted oligos were checked in those originals. Figures supplement and expression workbook remain unreviewed. The main article calls the laboratory-ready protocol “Supplemental file3”; the actual downloaded `SuppFile3_DGE_wt_vs_dccr4.xlsx` is expression data, while `SuppMethods.docx` is the workflow. Filename alone did not establish identity.

Published oligos, 5′→3′ unless explicitly indicated:

- Bio-EE: `[Bio]CAGACGTGTGCTCTTCCGATCTTTTTTTTTTTTTTTTTT`.
- SplintA: `CCCTACACGACGCTCTTCCG(rA)(rT)(rC)(rT)`. Both originals explicitly call this terminal block RNA and write rT. The model preserves that notation, without silently substituting rU; the intended ribonucleoside identity is an open question.
- SplintB: `NNNNAGATCGGAAGAGCGTCGTGTAGGG`; the annealing illustration also prints it antiparallel as `3′-GGGATGTGCTGCGAGAAGGCTAGANNNN-5′`. NNNN is a degenerate splint window, without a source-established identifier function. The local Scene constructor verifies that the full known B arm is the reverse complement of A and computes their alignment; this checks base pairing, without resolving the source rT chemical identity.
- Universal: `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCG`.
- ScriptSeq indexed reverse primer: named product only in the inspected scope; exact historical selection/landing remains unassembled, not confirmed undisclosed.

🟢 Selected detailed workflow: 1µg total RNA → Klenow exo-minus end extension using the separate biotinylated DNA as a template → limited RNaseT1 → immediate phenol/chloroform quench/extraction → streptavidin capture of DNA:RNA duplexes → washes → T4PNK phosphorylation/wash → preannealed mixed-sugar splintA/B ligation by T4RNL2 → wash → SSIII RT primed by the same bead-associated Bio-EE DNA → wash → formamide release/pulse-spin of beads → 6% urea-PAGE, yeast120–300base window → crush/soak/filter/precipitate →30µl →10µl into16cycle AmpliTaqGold360/index PCR. Remaining20µl is explicitly unresolved.

🟡 The junction panel aligns Splint B's degenerate four-base end with
the start of a representative RNA fragment. The full fixed Splint B
arm pairs with Splint A. The seal joins Splint A's 3′ hydroxyl to the
fragment's PNK-installed 5′ phosphate. Splint B remains a noncovalent
reagent, and the recovered state follows the covalently linked RNA
into RT. The selected RNA sequence, matching degenerate member and
chemical interpretation of the original rT notation remain open.

🟢 Ten percent of amplified product is used for an agarose intensity assay; the retained production material is pooled approximately stoichiometrically with other libraries. Facility bead cleanup and quantitation follow that pool. These analytical and production fractions remain separate in the graph. The biotin begins on a separate DNA template and subsequently on the RT primer/cDNA; it is not asserted to become a covalent tag on RNA during end extension. No complete RNA/DNA junction geometry, exact ligation efficiency or perfect capture is predicted.

Published differences retained: main Methods specify RNaseT1 for1min, while detailed workflow step2 uses2min; the selected graph follows the detailed workflow. Main Methods say ethanol precipitation after PAGE, while the detailed recovery specifies ammonium acetate/isopropanol with an ethanol wash; graph uses that detailed branch. Workflow overview says150bp sequencing, while the main actual experiment states HiSeq1500 rapid100base single-end; actual experiment is the readout authority. Supplement step4 labels an8µl assembly, while the displayed2+2+3µl list totals7µl before beads; full volume composition is unassembled. These are source differences, not silently reconciled values.

🟡 Model: private, partial protocol-owned graph. Chemical mixtures, nonproductive species and actual waste are retained to the next physical separation. No exact index/read landing, mixed-rT resolution or complete library sequence is claimed. Software poly(A) masking/alignment is downstream of acquisition, not physical depletion. No public promotion or accepted absence claim.

Open source scope:

- ProtocolExchange1889 linked by supplementary PAGE step6; same-scope original not followed within cap.
- Selected ScriptSeq index members and the actual copied 3′ cDNA end.

The PCR input diagram shows the size-selected first-strand cDNA from
Supplementary Methods steps 5–7. Its 5′ end retains the biotinylated
Bio-EE primer. The copy extent at the opposite end and the selected
ScriptSeq reverse-primer member remain unresolved.


## Bio-EE template and 3′ RNA extension

The cited ePAT original, Figure 1A and its accompanying text, shows
Klenow extending RNA with deoxynucleotides from a separate annealed
DNA template. PAT-seq Figure 1A and original Supplementary Methods
step 1 use this relation with the 5′-biotinylated Bio-EE oligo. The
private diagram checks its 18-base dT tract against an eligible
terminal RNA poly(A) window and derives the new DNA tag as the
complement of the Bio-EE handle. Biotin stays on the separate DNA
template. The drawing shows one selected register and leaves tail
length, extension efficiency and fragment populations open.
[ePAT original](https://pmc.ncbi.nlm.nih.gov/articles/PMC3358650/)

The PAT-seq source keeps its own 37 °C extension and 80 °C heat
steps, limited RNA digestion and subsequent bead capture. The graph
shows heating between extension and digestion and paired selected
material at capture. Exact ScriptSeq indexing geometry, the published
mixed-sugar rT notation and ProtocolExchange 1889 PAGE recovery remain
open. No study reads were sampled.
[PAT-seq original and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC4509939/)


## ScriptSeq indexed primer contribution

🟢 Published Methods and Supplementary Methods Step 7 use Epicentre
ScriptSeq Index PCR reverse primers. The
[Epicentre product guide, Lit. 312, August 2012](https://doczz.net/doc/8023920/protocol-for-scriptseq%E2%84%A2-index-pcr-primers)
gives the common order and a six-base sample index in §3.B. The guide
writes the retained index in the oligo as the reverse complement of the
sequenced index. The study's selected members remain unassigned.

{{scene: chem.scriptseq_index_primer()}}

🟡 The reverse primer’s fixed 3′ suffix is identical in orientation to
the Bio-EE handle incorporated at the first cDNA’s 5′ end. It can bind a
complementary copy of that handle. The first cDNA’s copied 3′ endpoint and
initial universal-primer contact remain open.

## Yeast cDNA gel recovery

The published Supplementary Methods, step 6 (lines 135–151), specify
excision of the 120–300-base yeast cDNA band, recovery of the aqueous
eluate by spin filtration, and precipitation and resuspension before
the step 7 PCR aliquot. The graph now shows those separate handoffs and
preserves the first-strand Bio-EE end across them. The detailed route uses
isopropanol for precipitation and ethanol for the wash. Its optional
Protocol Exchange link could not be opened during this pass.
[Defining paper and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC4509939/)

## Conditional PCR contacts in the yeast library

The 3′ end of the printed PAT-seq universal primer matches the DNA arm
of Splint A. It can bind a first-strand cDNA that extends through that
arm. The fixed 3′ interval of the ScriptSeq reverse primer matches the
incorporated Bio-EE primer and can bind a subsequent complementary copy.
The private schematic shows both contacts on the respective copy classes.
The mixed rT chemistry, actual first-strand endpoint and selected index
remain unresolved.
[Epicentre ScriptSeq Index PCR Primers, §3.B](https://doczz.net/doc/8023920/protocol-for-scriptseq%E2%84%A2-index-pcr-primers)

## Analytical agarose aliquot and library pool

Supplementary Methods Step 7 describes withdrawing 10% of each amplified
library for a high-resolution 2% agarose gel. The gel band intensity guides
pooling of the retained production stock. The schematic shows the analyzed
aliquot, the retained stock and the measurement as distinct materials.
The sequencing facility receives the pool for bead cleanup and quantitation.
[Published article and Supplementary Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4509939/)

## Conditional Read 1 footprint

The universal PCR oligo supplies all but the last four bases of a
standard TruSeq Read 1 footprint. Those four bases match the printed
base letters of the mixed-sugar splint tract. A PCR product that copies
this tract would place the start of Read 1 in the RNA-sense insert,
consistent with the Supplemental Methods' direction from the 3′ UTR
toward the poly(A) tail. The preview leaves the loaded primer and the
chemical identity of rT open.
[Published article and Supplementary Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4509939/)

### Conditional indexed amplicon

Supplemental Methods Step 7 supplies the universal PCR primer and names the ScriptSeq reverse index primer. The original Epicentre Lit. 312 (August 2012), §3.B, supplies the invariant reverse primer sequence around the unassigned six-base index. The preview now computes a single conditional complete duplex by extending the universal primer on a full-copy Splint A strand and then extending the indexed primer on its complementary copy through the Bio-EE interval. The study-selected index, actual first-strand length, and the identity of the printed rT residues remain unresolved.

Published Supplemental Methods Step 6 distinguishes heating and rapid cooling
in formamide from the pulse centrifugation just before loading PAGE. The
private graph retains the released cDNA and magnetic matrix in the same tube
until the spin, then follows the cDNA-containing liquid to the gel.

GEO GSM1293999 and GSM1294000 identify the two wild-type log-phase
yeast libraries and map to SRR1054315 and SRR1054316. NCBI RunInfo
reports single-end HiSeq 1500 sequencing and a mean deposited length
of 101 bases for both. The main Methods describe 100-base acquisition.
The graph retains the reported method and records the archive value
separately. GEO describes clipping the poly(A) and end adapter before
alignment. Exact instrument cycles, selected ScriptSeq index, and loaded
primer contact remain open. No reads were sampled.
[GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53461)
[NCBI run metadata](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX395575%2CSRX395576)

🟢 Supplemental Methods Step 7 specifies that the facility cleans the pooled libraries with a bead reagent to remove primers, then quantifies the cleaned pool. The schematic follows that pool directly to sequencing after the analytical allocation. Bead product identity, quantification method and allocation volume remain open.

### Conditional indexed duplex through pooled recovery

The published Supplemental Methods Step 7, together with the
source-printed universal oligo and the existing ScriptSeq primer
reference, support a conditional product after both primer copies.
The model carries that representative duplex through the production
aliquot, pool cleanup and sequencing handoff. The analytical gel and
quantification aliquots remain separate. The actual ScriptSeq index,
occupied native precursor and mixed-ribose tract chemistry remain open.
[Published article and supplementary protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC4509939/)

### Nucleotide contribution to reverse transcription

Published Supplemental Methods Step 5 includes dNTPs in the preparation added before temperature equilibration, with SuperScript III added on the block. The model tracks that nucleotide contribution from the single premix through reverse transcription. The supplementary figures compare full and censored tail measurements, and the differential-expression workbook reports analyzed peaks. Those sources do not resolve the actual ScriptSeq index member in the inspected sections. [Published supplementary materials](https://pmc.ncbi.nlm.nih.gov/articles/PMC4509939/).

Epicentre Lit. 312 §3.B specifies that the six variable bases in the PCR oligo are the reverse complement of the acquired index. The schematic labels this orientation while retaining the unknown study member. The readable mirror is still inaccessible to the local download route. [Epicentre Lit. 312 mirror](https://doczz.net/doc/8023920/protocol-for-scriptseq%E2%84%A2-index-pcr-primers)

### Conditional index sequencing contact

Epicentre's ScriptSeq Index PCR Primers guide, Lit. 312 §3.C, names the Illumina Multiplexing Index Sequencing Primer as compatible with ScriptSeq indexed libraries. On the selected conditional PAT-seq duplex, the full standard primer pairs next to the six-base index. The displayed index bases, actual primer loading and index acquisition cycles remain open. [Epicentre Lit. 312](https://doczz.net/doc/8023920/protocol-for-scriptseq%E2%84%A2-index-pcr-primers). [Illumina Adapter Sequences v16, pp. 72–73](https://www.aphl.org/programs/global_health/Documents/illumina-adapter-sequences.pdf).

## ScriptSeq indexed primer reference

Epicentre's EPILIT329 Rev. C Appendix 2 independently prints the fixed
indexed reverse-primer arms used in the conditional PCR view. Its
barcode interval is user-defined. The study's barcode assignment and
actual first-strand copying extent remain open.
[Manufacturer protocol, Appendix 2](https://www.seqanswers.com/filedata/fetch?id=304724#page=11)

### Checkpoint 3820 source follow-up

The published library preparation Methods specify a separate 25-bp ladder lane and a full-size image used to guide excision. The graph exposes those two conditions on cDNA band selection. Official GSE53461 metadata show all 13 study runs as single-end HiSeq 1500, each averaging 101 deposited bases per spot. These means leave the acquisition cycle mask open. [Published PAT-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4509939/) [Official RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=GSE53461)

### Checkpoint 3840 source follow-up

The detailed supplemental protocol specifies a Bio-EE preparation with dNTPs and a separate Klenow exo− addition. The graph now identifies the molecular nucleotide source separately from the catalyst and the buffer mixture at the RNA 3′-end extension. The output continues to show the covalently extended RNA and independent Bio-EE template. [Published Supplemental Methods, Step 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4509939/)

### Checkpoint 3860 source follow-up

The detailed supplementary workflow supplies PNK in a single master mix containing ligase buffer with ATP. The graph exposes the ATP contribution as the phosphate donor, with a follow-on heat stop before the bead wash. The recovered selected RNA retains its new 5′ phosphate into the splinted ligation. [Published Supplemental Methods, Step 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC4509939/)

Tail-Tools aligns the clipped insert and extends the alignment through
matching reference A bases. The remaining observed A bases inform the tail
estimate. Reads with an in-phase 3′ anchor can represent a complete tail.
The main paper describes partial tail coverage for other reads in the
100-base experiment.
[Published Data processing and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC4509939/)

## Re-enable check — 2026-12-20

The Protocol Exchange 1889 page linked from Supplementary Methods Step 6 is still
unavailable. The nature.com legacy URL redirects to Research Square (`nprot-1889`),
which in turn redirects to the protocols.io home page, and web search found no migrated
record or DOI. Its relevance cannot be judged without reading it, so the
`page_reagent_delegate` hold stays and the protocol remains disabled. When the page is
recovered, `indexed_pcr_occupancy` can be discharged under the 2026-12-20
standard-vendor rule: draw the standard ScriptSeq index family with the study member
as a placeholder. `splint_rt_identity` can be recorded as a scoped residue-chemistry
uncertainty that leaves the drawn geometry unchanged.
