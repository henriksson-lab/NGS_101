# Pseudo-seq

**Defining source:** Carlile *et al.*, *Nature* (2014), doi:10.1038/nature13802.
The [publisher version of record](https://link.springer.com/content/pdf/10.1038/nature13802.pdf)
was recovered under download request 195. Its Methods, “Pseudo-seq library
preparation” (PDF p. 5), confirm the library steps and all four modified or
indexed oligo orders checked in the author manuscript (PMC4224642).
Nature supplementary information (`MOESM55_ESM.pdf`, table legends) and
source-data workbooks were inventoried.

The current diagram uses a treated yeast total-RNA preparation, matched to GSM1403087
in the authors’ GSE58200 series. The reported AMV reverse transcription, 0.2 M CMC and
short-cDNA selection identify the illustrated branch. The separate mock comparison
and other yeast and HeLa variants retain their own source conditions.

**2026-10-17 bounded pass** (round breadth-first-15), JATS text lines:
Methods “Pseudo-seq Library Preparation” 56 (RNA isolation, polyA selection,
Zn fragmentation), 58 (CMC/reversal/mock), 60 (CIP/PNK, PAGE fractions,
adapter ligation), 62 (AMV-RT, RT primer, cDNA gel), 64 (CircLigase, Phusion
PCR primers, HiSeq 2000); Results 24/26 and Extended Data Fig. 2 legend
(alternative SuperScript III, fragment sizes, CMC dose); data deposition line 234
(GEO GSE58200). Read length and acquired cycles were not found in these passages.

## Evidence used

- 🟢 Yeast RNA was fragmented in 10 mM ZnCl2 at 94°C (5 min total RNA, 55 s
  polyA+ RNA); HeLa RNA in 10 mM Zn acetate at 60°C for 10 min. Fragmentation
  precedes CMC treatment, which is applied to RNA fragments.
- 🟢 CMC derivatization followed by alkaline reversal leaves Ψ–CMC and a parallel mock
  treatment supplies the background control. The selected RNA is denatured in EDTA
  before CMC incubation.
- 🟢 Methods publish CIP/PNK dephosphorylation, 80–100/100–120/120–140-nt
  urea-PAGE fractions, T4 RNA ligase (M0204) ligation in ATP-free buffer
  (22°C, 2.5 h), AMV-RT at 42°C, gel size selection of truncated cDNAs, the modified 3′ adapter,
  RT primer, CircLigase step, both PCR primers and HiSeq 2000 endpoint.
- 🟢 Selected cDNAs terminate at the RT block one nucleotide 3′ of pseudouridine.
- 🟢 The published RNA and cDNA gel fractions are eluted before precipitation.
  The recovered PCR products are also precipitated after gel purification and
  then supplied to the HiSeq 2000. The final precipitation solvent is unspecified.

## Published library oligos

The version-of-record “Pseudo-seq library preparation” Methods and the
open author manuscript print these oligos. Modifications and the unknown six-base
sample index are retained as written.

| Role | 5′→3′ ordered oligo | Evidence |
|---|---|---|
| 3′ RNA adapter | `/5Phos/TGGAATTCTCGGGTGCCAAGG/3ddC/` | 🟢 Methods; described there as pre-adenylated, although the printed IDT string says `/5Phos/` |
| RT primer | `/5Phos/GATCGTCGGACTGTAGAACTCTGAACCTGTCGGTGGTCGCCGTATCATT/iSp18/CACTCA/iSp18/GCCTTGGCACCCGAGAATTCCA` | 🟢 Methods |
| PCR forward | `AATGATACGGCGACCACCGA` | 🟢 Methods |
| PCR reverse | `CAAGCAGAAGACGGCATACGAGATXXXXXXGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA` | 🟢 Methods; `X` is a variable sample index |

**Adapter order and working state.** The 2014 Methods print a 5′-phosphorylated
adapter order and describe preadenylated adapter in ligation. The same laboratory’s
2015 protocol prints the identical order in §6.2 and separates adapter adenylation
from the ATP-free ligation in §§3.5 and 6.3.3. This supports a 5′-phosphorylated ordered
oligo and preadenylated working donor as distinct states. The exact historical route
to the working donor remains open. [Carlile et al. author protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC7945874/).

🟡 The paper reports Illumina HiSeq 2000 sequencing. The sequence-derived
read entry and physical library boundaries are described below.

## Construct logic

Pseudo-seq reads a reaction endpoint rather than the modified base itself. The informative
coordinate is the end of a truncated cDNA, and enrichment over the −CMC control distinguishes
the chemical signal from ordinary RT stops.

## Open questions

- The exact loaded sequencing primer, sample index and acquisition settings remain open.
- Extended Data Fig. 2 compares other RNA fragment-size selections separately.
  The exact RNA gel fraction for GSM1403087 remains unassigned.

## Local validation migration (2026-10-18, historical)

Re-read published author manuscript PMC4224642 Methods lines 54–64; ran the source
scraper and checked all four modified primer/adapter strings directly. The graph
separates Zn fragmentation, CMC derivatization, alkaline reversal, CIP/PNK repair,
RNA PAGE selection, reported ligation, AMV-RT, truncated-cDNA selection, CircLigase,
Phusion PCR and final gel purification/precipitation. The mock-treated preparation
remains the source comparison; it is not converted into CMC-modified RNA.

The adapter includes the terminal dideoxyC nucleotide. The RT primer preserves both
non-nucleotide `/iSp18/` spacers; its 22-base 3′ region is paired by computation with
the full printed adapter, including that ddC nucleotide. Exact PCR primers and the
six-base sample-index window are explicit inputs. The published phosphate versus
adenylate discrepancy remains visible and its reacted donor state unresolved.

The spacer-containing circle and exact PCR path remain unassembled. PCR uses that
actual circle boundary rather than the expected library as its geometry template.
Read type/cycle counts/sequence-primer landing remain unassigned. These source and
geometry boundaries remain open; no publication-wide absence conclusion is made.

## Ligation and closure landmarks

The defining Methods, “Pseudo-seq library preparation” (PDF p. 5), identify
both single-strand ends for the RNA adapter join.
The order and preadenylated working state are shown with their sources.

The 22-base RT primer landing includes the terminal ddC of the ligated
adapter. The RT primer’s 5′ phosphate and the extended cDNA’s 3′ hydroxyl
supply the CircLigase junction. The circle retains both printed iSp18 spacers
and the variable stop-defined extension.

## Finished PCR library and sequencing entry

The 20-base forward PCR primer pairs to the end of the RT primer’s 5′ DNA block.
In the inferred copy, it extends away from the adjacent iSp18 and through the
closure into the cDNA and the RT binding arm. The published indexed primer has
a 21-base footprint on that daughter. Copying back from this footprint yields
the finished duplex with the original forward-side end, the indexed reverse
side and P7. The published forward order and four copied RT-head bases define
its left boundary. The model does not add a full canonical P5 sequence.

The first copy carries a compatible Small RNA RA5 site immediately before the
stop-defined cDNA. This inferred Read 1 footprint agrees with the author
protocol’s description of read 5′ ends as the cDNA 3′ ends. The six-base sample
index is part of the reverse PCR oligo. The matched yeast deposit SRR1327188 is
single-end. The deposited totals are 6,845,213 reads and 280,653,733 bases, giving
an average of 41 bases per read. The instrument cycle count, loaded sequencing
oligo and index assignment remain open. The GEO record lists adapter trimming in
its processing description. No FASTQ sequences were sampled.
[Reported yeast sample GSM1403087](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1403087)
· [ENA run SRR1327188](https://www.ebi.ac.uk/ena/browser/view/SRR1327188)
· [Author protocol, §§3.7–4 and 6.2](https://pmc.ncbi.nlm.nih.gov/articles/PMC7945874/).

The CMC predecessor (Bakin and Ofengand 1993, ref. 20) was recovered and read on
2026-12-20; see the section below. The Collart and Oliviero extraction protocol is a follow-up source for
work upstream of the selected isolated-total-RNA input. It was not used to
assign steps in the displayed route.

## (2026-12-20) recovered source: Bakin and Ofengand 1993 CMC method

Read: Bakin & Ofengand, *Biochemistry* 32, 9754–9762 (1993), doi:10.1021/bi00088a030,
ACS version of record (`bi00088a030.pdf`). Sections: abstract, Materials and Methods
"Reaction with CMC" and reagents, Results "The Concept behind the Method", the pH and
time optimisation and Fig. 3 legend. The Pseudo-seq Methods cite it as ref. 20 for the
CMC treatment ("CMC treatment of RNA fragments was as follows²⁰").

🟢 What the original method specifies:

- Derivatization: dried RNA (8 µg) in 30 µl of "0.17 M CMC in 50 mM Bicine, pH 8.3,
  4 mM EDTA, and 7 M urea at 37 °C for 20 min". The reaction is stopped with
  0.3 M NaOAc/0.1 mM EDTA pH 5.6 and ethanol, then the RNA is reprecipitated.
- Reversal: the pellet in 40 µl of "50 mM Na2CO3 buffer, pH 10.4" at 37 °C "for 2 and
  4 h". The paper chose pH 10.4 because pH 10.6 slightly increased degradation of
  control RNA, and judged 4 h at pH 10.4 sufficient to remove unwanted CMC.
- Rationale: CMC reacts with U-like and G-like residues. The U and G adducts are
  alkali-labile, while N3-CMC-Ψ needs 7 M NH4OH at 100 °C for 8 min to cleave.
  The retained adduct blocks reverse transcription, so "bands should appear one base
  downstream from Ψ sites, and possibly at the site itself".

🟢 What Pseudo-seq inherits, and its local changes (Carlile 2014 Methods, PMC4224642
JATS line 58 and Springer PDF p. 5):

| Step | Bakin and Ofengand 1993 | Pseudo-seq 2014 (used by the model) |
|---|---|---|
| Pre-treatment | dried RNA, no denaturation stated | 5 mM EDTA, 80 °C 2 min, then ice |
| CMC buffer | 50 mM Bicine pH 8.3, 4 mM EDTA, 7 M urea | BEU: 7 M urea, 4 mM EDTA, 50 mM bicine pH 8.5 |
| CMC concentration | 0.17 M | 0.2 or 0.4 M final, from 0.5 M stock (4× RNA volume) |
| Derivatization | 37 °C, 20 min | 40 °C, 30 min |
| Reversal | 50 mM Na2CO3 pH 10.4, 37 °C, 2 and 4 h | 50 mM sodium carbonate pH 10.4, 2 mM EDTA, 50 °C, 2 h |
| Control | parallel −CMC samples | mock in BEU without CMC |

🟡 Pseudo-seq keeps the two-step logic, the Bicine–EDTA–urea derivatization buffer and
the pH 10.4 carbonate reversal. It also reads the stop 1 nt 3′ of Ψ, as in the original.
Temperature, time, CMC dose, buffer pH and the added EDTA are the study's own values. The
model already uses those 2014 values (0.2 M CMC branch), so no chemistry changed. The
papers name CMC differently ("N-cyclohexyl-N′-β-(4-methylmorpholinium)ethylcarbodiimide
p-tosylate" against "N-cyclohexyl-N′-(2-morpholinoethyl)carbodiimide
metho-p-toluenesulfonate"). Both are names for the same reagent, so this is not a
discrepancy. The 1993 paper reads stops by primer extension on gels; it supplies no
library oligos.

Still open: the second independent reading of this predecessor, and the earlier
open items in this note (sequencing cycle count, loaded sequencing oligo, index
assignment).
