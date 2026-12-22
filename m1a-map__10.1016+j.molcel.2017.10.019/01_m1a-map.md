# m1A-MAP

Li et al., *Base-Resolution Mapping Reveals Distinct m1A Methylome in Nuclear- and Mitochondrial-Encoded Transcripts*, Molecular Cell (2017), [defining article](https://doi.org/10.1016/j.molcel.2017.10.019).

## Sources inspected

🟢 Associated accepted manuscript PMC5722686, canonical PMC Cloud XML with assigned URL/MD5. It is not established as procedurally identical to the final version of record. Read RNA isolation (Methods144–146), the separate general demethylation assay (172), the actual m1A-MAP section (176–180), distinct targeted validations (184–188), processing/deduplication (264–272), Methods S1 identity (324–334), and Figure1 caption (600–608). The mandatory primer scraper ran; main-library oligos and modifications were checked in Methods180 rather than borrowed from the shRNA or targeted-PCR hits.

The explicitly linked Methods S1 original, `NIHMS915125-supplement-2.pdf`, reached a PMC download gate. Other article supplements are enumerated in the external manifest but not read. Superseded preprint material is excluded. This capped pass reads one chemistry original; its inaccessible companion does not establish absent information. See [retrieval manifest](ref/MANIFEST.md).

## Source preparation and library branches

🟢 The represented route starts at poly(A)+ RNA. The main RNA-isolation section describes TRIzol, DNase treatment, small-RNA depletion and two oligo(dT) selections upstream; that full preparative recipe is outside this graph.

1. 🟢 Fragment the source poly(A)+ RNA using magnesium fragmentation. Keep the fragmented-input preparation separate from anti-m1A-enriched RNA. The cited prior IP original is unreviewed; neither perfect enrichment nor an exact physical partition is predicted.
2. 🟢 Prepare IP-minus-demethylase and IP-plus-AlkB samples. The source expresses an N-terminally truncated ΔN11 AlkB, not an implicitly interchangeable wild-type preparation. Its main-MAP mixture/incubation, EDTA quench, phenol/chloroform extraction and ethanol recovery are represented. Residual m1A, intermediates and nonspecific material remain unquantified. The separate general demethylation assay uses different input/mixture conditions; its heating/program is not silently imposed on the main-MAP route. The separately described Dimroth procedure is outside this graph and is not assigned an A product here. The source does not establish a matched-buffer treatment for every control.
3. 🟢 All three source RNA preparations enter the same locally declared library operations: PNK3′end treatment and heat inactivation; ethanol recovery; 3′linker ligation with truncated KQ RNA ligase2; sequential5′deadenylase and RecJf treatment/inactivation; ethanol recovery; heat RNA with the printed RT primer; TGIRT copying; ExonucleaseI treatment and silane recovery; source cDNA-adapter ligation with RNA ligase1; silane recovery; PCR; and8%TBE-gel recovery.

Digested primers/adapters and other molecular products remain in their reaction mixtures until the specified physical recovery. Complete cleanup purity is not inferred. The cDNA recovery does not acquire an invented RNA-hydrolysis step. Historical buffer/end chemistry, full strand assembly and detailed Methods S1 remain explicit model boundaries.

## Printed library oligos

The following are source strings with the main modifications retained. Canonical sequence parts are imported from `illumina`; local source checks establish their agreement with this article, without importing an eCLIP recipe.

| Reagent | Source ordering string, 5′→3′ |
|---|---|
| RNA3′linker | rAPP-{{= m1amap.RIL19 }}-3SpC3 |
| RT primer | {{= m1amap.RT_PRIMER }} |
| cDNA adaptor | 5Phos-{{= m1amap.cdna_adapter('example').top() }}-3SpC3 |
| Forward PCR | {{= m1amap.PCR_F }} |
| Reverse PCR | {{= illumina.P7 }}XXXXXX{{= m1amap.PCR_R_TAIL }} |

🟢 The source identifies XXXXXX as the sample index. Its ten random cDNA-adapter bases are used for duplicate handling in Methods272, supporting a structured UMI role. They are not native RNA sequence. C3 is a spacer, not an additional cytidine. The model represents the unassigned sample-index pool as N6 while preserving the source's X notation above.

🟡 Scene pairing derives the printed RT binding subrelation, retaining its nonpairing5′A. That does not establish the full RNA/linker substrate geometry. The printed PCR reverse suffix is shorter than the canonical sequencing-primer string; the model uses the printed PCR sequence, without treating a primer-length difference as a publication error or silently extending it.

## Chemical product versus readout

🟢 The source detects a change in mismatch rates between demethylase preparations. RT does not erase an RNA modification simply because its DNA copy mismatches. The local selected-outcome class therefore retains the RNA class separately from a reference-oriented reported base and its complementary physical cDNA base. Arrest yields no incorporated nucleotide at that site. Caller-selected events are not mutation-rate or complete-copy predictions; unmodified controls are not forced to copy perfectly.

🟢 The associated manuscript reports HiSeqX10 paired-end {{= m1amap.READ_LENGTH }}. Methods268–272 assign the first10bases of Read2 to the random barcode and remove that prefix computationally. Exact physical run-primer landing and index acquisition remain unassembled. Computational trimming, mismatch calling and duplicate collapsing do not discard physical RNA/DNA during preparation. The model makes no genomic-site, modification-stoichiometry or detection-specificity conclusion.

## Lineage and remaining sources

The source explicitly adapts eCLIP library construction with local modifications (Methods180). This permits a scoped methodological link, not inheritance of eCLIP's full recipe, RT enzyme or product geometry. m6A-SAC later cites this method for a library subroute; the detection chemistry is different.

Pending: final-VOR applicability; Methods S1 and remaining actual supplements; the directly cited prior IP/eCLIP originals and the remainder of this article's AlkB preparation; precise RNA/linker/cDNA/PCR/run geometry; and an independent original/linked-material pass. No missing-information claim is accepted.

## Bounded DNA-product typing and supply corrections

The same closed associated manuscript supports typing each actual 8% TBE-gel
DNA product as a library, rather than generic molecular material. Curator-written
common and per-library target inventories now cover those source-known terminal
products; they are not collected from graph nodes or builder helper calls.
The normal gate now fails only the original `detailed_source_and_geometry` item.
That item remains uncovered and unchanged: neither correct material typing nor
known oligo inventory establishes Methods S1, the prior IP original or full
RNA/cDNA/PCR/read geometry. No public completion marker or promotion was added.

Actual main-MAP AlkB cofactors and source RT nucleotide, DTT, inhibitor and
buffer contributions are physical inputs. PCR functional enzyme/nucleotide/
buffer classes are declared from actual aggregate supplies without inventing
stock packaging, a prepared commercial premix, precise enzyme identity or
program from unread Methods S1. RNA modifications remain distinct from selected
complementary DNA outcomes. No separate validation or eCLIP recipe is imported.

Fifteen focused checks and the private build pass. The existing actual Methods
S1 download-gate record remains a source boundary; it was not retried, called
irrelevant or converted into a confirmed absence claim. The matched source
preparations and full source item continue to prevent publication.

## First-strand adapter and PCR assembly (2026-12-03)

The preview now tracks the RT primer at the 5′ end of the first-strand cDNA and ligates the 5′-phosphorylated adapter to the cDNA 3′ hydroxyl. The initial PCR reverse primer binds 21 of the 22 fixed adapter bases, starting at core position 2. Its extension copies the remaining first adapter base, the ten-base UMI, the insert and the RT-primer handle. The forward primer then binds the new copy of the RT-primer handle. The representative duplex carries both the UMI and the unassigned six-base index. The C3 block is terminal chemistry on the original donor and contributes no copied base. [Defining manuscript, STAR Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5722686/).

The directly cited eCLIP original confirms the general RNA-end repair, RNA adapter, reverse transcription, cDNA 3′ adapter and silane-cleanup architecture. Its AffinityScript, ExoSAP-IT, qPCR and acquisition settings remain specific to eCLIP. The source-qualified m1A-MAP graph follows its own printed oligos and TGIRT procedure. [eCLIP original, eCLIP-seq library preparation](https://pmc.ncbi.nlm.nih.gov/articles/PMC4887338/).

The defining Methods S1 is still unverified. A renewed PMC request returned HTML and the attempted Elsevier CDN PDF returned HTTP 404. The directly cited 2016 m1A-ID-seq immunoprecipitation method also remains open. Actual PCR conditions, exact index members, physical sequencing-primer geometry and final-version comparison remain outside the scope of this repair. The published manuscript identifies GSE102040; no raw reads were sampled before resolving those procedural sources.

## Paired reads on the selected PCR duplex

The defining manuscript reports HiSeq X Ten paired-end 150 bp and
places the ten-base barcode at the beginning of Read 2. On the computed
duplex, the reference Read 2 primer matches across the PCR reverse
suffix and one additional base derived from the cDNA adapter. The
calculated Read 2 starts with the ten-base barcode. The reference
Read 1 primer matches the opposite end. The study used only Read 2 for
m1A-MAP analysis and extracted its ten-base barcode before alignment. The loaded run primers,
sample index and exact index acquisition remain open.
[Defining manuscript STAR Methods and read preprocessing](https://pmc.ncbi.nlm.nih.gov/articles/PMC5722686/)

The main Library Construction Methods purify all three amplified
libraries on an 8% TBE gel before HiSeq X Ten acquisition. Each branch
now retains its own duplex through selection and DNA recovery. Native
cut limits and extraction conditions remain unassigned.

### Checkpoint 4300 source follow-up

The associated manuscript m1A-MAP Methods explicitly heat-inactivate PNK before ethanol recovery. All three preview branches now show the separate inactivation while carrying forward the dephosphorylated RNA view. The 2016 m1A-ID-seq supplement was consulted for the cited IP context. It describes the enrichment control and points to Online Methods, which remain inaccessible for the operative study conditions.


### Checkpoint 13380

The source reports 150-base paired acquisition. The archive describes its files as single-end and populates only the second 150-base field. This is consistent with the analysis using Read 2. The preview places that distinction next to the ten-base barcode extraction and keeps the separate IP libraries folded. The PMC Methods S1 attachment and the cited Li et al. IP Methods remain inaccessible through the tested links. [Study archive](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA396456) · [Methods S1](https://pmc.ncbi.nlm.nih.gov/articles/instance/5722686/bin/NIHMS915125-supplement-2.pdf) · [Cited IP paper](https://doi.org/10.1038/nchembio.2040)

## The input library and its verified archive scope

The readout follows the RNA-linker-bearing input. When reverse
transcription reads through a modified base, the first-strand DNA
can contain a mismatch. The barcode enters this selected cDNA during
3′ adapter ligation. The forward and reverse PCR primers preserve the
molecular barcode as the duplex gains the sample-index region. Read 2
supplies the ten-base barcode followed by cDNA. The study omits Read 1
from its mismatch analysis.

The associated manuscript, STAR Methods line 180, names HiSeq X Ten
and 150-base paired-end sequencing. The SRA experiment records for
input replicates 1 and 2 and IP replicate 1 (GSM2722294–GSM2722296)
list HiSeq 2500 and SINGLE. Each has two read slots in the statistics.
Slot 0 is empty and slot 1 contains one 150-base read for every spot.
That agrees with the deposited Read 2 scope while leaving the
instrument discrepancy unresolved. Exact read statistics for the
other three libraries remain unverified. No reads were sampled.

[Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC5722686/) ·
[Study GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE102040) ·
[Input replicate 1](https://www.ncbi.nlm.nih.gov/sra/SRR5882577) ·
[Input replicate 2](https://www.ncbi.nlm.nih.gov/sra/SRR5882578) ·
[IP replicate 1](https://www.ncbi.nlm.nih.gov/sra/SRR5882579)

## Archive and readout scope

The associated Methods report paired-end HiSeq X Ten acquisition.
The selected input and untreated IP examples instead use HiSeq 2500
in their experiment records and each preserves one populated
150-base read field. The model scopes the archive instrument to
those examples. The readout shows the source's Read 2 barcode
extraction before the connected RNA-adapter, TGIRT, cDNA-adapter
and indexed library route.

The recovered attachment labelled Methods S1 and the publisher
mmc1 PDF both contain Supplementary Figures S1–S6. Neither carries
the detailed m1A-MAP procedure. The original methods and directly
cited 2016 IP preparation remain open.

## Methods S1 recovered and reviewed (2026-12-20)

The detailed protocol is `NIHMS915125-supplement-1.pdf`, titled “m1A-MAP
protocol”, from the BioStudies mirror of PMC5722686
([original](https://ftp.ebi.ac.uk/pub/databases/biostudies/S-EPMC/686/S-EPMC5722686/Files/NIHMS915125-supplement-1.pdf)).
PMC labels supplement-2 as Methods S1, but supplement-2 holds Figures S1–S6;
the protocol text is supplement-1. Earlier passes checked only supplement-2.

What it confirms or adds 🟢:

- Oligos are verbatim identical to the associated Methods: 3′ RNA linker
  `5’rAPP-AGATCGGAAGAGCGTCGTG-3SpC3`, RT primer `ACACGACGCTCTTCCGATCT`,
  5′ adaptor `5PhosNNNNNNNNNNAGATCGGAAGAGCACACGTCTG-3SpC3`.
- Section 1, IP: 40 µg poly(A) RNA fragmented 5 min at 94 °C, stopped and
  ethanol-precipitated; 5 µl kept as input; IP with 5 µg anti-m1A in IPP
  buffer overnight, Protein A/G UltraLink resin, IPP/low-salt/high-salt/TEN
  washes, two elutions with 3 mg/ml N1-methyladenosine, phenol–chloroform.
  10 µl of the 30 µl IP RNA is the (−) demethylase sample; 20 µl is treated.
- Section 2, demethylation: 0.4 pmol AlkB, final concentrations as in the
  Methods. The mix table's components sum to 20 µl but its printed total
  is 40 µl (declared discrepancy; see below).
- Section 3: PNK, linker ligation, deadenylase/RecJf, TGIRT RT and ExoI,
  N10 adaptor ligation with T4 RNA ligase 1, as already modelled. PCR uses
  NEB High-Fidelity 2X PCR Master Mix with the NEB Universal primer and an
  NEB Index primer, 12–15 cycles; 1.8× XP beads; 8% TBE gel, 160–300 bp
  band, TE elution, ethanol precipitation; HiSeq X10 PE150.

The cited Li et al. 2016 IP description (doi:10.1038/nchembio.2040) is not in
PMC and its Online Methods were not served on the checked route. Methods S1
section 1 spells out the IP actually used for m1A-MAP, so the model takes the
IP from Methods S1 and the 2016 text adds no step to this route.

The NEB Universal and Index primers are standard vendor chemistry (user
decision 2026-12-20); their sequences match the primers printed in the
associated Methods. The source item `detailed_source_and_geometry` is now
covered.

Published discrepancies shown on the page and declared in the graph:

- Demethylation mix volume: Methods S1 §2b components sum to 20 µl, printed
  total 40 µl; the associated Methods say a 20 µl mixture. Final
  concentrations fit 20 µl mix + 20 µl RNA.
- Instrument: Methods and Methods S1 say HiSeq X Ten PE150; SRA
  SRX3048914–SRX3048916 list HiSeq 2500 with one deposited 150-base mate.
