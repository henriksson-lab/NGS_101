# m7G-seq: Zhang et al. 2019

Defining article: [Transcriptome-wide Mapping of Internal N7-methylguanosine Methylome in Mammalian Messenger RNA](https://doi.org/10.1016/j.molcel.2019.03.036).

🟢 Read the actual associated author manuscript PMC6588483.1/NIHMS1526211, main211–215, Fig3B/main97 and the referenced proteinase recipe207. One original. This capped pass does not establish equivalence to the complete final published article. The mandatory primer scraper returned four candidates in that original. Cited MethodS1 (supplement1 PDF) is currently PMC-gated; other listed supplements were not read. No confirmed absence claim or full source audit.

The source-positive boundary is chemical reduction of internal m7G, hydrazide-biotin capture of abasic RNA, streptavidin enrichment and HIV reverse transcription. m7G-MeRIP, model-probe assays and the later m7G-MaP method are separate scopes. The private model selects the enriched mRNA branch. Source input and before-pulldown companion libraries remain unassembled here, rather than being silently folded into that branch.

## Source orderings and local ends

🟢 RNA 3′ linker: `5′rApp-AGATCGGAAGAGCGTCGTG-3SpC3`.

🟢 RT primer: `5′-ACACGACGCTCTTCCGATCT-3′`.

🟢 cDNA 3′ linker: `5′Phos-NNNNNNNNNNAGATCGGAAGAGCACACGTCTG-3SpC3`.

The source's spacer C3 is a terminal chemical block, not an extra cytidine. Canonical Illumina fixed bodies are imported and the whole source orderings are checked locally. The cDNA linker's ten random bases are retained as a placeholder. The inspected Methods give literal N10 degeneracy without an assigned purpose or read-cycle mapping here; no molecule-UMI meaning is imposed. Local Scenes show the source-known 5′ rApp or phosphate donor against RNA/cDNA 3′OH; the full sealed junctions and products remain unassembled.

## Selected preparation

🟢 Starting with4–6µg human mRNA after two poly(A) enrichments, fragment to50–100nt withAM8740. Decap with TobaccoDecappingPlus2, concentrate, perform PNK3′ dephosphorylation37°C1h and rSAP5′/3′ dephosphorylation37°C1.5h. The graph preserves a20µl RNA aliquot and untransferred material from the preceding50µl preparation. It does not import the separate MeRIP5′ phosphorylation step.

🟢 Add1.6µl100µM preadenylated RNA linker,70°C2min/ice, then ligate in50µl with truncatedKQ Rnl2, PEG and buffer25°C2h/16°C8h or longer. Dilute97µl, add3µl5′Deadenylase30°C1h then1.5µlRecJf37°C1h; column recover RNA. Retained primers/adapters are same-tube components, not repeat stock additions.

🟢 Reduce with freshly prepared1MNaBH4 used as a5× stock25°C45–60min; quench/recover with7volumes column binding buffer. Add5µl1MMESpH4.5 and10µl50mMhydrazide-biotin inDMSO to35µl RNA,55°C1h. Reduction and labelling are explicitly incomplete; the model does not turn observed mutation frequencies into stoichiometric conversion. Hydrazide-biotin is a molecular contribution, not just a condition.

🟢 Column recover; bind20µl streptavidinC1 resin4°C20min, wash five times, proteinaseK55°C30min and save the source flow-through/RNA column recovery. The referenced MeRIP paragraph includes another digestion, but this selected paragraph specifies one30min digestion: no extra second treatment is imported.

🟢 Anneal1µl2µM RT primer65°C2min/ice. Add HIVRT,2µl10mM dNTP mix, AMV buffer and RNaseOUT37°C1h/75°C5min; oligo column recover. dNTP is a molecular structural substrate, separate from enzyme/conditions, without guessing whether the concentration label is per nucleotide or total.

🟢 Denature with1µl50µM cDNA linker75°C2min; add Rnl1, ATP, PEG and buffer25°C12h. Amplify with the NEBNext universal and indexed primers (94 °C 30 s; 12–15 cycles of 94 °C 10 s, 62 °C 30 s, 70 °C 30 s; 70 °C 5 min) and sequence NextSeq 500 single-end 80 bp. 🟡 Primer orders are drawn from the standard NEB E7335 reference; the index member and full read landing remain open.

## Remaining scope

Published Method S1 (mmc3) has since been read in full (2026-12-20 pass, below). Complete junction sequence at the RT stop, read masks and quantitative recovery remain open. The graph does not establish reaction yield.

## Source-scope review (2026-12-20)

Method S1 was read end to end (§§1–6) and compared with the article Methods (accepted manuscript PMC6588483, lines 203–219). Method S1 itself gives the fragmentation, decapping, PNK, rSAP, both ligations, deadenylation/RecJf, NaBH4 reduction, hydrazide-biotin labelling, streptavidin pulldown, RT and PCR reactions; its remaining manufacturer references (AM8740 fragmentation reagent, Dynabeads B&W washes) are standard handling without molecular consequence. The NEBNext Multiplex Oligos for Illumina are standard vendor chemistry. Under the 2026-12-20 rule, the universal and index primer orders are drawn as inferred from the NEB E7335 reference without an exact pack revision; the index member stays a placeholder. One published difference was found: Method S1 §5 uses 12 µL 50% PEG8000 in the cDNA linker ligation, while the article Methods (JATS line 215) give 10 µL. The model follows Method S1; the discrepancy is declared on the page and in the central register. The final typeset article was not compared separately from the accepted manuscript.

## RT primer alignment

The associated manuscript's m7G-seq Methods give the 19-base RNA adapter
body and the 20-base RT primer. The last 19 primer bases pair with the
adapter. The primer's first base remains as a 5′ extension in the local
duplex, and the adapter retains its 3′ C3 block. The genomic RNA sequence
and final PCR primer placement remain open. The PCR graph uses the
representative single-stranded cDNA ligation product, including the
RT primer-derived region, unresolved copied tract, and C3-blocked
DNA linker, as its input. The comparison with published Method S1 is below.

The NEB E7335 family manual gives a candidate indexed-primer contact. Its
printed Index 2 primer ends in a 22-base tract complementary to the published
cDNA-linker body. This establishes sequence compatibility for that tract. The
study's NEB kit revision and actual index choice remain open. The selected graph records the study's reported 80-base single-end
acquisition with the within-read feature layout unresolved.
[NEB E7335 manual, p. 5](https://www.neb.com/-/media/nebus/files/manuals/manuale7335.pdf#page=5).


## Conditional universal PCR contact

The NEB E7335 oligo table (printed p. 5) also gives the universal primer.
Its terminal segment has the same orientation as the RT primer already
incorporated at the original cDNA 5′ end. If the indexed primer extends
from the 3′ linker through the RT-primer-derived part, the resulting
complement can accept the universal primer. These views use the vendor
reference primers. The study's selected kit revision, index, exact
extension endpoint and final amplicon remain unresolved.

```
{{scene: chem.candidate_indexed_contact(chem.protocol_graph().materials["dna_ligate_product"].state)}}
```

```
{{scene: chem.candidate_universal_contact(chem.candidate_indexed_contact(chem.protocol_graph().materials["dna_ligate_product"].state))}}
```

## HeLa mRNA pulldown readout

The associated Methods report 80-base single-end NextSeq 500 reads. The
matching mRNA pulldown records GSM3447830 and GSM3447831 correspond to
SRR8113928 and SRR8113929. Their SRA run records report one populated
read per spot, with mean lengths of 51.60 and 52.74 bases and standard
deviations of 14.91 and 15.40 bases, respectively. The cycle program,
processing that led to the shorter deposited spans,
and purpose and sequenced footprint of the N10 tract remain open. The
readout compares cDNA misincorporation at guanosines with input and
unenriched controls.
No reads were sampled.

[SRA replicate 1](https://www.ncbi.nlm.nih.gov/sra/SRR8113928) · [SRA replicate 2](https://www.ncbi.nlm.nih.gov/sra/SRR8113929)

[Reported run lengths](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX4940294%2CSRX4940295)


## Published Method S1 and the selected HeLa library

The published Method S1 gives the full sequence of steps and a separate 2 µL allocation for the input and before-pulldown controls. The selected HeLa pulldown follows the remaining material. Supplementary Table S4 confirms the three library oligos, including the 10-base variable tract at the start of the cDNA linker. Its purpose and actual acquisition register remain unassigned. Method S1 gives 12 µL of 50% PEG8000 for cDNA adapter ligation. The associated manuscript gives 10 µL. The graph follows the published protocol for this input. The original specifies the NEBNext Multiplex Oligos family and 80-base single-end NextSeq acquisition. Exact primer pack, index member, occupied sites and instrument cycle mask remain open.

[Published Method S1](https://ars.els-cdn.com/content/image/1-s2.0-S1097276519302655-mmc3.pdf) · [Published Tables S1 and S4](https://ars.els-cdn.com/content/image/1-s2.0-S1097276519302655-mmc1.pdf) · [Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC6588483/)


## Readout of the enriched human mRNA preparation

Published Method S1 §6 reports single-end 80-base NextSeq 500
acquisition. On the enriched HeLa mRNA route, the single cDNA read
can report substitutions at reference G positions after reverse
transcription encounters an abasic site. RNA input and the RNA
reserved before pulldown enter separate control libraries. The
printed cDNA adapter bears N10 at its ligated end. Neither the
published table nor the local landing model establishes a molecular
identifier role or places that interval in Read 1. The deposited
mean spans are reported independently of the Method S1 setting.
[Defining article and supplements](https://doi.org/10.1016/j.molcel.2019.03.036)
[GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112276)
