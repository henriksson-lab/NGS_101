# eTIP-seq — source-qualified partial preparation

[Topoisomerase IIβ targets DNA crossovers formed between distant homologous sites to induce chromatin opening](https://doi.org/10.1038/s41598-020-75004-w), Miyaji et al., Scientific Reports 10, 18550 (29 October 2020).

Two published originals inspected: PMC7596052 main Introduction/Results preparation context, Methods164–176 and computational filtering188–190; actual main Fig3 PDFp5 and modified adaptor orders PDFp11; published Supplementary Information MOESM6 notes on methodology p1 and actual FigS1/caption p2. The whole external bundle was scanned with the mandatory primer scraper. This is a private partial preparation, not a complete molecular, source or absence audit. Third-original budget remains unused.

🟢 Etoposide traps an enzymatic intermediate of topoIIβ at DNA G-segments. T-segments can remain associated noncovalently. This is not formaldehyde ChIP and does not inherit CC-seq silica/TDP2 chemistry. The study uses two complementary routes, eTIPa and eTIPb, within one method. Distinct independently prepared route inputs are not created by pretending one IP stock was experimentally split between a and b.

🟢 Selected starting material is prepared day2 cerebellar granule neuron culture in100mm dishes. Treat with0.5mM etoposide15min, lyse with1%sarkosyl/pass23G needle, addCsCl to0.5M, microprobe-sonicate, dilute with3volumes TEST100 (Tris7.5/EDTA/100mMNaCl/Triton/protease inhibitors). Source supernatant is captured overnight4°C with anti-topoIIβ3B6 on ProteinG magnetic beads, then washed3×TEST200. Upstream animal/culture procedures remain outside the graph. Exact stock volumes, occupancy, fragmentation yield and nonselected material are unassigned.

🟢 eTIPa treats the washed preparation with TEST500 at4°C: the P2 eluate separates physically from bead-associated P1. Both are independently digested with RNaseA/proteinaseK, extracted with phenol/chloroform and precipitated with ethanol plus molecular carrier glycogen, then Covaris-sheared to~200bp. FigS1p2 reports485ng DNA for each fraction's sequencing preparation; amount supplied to a kit reaction and any intermediate dilution/stock remainder are not specified. The model represents individual steps from the period TruSeq DNA LT guide at revision-family scope. TenPCRcycles, BioAnalyzerQC and HiSeq2000PE100 are explicit. P1/P2 libraries remain separate; the graph does not invent an experimental pool.

P1 is mostly covalently retained G-segment DNA, not a pure species. The source states resealed G-segments can be recovered in P2 along with T-segments; P2 is not synonymous with pure transferred-segment DNA. Source sonication was deliberately limited to preserve noncovalent association. Inter-complex chimeras and incomplete retention remain possible.

🟢 Selected eTIPb bypasses TEST500 fractionation. On the washed IP beads, T4DNApolymerase blunts sheared ends and a source NEBNext module with Klenow performs3′dA-tailing. Whole packaging/doses not stated by these names are not invented. Ligate the source adaptor at1.5µM with12,000U T4DNA ligase/5%PEG8000/protease inhibitors/NEB buffer for6h22°C, then phosphorylate adaptor5′ends with T4PNK. A second, fresh T4DNA-ligase reaction joins adaptors overnight16°C with rotation. Stop on ice with10mMEDTA. The source does not supply a complete end-occupancy or sealed-molecule map. The PNK output includes a separate inventory view of the same copresent adaptor joining ends for the second ligation; this is bookkeeping within one reaction, not a fresh adaptor dose or physical separation.

Whole written adaptor orders, main174/actualPDFp11:

- Top: `5′-GTTGGATCCGATA[Bio-dT]CGC-3′`.
- Bottom: `5′-GGCCGCGATATCGGATCCAACT-3′`.

🟢 `[Bio-dT]` is one physical thymidine nucleotide carrying biotin, not a linker replacing the base. The top backbone has17nt; the bottom has22nt. 🟡 Computation from the literal orders gives a17bp core, a bottom3′T compatible with source DNA3′A, and a bottom5′GGCC overhang; GGCC is self-reverse-complementary for the second joining step. The local Scene checks pairing. The prepared adaptor duplex and its actual ligation allocation/untransferred stock retain the same known whole orders, local geometry and internal Bio-dT metadata; an aliquot does not erase known reagent identity. Source Fig3p5 distinguishes5′P/5′OH marks schematically; the local free-ordering view does not assign undisclosed ordered terminal modifications from an anonymous mark. PNK's intended phosphorylated end class is retained without claiming every end reacted. Full attached/chimeric molecules, nicks, occupancies and whole adapter-repair chemistry remain unassembled.

🟢 After second ligation, recover bead-bound DNA using the stated eTIPa RNaseA/PK/phenol-chloroform/glycogen-ethanol procedure. T4DNApolymerase with dATP/dTTP removes biotinylated nucleotides from terminal adaptors as the source describes. This is not general cleavage of a biotin linker or global removal of every biotin; exact processed sequences/byproducts remain unassembled. Covaris re-fragmentation to~200bp precedes C1streptavidin capture and3×Tween wash. Internal adaptor-associated biotin supports the intended enrichment; other retained/unreacted classes remain unresolved.

🟢 Bead-bound fragments are end-repaired, dA-tailed and ligated to paired-end sequencing adapters. FifteenPCRcycles use an actual Illumina PCR master mix and actual primer cocktail: master enzyme/nucleotides/buffer and two primer classes are components of those existing physical supplies, not added fresh duplicate doses. Exact historical kit adapter/primer bodies and index assignment remain unassembled. AMPurecleanup, actual BioAnalyzerQC aliquot and physical sequencing allocation lead to HiSeq2000PE100. No unreported pooling ratio, reagent volume or read landing is supplied.

Main188–190 filtering removes reads starting with ligation-adaptor sequence and selects uniquely mapped pairs computationally; this does not physically eliminate molecules from the prepared library. The source's intra/inter-complex inference and genomic chimera distance are not an atom map, a physical DNA length or a UMI. SP120ChIP, FAIRE, mRNA-seq and imaging controls remain separate branches. The cited earlier eTIP microarray procedure and historical kit documents remain ordinary unread, with no recipe inheritance or confirmed absence claim.

## eTIPb PCR substrate

The published eTIPb Methods specify on-bead end repair, dA tailing and paired-end adapter ligation before PCR. The private model carries a representative genomic duplex with symbolic sequencing adapters at its ends into PCR. These are the later sequencing adapters. Their exact strands and the primer-cocktail binding sites remain open.

The later sequencing-adapter preparation now shows the blunt repaired duplex and its two opposing 3′ dA overhangs as separate states. The Methods identify the steps without assigning the later repair and tailing enzymes or the adapter strands.

## eTIPa TruSeq LT preparation

The published eTIPa Methods name TruSeq DNA LT and specify ten amplification
cycles. The period Illumina guide 15026486 Rev. C covers that kit. It
documents blunt end repair and cleanup, opposed 3′ dA tailing, ligation
using 3′ dT indexing adapters, and cleanup before PCR. Both P1 and P2
now show that shared preparation order while retaining their separate
inputs. The low- and high-sample guide branches describe the same end
classes. The study's exact guide revision, adapter/index member, cleanup
variant and occupied PCR contacts remain open. No public sequencing reads
were sampled.
[Illumina TruSeq DNA LT guide, Rev. C](https://support.illumina.com/downloads/truseq_dna_sample_preparation_guide_15026486.html)

The eTIPb Methods (PMC7596052 JATS line 176) names the paired-end
sequencing adapter separately from the Illumina PCR mix and primer
cocktail. The eTIPa Methods (line 170) explicitly names TruSeq DNA LT.
The eTIPb private graph shows a conditional pairing of its reported
fragment 3′ dA with the TruSeq LT guide’s adapter 3′ dT, using only
a regional window of the adapter duplex. The actual eTIPb sequencing
adapter stock and sealed termini remain unassigned.
[Illumina TruSeq DNA Sample Preparation Guide, 15026486 Rev. C, pp. 67 and 103](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqdna/TruSeq_DNA_SamplePrep_Guide_15026486_C.pdf)

Figure 3A (p. 5) shows a biotin-bearing internal joining adaptor between
two retained DNA intervals after sonication and streptavidin capture.
The selected eTIPb duplex now carries that internal region through
on-bead end repair and sequencing-adapter ligation. The internal
bridge and the later sequencing adapters are distinct reagents.
The selected genomic intervals are schematic, and the later adapter
stock remains unassigned.

### Local product of adaptor joining

The published eTIPb Methods give the two oligo orders and specify
phosphorylation before the second ligation. Two copies of the adaptor
can anneal at their self-complementary 5′ GGCC extensions. The model
draws the local duplex expected after both bonds seal, with the GGCC
region between the two known adaptor cores. This candidate bridge also
appears in the captured fragment carried into sequencing-library
preparation. The genomic joins, occupied product distribution and
external sequencing-adapter stock remain unresolved.
[Published eTIPb Methods and Fig. 3A](https://pmc.ncbi.nlm.nih.gov/articles/PMC7596052/)

```
{{scene: chem.joined_adaptor_reference()}}
```

### Checkpoint 3880 source follow-up

The defining eTIPb Methods remove biotin from terminal adapters, then shear DNA and capture the remaining biotinylated molecules. The graph carries one conditional internal joined-adapter region from fragmentation through streptavidin capture and washing. The internal region can remain intact through these steps. Native fragment ends, recovery and product composition remain open. [Published eTIPb Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7596052/)

The eTIPb ligation-ready view keeps the observed substrate class
with opposing 3′ dA tails and shows the later sequencing adapter
as a separate stock. The DNA 5′ end states, adapter ends and
occupied bonds remain open.

## Sequence evidence from the deposited rat library

The study assigns DRA007479 to eTIPb. ENA identifies its run DRR155003
as the eTIP-PES genomic library prepared from rat cerebellar granule
cells on culture day 2. The paper describes paired 100-base reads and
removes reads beginning with the internal ligation adapter during
analysis. The SRA record for DRR155003 reports 218,868,606 reads
for each mate, with a mean of 101 bases and zero standard deviation
for both mates. The deposited span is recorded separately.

🟢 An exact search for the predicted 38-base joining interval placed it
at the start of 10,840 Read 1 records and 12,651 Read 2 records. An exact
TruSeq-compatible Read 1 read-through sequence spanning 34 bases was
present within 615 Read 1 records. These counts describe the checked subset.

🟡 The amplified-library schematic shows the 33-base constant part of
that read-through sequence as an inferred Read 1-side interval. The
complete historical sequencing adapter oligos, attachment sites and
sample indexes remain unassigned.

[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7596052/) ·
[ENA run DRR155003](https://www.ebi.ac.uk/ena/browser/view/DRR155003) ·
[SRA run statistics](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=DRR155003&rettype=full&retmode=xml)

## eTIPb sequencing adaptor and library ends — 2026-12-21

Sources read: published Methods lines 170 and 176, Illumina TruSeq DNA Sample Preparation
Guide 15026486 Rev. C (pp. 67 and 103) and the DRR155003 run record.

🟢 The eTIPb Methods ligate a "paired-end sequencing adaptor" and amplify for 15 cycles with
the Illumina "PCR primer cocktail and PCR master mix". The same study prepares eTIPa with the
TruSeq DNA LT kit.

🟡 Under the standard vendor chemistry rule (2026-12-20), the schematic draws the adaptor as
the TruSeq indexed adapter with a single 3′ T and the amplified library with the full TruSeq
arms, P5 and P7. The recurring Read 1 read-through in DRR155003 matches the TruSeq index
adapter, which supports this choice. The read primers are the TruSeq Read 1 and Read 2
primers. Illumina does not print the PCR Primer Cocktail oligos, so the PCR records that
limit instead of primer sequences. The index member and whether an index read was acquired
remain open; the genomic arms are placeholders.
