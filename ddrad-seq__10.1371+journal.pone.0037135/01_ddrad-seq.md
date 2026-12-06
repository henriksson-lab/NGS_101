# ddRAD-seq

## 1. What it is

ddRAD-seq is a reduced-representation DNA protocol in which two restriction enzymes define fragment ends, compatible adapters introduce sample identities, and size selection chooses a reproducible subset of the genome.

## 2. Authoritative source

🟢 Peterson, Weber, Kay, Fisher and Hoekstra, *Double Digest RADseq: An Inexpensive Method for De Novo SNP Discovery and Genotyping in Model and Non-Model Species*, PLOS ONE (2012), DOI `10.1371/journal.pone.0037135`.

## 3. Construct-changing operations

🟢 A double restriction digest creates two distinguishable cohesive ends. Adapter ligation is end-selective; pooled fragments are size-selected and PCR completes the sequencing library.

## 4. Published oligos transcribed

🟢 Supplementary Protocol S1 and Sequences S1 give P1.1 as `ACACTCTTTCCCTACACGACGCTCTTCCGATCTGCATG`, P1.2 as `/5Phos/AATTCATGCAGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT`, P2.1 as `GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT`, and P2.2 as `/5Phos/CGAGATCGGAAGAGCGAGAACAA`. GCATG is one of the published five-base inline barcodes.

🟢 The PCR2 example named ATCACG carries `CGTGAT` in the primer as the reverse complement; the Index 1 read reports ATCACG.
🟢 The same supplementary spreadsheet prints PCR1 `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACG` and the complete PCR2_Idx_1_ATCACG oligo `CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCAGACGTGTGC`. Its `PCR_primers` sheet lists all twelve PCR2 index alternatives; its `adapter_P1-EcoRI` sheet lists all 48 five-base inline barcode pairs. The representative schematic uses one published member of each family.

## 5. Construct interpretation

🟡 The final schematic expresses the published oligos as a conventional single-i7 TruSeq-compatible duplex. EcoRI and MspI overhangs are derived from their cut coordinates, and adapter compatibility is enforced when the model is constructed.

## 6. Bounded source pass — 2026-10-17

Read the published PMC3365034 JATS Methods (lines 57–67 and combinatorial
indexing at 113–122), Protocol S1 `pone.0037135.s001.doc.txt` lines 8–12,
18–47 and 53–115, and Sequences S1 `pone.0037135.s002.xls.txt` representative
EcoRI/MspI rows 3, 51, 101–102 and PCR sheet 205–219. Manifest identity and
article DOI agree; the oligo scraper was run over the bundle and relevant
modified hits checked in these passages.

🟢 Protocol S1 specifies T4 DNA ligase and Phusion PCR. Both P1.2 and P2.2
carry the printed `/5Phos/` modification; the schematic now displays these
ends and the four adapter ordering strands.

🟢 Protocol S1 lines 90–93 explicitly says P1/P1 products can amplify but do
not cluster. Its biotin-P2/streptavidin removal is optional and occurs after
size selection. The graph follows the route without this optional capture.
The previous immediate discard of same-end digest fragments was a repository
model error: no separation happens at digestion. Same-end ligation products
now have an unresolved downstream fate rather than an invented physical
removal. Their molecular states and subsequent recovery remain unrepresented.

🟢 Article lines 117–122 permit single- or paired-end runs with or without
an index read. The schematic's exact primer sites establish compatibility;
this generic example does not assign one study's acquired cycle recipe.

Deferred: Analysis S1 (`s003.pdf`, not read in this capped pass); the linked
live author protocol, design/calculator documents and vendor procedures;
explicit post-digest, pooled and post-PCR AMPure recovery states; complete
adapter annealing and pre-PCR strand geometry; same-end product propagation
and a selected experimental run. Historical source readings remain historical.
This is a bounded pass, not a new independent absence review or complete
experimental validation.

## Initial library PCR

The published Sequences S1 worksheet gives both PCR1 and the selected
PCR2_Idx_1_ATCACG. PCR1 pairs through its terminal 21 bases on the P1.2
arm of one representative ligated strand. Its extension copies the
P2.1 arm. The terminal 23 bases of PCR2 pair to that copy, bringing the
index in the primer's 5′ extension. The fragment body is symbolic and
the example leaves alternative strand and same-end product classes open.


The protocol graph now carries that strand from ligation through pooling,
cleanup and size selection into PCR. The published Methods and Protocol S1,
“Pooling prior to size selection,” combine independently barcoded sample
preparations before AMPure XP cleanup of the pooled ligations. The
optional P2-biotin depletion is outside the selected route. Same-end
species can persist in the physical pool and the schematic leaves their
specific recovery and amplification open.

### PCR1 on the size-selected duplex

Protocol S1 and Sequences S1 establish the P1.2 ordering strand and PCR1.
The preparative-PCR step now checks the 21-base PCR1 contact on the
paired P1 end of the selected P1/P2 representative. PCR2 still needs the
newly synthesized strand. The successive copy views preserve the two
restriction-site remnants and both sample identifiers, and reconstruct
the representative sequencing library. The fates of recovered same-end
molecules remain open.
[Published protocol and oligo workbook](https://doi.org/10.1371/journal.pone.0037135)

## Library cleanup and analytical allocation

Peterson et al., Analysis S1, PCR Amplification steps 3–4, specifies 1.5× AMPure XP cleanup of the combined completed PCRs, a 30–40 μL eluate and Bioanalyzer measurement of library molarity and size distribution. The graph keeps the cleaned DNA held for sequencing separate from the analytical sample. Secondary Qubit or qPCR quantification is a recommendation.

The selected pre-PCR product now shows both ligated strands and the
non-complementary P2 arms. The paired P1 interval used for PCR1 is
taken from this same recovered P1/P2 representative. PCR2 still
lands after the first copy creates its contact. The size-selected
population may also contain same-end and other molecules.
