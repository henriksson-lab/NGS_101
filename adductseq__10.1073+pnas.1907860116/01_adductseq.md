# adductSeq

Premi et al. (2019), *Genomic sites hypersensitive to ultraviolet radiation*. Figure 1 and the main Methods support a private model of the lesion-derived library handoff in the human-cell experiment. [Published article PDF](https://news.yale.edu/sites/default/files/files/1907860116_full.pdf)

## Sources read (2026-12-22)

🟢 Published article (Yale-hosted copy of the PNAS PDF, `1907860116_full.pdf.txt`): Figure 1, Results and Methods.

🟢 SI Appendix (`user_pnas.1907860116.sapp.pdf`, user browser download 2026-12-22, MANIFEST "moredocs6"). Read: UV sources and exposure; the adductSeq Method (DNA isolation, Pretreatment, T4 endonuclease V nick, Photoreactivation, Second-strand synthesis, A-tailing, Linker ligation, Removing unligated linkers, Covaris shearing and biotin pull-down, sequencing); the Deamination Method; BIOINFORMATICS – freqSeq. Datasets S1–S4 (`user_*.sd01–sd04`) list hotspot sites, counts and pathways and contain no library chemistry. `tools/scrape_primers.py` was run on the directory; the L17 hits were verified in the SI text.

🟢 GEO GSM4073616/GSM4073634 (SP33_1, SP33_2), as cached SRA records `sra-SRR10096344/62-full.xml.txt`: linker L17, primary foreskin fibroblasts, 20 J/m² UVC. The library steps listed there are "Bioanalyzer, size selection, end repair, ligate barcoded Illumina adapters, and PCR several cycles"; the instrument is HiSeq 2500.

🟢 freqSeq parser `gh_findLinkers.py` at the inspected revision. Its commented L17 setting is `linker = "GGCCGCGATCTGAATTCT"` (SP12L17, SP13L17).

## L17 linker (SI Appendix, verbatim)

- L25-TB-NotI: `/5Biosg/GCGGTGACCCGGGAGC˅GGCCGCGATCTGAATTCT 3'` (biotin, NotI site, 3′ T overhang)
- L11(15)-NotI: `3'CCCTCGCCGG˄CGCTAGACTTAAG 5'` (5′→3′: GAATTCAGATCGCGGCCGCTCCC)
- "The linker is asymmetric, with the non-ligating end having a 10 nucleotide overhang. Both 5' ends are non-phosphorylated."

Computed in `tools/chem.py`, which raises if any check fails: L11 pairs with L25 bases 11–33. That leaves the 10-nt biotinylated 5′ overhang and the 3′ T. The NotI site GCGGCCGC sits at the printed cut marks. After NotI cleavage and fill-in, the lesion-end strand begins GGCCGCGATCTGAATTCT. This string is exactly the parser's L17 linker, which independently supports the release and fill-in geometry.

## Step by step

1. Pretreatment: NotI (20 U/µg) and USER (2 U/µg) in CutSmart, 30 min at 37 °C; then rSAP (2 U/µg), 30 min. NotI shortens the DNA, USER removes abasic sites, and rSAP dephosphorylates pre-existing 5′ ends so they cannot ligate.
2. T4 endonuclease V (20 U/µg, ≤30 min, 37 °C) nicks between the CPD pyrimidines and leaves a 5′ phosphate on the 3′ side.
3. E. coli photolyase under 470 nm light (2 h, cold) reverts the CPD; proteinase K; phenol–chloroform.
4. Second strand: eight degenerate semi-random decamers (WWWWWWWWWW, MMMMMMMMMM, RRRRRRRRRR, YYYYYYYYYY, KKKKKKKKKK, SSSSSSSSSS, WSWSWSWSWS, KWKWKWKWKW), singly and as a pool. Vent exo−; 95 °C denaturation; stepwise 10→65 °C, then 72 °C for 1 h. The copied strand ends at the lesion 5′ end.
5. A-tailing with Klenow exo− and dATP.
6. L17 ligation with T4 DNA ligase, overnight at 4 °C. The L25 3′ T pairs with the copied A and is sealed to the lesion 5′ phosphate. L11 has a 5′ OH and stays unligated.
7. AMPure removal of unligated linker; Covaris shearing to 250–300 bp; streptavidin agarose capture; washes.
8. NotI (20 U) releases the DNA from the beads, leaving the biotin stub behind; Zymo cleanup. The fragment keeps GGCC GCGATCTGAATTCT on the native strand (5′ GGCC overhang) and the 13-nt L11 remnant.
9. Yale Center for Genome Analysis (GEO): Bioanalyzer, size selection, end repair (fills the NotI overhang), barcoded Illumina adapter ligation, a few PCR cycles. 75 bp paired-end on HiSeq 2500 High Output (SI); the deposits store 2 × 76 bases.

🟡 Inferred standard vendor chemistry (2026-12-20 rule): neither source names an adapter kit. The barcoded adapters are drawn as the TruSeq indexed adapter, the enrichment primers as P5/P7, and the read primers as TruSeq Read 1/Read 2. A dA-tailing step is added because T-overhang adapters need it. The GEO record lists only end repair and adapter ligation, so this step is labelled INFERRED. The nick between the L11 remnant and the copied strand is kept until PCR.

## Read layout

The lesion end can sit at either adapter. freqSeq searches the first 8 nt of each mate for the linker and calls the linker mate R1. In the drawn orientation, Read 1 reads GGCCGCGATCTGAATTCT (18 cycles) and then the restored 3′ pyrimidine of the CPD; the 5′ pyrimidine is the reference base before the alignment start. Read 2 reads the distal shear end. The index read was not deposited.

## Linked sources and disposition

- GEO/SRA SP33 records and the freqSeq parser: read.
- Datasets S1–S4: read; they contain no chemistry.
- Yale Center for Genome Analysis library kit: not named in any source. Standard Illumina chemistry is drawn as inferred; no exact manual is required.

No missing-information claim. No reads were sampled.

## History (superseded passes)

The sections below were written before the SI Appendix was available. Their open items (linker orders, A-extension reagents, NotI position, library completion) are resolved above. One correction: the earlier model kept the biotin on a carried-over template class. The SI states that NotI cleaves the DNA off the beads, so the biotin is not in the library.

T4 endonuclease V incises the CPD-derived site after background-end processing and leaves a 5′ phosphate before the downstream pyrimidine. Photolyase reverts the remaining adduct. Semirandom priming and extension supply a double-stranded end, which receives an A extension before linker ligation (Figure 1C–D). The biotinylated linker is installed before Covaris shearing. Affinity purification then selects the linker-bearing fragments for library preparation.

The exact Supplementary Methods file is identified in the publisher material. Its original, the complete semirandom primer and linker orders, exact end chemistry and final library geometry remain open. No public sequencing reads were analyzed. [Supplementary Methods](https://www.pnas.org/doi/suppl/10.1073/pnas.1907860116/suppl_file/pnas.1907860116.sapp.pdf)

Figure 1B–D distinguishes the native 5′ phosphate generated at the CPD
from the A subsequently added to the copied strand. The model now
shows the duplex after primer extension and its separate A-extension
product, with the original 5′ phosphate carried into ligation. This is
a local view of the UV CPD experiment. The Supplementary Methods file
remains inaccessible, so exact A-extension reagents and linker strand
orders remain open.
[Published article, Fig. 1B–D](https://news.yale.edu/sites/default/files/files/1907860116_full.pdf#page=2)

## Post-capture library handoff

Figure 1E shows affinity selection of sheared DNA through the biotinylated
lesion-end linker. The downstream fragment view preserves that tag and leaves
the distal shear end unassigned. The Results section “CPD Hyperhotspots”
describes paired-end sequences distinguishing recurrent observations in
primary human fibroblasts. That result establishes paired-end acquisition for
the fibroblast route. The read lengths, read-to-end assignment and the steps
that turn affinity-enriched fragments into a sequencing-ready library remain
open pending the linked Supplementary Methods.
[Published article, Fig. 1E and CPD Hyperhotspots](https://news.yale.edu/sites/default/files/files/1907860116_full.pdf)

The private graph now carries the affinity-enriched fragments into a
source-qualified downstream library preparation. The Results document
paired-end acquisition in primary human fibroblasts, and the
Acknowledgments identify Illumina library preparation and sequencing.
The Supplementary Methods link returned no readable PDF through the
publisher or PMC routes checked in this pass. The transition therefore
retains the unresolved physical preparation and primer contacts.
[Published article](https://news.yale.edu/sites/default/files/files/1907860116_full.pdf),
[linked Supplementary Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6883822/bin/pnas.1907860116.sapp.pdf)


## Primary fibroblast sequencing handoff

The original records for SP33_1 and SP33_2 identify L17 and list Bioanalyzer sizing, size selection, end repair, barcoded Illumina adapter ligation, and PCR after recovery of the lesion-tagged fragments. Their HiSeq 2500 runs SRR10096344 and SRR10096362 are paired with a mean of 152 bases per deposited spot. The parser detects a linker at the read start, clips it, and designates the lesion-end mate Read 1 in the processed files. It designates the distal mate Read 2. RunInfo does not assign individual mate cycles or physical library orientations. The exact L17 strands, adapter and primer orders and native contacts remain open. No reads were sampled. [SP33_1](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4073616) [SP33_2](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4073634)

## Lesion-end junction and sequenced pyrimidine

The archived Yale copy of the exact published paper shows a copied
3′ A opposed by a linker T in Figure 1D. The phosphorylated native
genomic end supplies the seal on the T-bearing strand. The drawing marks
the opposing linker end as blocked. Its exact chemistry and the full
L17 strand orders remain open. The graph preserves the local T and
downstream pyrimidine boundary across shearing and selection. Its PCR
view shows the copied boundary on a representative daughter and keeps
the covalent biotin on the separate original template class.

Figure 3A uses the restored 3′ pyrimidine in the lesion-end read and
assigns the adjacent 5′ pyrimidine from the aligned reference. The
regional view uses an unspecified pyrimidine class and its paired
purine class. It leaves the genome-wide insert sequence and
instrument-side mate assignment unresolved. [Published Fig. 1](https://news.yale.edu/sites/default/files/files/1907860116_full.pdf#page=2) · [Published Fig. 3](https://news.yale.edu/sites/default/files/files/1907860116_full.pdf#page=4)

## Capture linker and deposited reads

The published Figure 1D–E labels NotI in the capture linker. The diagram shows
the paired NotI recognition interval within that linker as an inference. The
position within the ordered linker, its complete strands, and its status in
the final PCR library remain open. The cited parser documents an L17 read
prefix for SP12L17 and SP13L17. The source does not assign that prefix to
the selected SP33 fibroblast samples. [Published Figure 1](https://doi.org/10.1073/pnas.1907860116) · [NotI recognition site](https://www.neb.com/en-us/products/r0189-noti) · [Cited parser at the inspected revision](https://github.com/sameetmehta/freqseq/blob/3a5b1db74817dfeb5169d5486eac9ecdcfa12090/Python/findLinkers.py)

The complete run records for SRR10096344 and SRR10096362 establish two
fixed 76-base reads per deposited spot. The parser names the linker-bearing
mate Read 1 after clipping and calls the distal mate Read 2. Those processed
names leave the acquisition order of the lesion-side mate open. [SRR10096344](https://www.ncbi.nlm.nih.gov/sra/SRR10096344) · [SRR10096362](https://www.ncbi.nlm.nih.gov/sra/SRR10096362)

### Amplified lesion-boundary duplex

The selected amplified library shows a paired copy of the linker T and the adjoining surviving pyrimidine class. A possible original tagged molecule remains a separate physical class. Both fibroblast downloads store fixed 76-base paired reads on HiSeq 2500. The parser identifies the linker-bearing mate and names it the first processed read, leaving its acquired mate number unassigned. The exact Supplementary Methods PDF, historical linker order and native sequencing-primer contacts remain open. [Published Figure 1](https://www.pnas.org/content/pnas/116/48/24196.full.pdf) · [SRR10096344](https://www.ncbi.nlm.nih.gov/sra/SRR10096344) · [SRR10096362](https://www.ncbi.nlm.nih.gov/sra/SRR10096362)
