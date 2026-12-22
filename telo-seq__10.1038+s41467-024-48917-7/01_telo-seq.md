# Telo-seq

## 1. What it is

Telo-seq selectively places an Oxford Nanopore motor adapter at the native human telomere end, so reads begin on the telomeric C-rich strand and proceed toward the subtelomere.

## 2. Sources read

- 🟢 Schmidt et al. (2024), *Nat. Commun.* 15:5149, [doi:10.1038/s41467-024-48917-7](https://doi.org/10.1038/s41467-024-48917-7): published PMC11189484 JATS (`s41467-024-48917-7_PMC11189484.xml.txt`) Results line 61 and Methods "Telo-seq library preparation" line 169; Supplementary Information (`..._MOESM1_ESM.pdf.txt`) Supplementary Table 7, lines 1780–1796. The bioRxiv preprint 10.1101/2023.11.28.569082 is superseded and not used.
- 🟢 Lai et al. (2017), [doi:10.1038/s41467-017-01291-z](https://doi.org/10.1038/s41467-017-01291-z), Methods “TeSLA for TL measurement” (published article, p. 12). Reference 24 supplies the original T4 ligation approach on undigested DNA. Telo-seq specifies its own telorettes, reaction composition, and downstream EcoRV route.
- 🟢 Oxford Nanopore, *Ligation sequencing gDNA – native barcoding*, NBE_9065_v109_revAP_14Aug2019. Native barcode sequences and §6 document AMII and the native barcode reverse strand’s matching 3′ AGCAAT tip. The checked protocol concerns SQK-LSK109 with EXP-NBD104/114. Its scope here is the local AMII contact. [Vendor protocol](https://nanoporetech.com/document/native-barcoding-genomic-dna)
- 🟢 Oxford Nanopore, [TELO-seq requirements](https://nanoporetech.com/document/requirements/TELO-seq), current commercial implementation (additional, not defining).
- 🟡 Makarova et al. (2025), [doi:10.3389/fmolb.2025.1725112](https://doi.org/10.3389/fmolb.2025.1725112), comparative review.

- 🟢 Oxford Nanopore, *Method and adaptors*, WO 2023/222657, Example 1, Figure 3 and SEQ ID 24. This earlier example uses the same S1 and shows the six AMII-H bases on the ligated C-rich strand. Its shorter telorettes, Adapter Mix II Expansion stock and upstream workup differ from the 2024 study. [Patent original, Fig. 3](https://patentimages.storage.googleapis.com/71/c3/cf/0355008721b9c4/AU2023270700A1.pdf#page=80)

## 3. Oligos and reaction order

🟢 Six 5′-phosphorylated telorettes share `AGCAATACGTAACTGAACGAAGT` and carry the six phases of an 18-nt telomere-complement arm. S1 is `ACTTCGTTCAGTTACGTATTGCTAGCAAT`.

The published Supplementary Table 7 (`MOESM1_ESM.pdf.txt`, lines 1780–1796) labels its third and fourth distinct telorette sequences both `T3`, then continues with `T5` and `T6`; there is no `T4` row. The Methods (JATS `.xml.txt`, line 169) say six phased adapters. The model keeps the fourth printed sequence as the fourth member because it supplies a distinct phase; whether the authors intended the label `T4` is unconfirmed. 🟢 (printed labels and sequences) / 🟡 (ordinal assignment)

🟡 Derived with the model: the first {{= len(teloseq.CORE) }} nt of S1 are the reverse complement of the telorette core (model check `S1 prefix == revcomp(core)`: {{= teloseq.S1_CORE_PAIRING }}), leaving a 3′ extension `{{= teloseq.S1_EXTENSION }}`. Figure 1A depicts this exposed part of S1 pairing to the complementary AMII cohesive end. The model derives the matching AMII 3′ tip `{{= teloseq.AMII_TIP }}` from S1. The ONT patent Figure 3 and sequence listing print the same ATTGCT immediately 5′ of the telorette in its AMII-H example. The example uses the same S1, and its diagram leaves the more distal motor arms unlettered. The legacy EXP-NBD104/114 workflow separately shows a native barcode reverse strand with the same six-base 3′ tip as S1. These comparisons support the local inference for the 2024 workflow. The SQK-NBD111 adapter arms and exact physical 5′ terminus remain open. [Patent original, SEQ ID 24](https://patentimages.storage.googleapis.com/71/c3/cf/0355008721b9c4/AU2023270700A1.pdf#page=99)

Reaction order and conditions (🟢 Methods line 169):

1. 🟢 15 µg genomic DNA + 20 µL telorette pre-mix (six oligos in equal parts, 1 µM) with 10,000 U T4 DNA ligase (NEB M0202) in 200 µL 1x rCutSmart + 0.4 mM ATP, 35 °C 16 h, then 65 °C 10 min. Telorettes anneal to the G-overhang and are ligated to the C-strand (Results line 61).
2. 🟢 80 U EcoRV-HF (NEB R3195), 37 °C 30 min; 65 °C 20 min.
3. 🟢 45 U Klenow Fragment (3′→5′ exo−) (NEB E6053) in 250 µL 1x NEBNext dA-tailing buffer, split into five 50 µL aliquots, 37 °C 30 min. The dA-tail on the blunt ends reduces concatemer ligation (Results line 61).
4. 🟢 1x v/v AMPure XP; elution in 190 µL water, 37 °C 15 min.
5. 🟢 Anneal S1 (100 nM) in 50 mM NaCl, 50 °C 1 h. The reaction view shows the telorette-core region with S1 annealed and its 3′ extension unpaired before adding AMII.
6. 🟢 0.5x v/v AMPure XP; elution in 30 µL water, 37 °C 15 min.
7. 🟢 From the sequencing-adapter ligation step onward, follow the ONT Native Barcoding Kit (SQK-NBD111) instructions with the AMII adapter. The exact SQK-NBD111 guide remains unlocated. The diagram shows inferred bead recovery and elution after adapter ligation, supported by the two related AMII workups. The study guide revision, ligase, wash choices and loading mixture remain unassigned.

## 4. Final library and sequencing

The telomere-side motor controls entry of the C-rich strand, producing a telomere-to-subtelomere read. 🟢 The study used one MinION-format R9.4.1 flow cell on GridION per library, with basecalling by a customized Bonito (0.6.2) telomere model. The exact SQK-NBD111 loading and priming recipe remains open. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11189484/) · [Published author response, p. 23](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-024-48917-7/MediaObjects/41467_2024_48917_MOESM2_ESM.pdf#page=23)

Supplementary Table 1 identifies the two HG002 Telo-seq libraries by flow cell. Replicate 1 (FAV29018) matches SRR26842347 and replicate 2 (FAR62417) matches SRR26842346. The authors report C-strand fractions of 99.19% and 99.07% among telomeric reads, respectively. The depositor records specify a single-read layout on GridION. They leave the Kit 11 suffix, guide revision, AMII stock order and basecall trimming unassigned. [Supplementary Table 1, p. 19](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-024-48917-7/MediaObjects/41467_2024_48917_MOESM1_ESM.pdf#page=19) · [HG002 replicate 1](https://www.ebi.ac.uk/ena/browser/api/xml/SRX22537869) · [HG002 replicate 2](https://www.ebi.ac.uk/ena/browser/api/xml/SRX22537870)

NCBI SRA lists `FAV29018.bonito.0.6.2.teloseq.R941C.fastq.gz` and
`FAR62417.bonito.0.6.2.teloseq.R941C.fastq.gz` as the original submissions,
with 1,101,985 and 721,529 stored reads respectively. Each record also
lists a separate SRA-normalized object. The file names corroborate the
basecaller/model described in Methods. The records give no raw-signal file,
adapter-trimming settings or record-level clipping. No FASTQ was sampled.
[NCBI SRA experiment packages](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=30532145,30532144&retmode=xml)

The peer-review response compares observed HG002 subtelomere lengths with an
in-silico EcoRV digest. The distributions were consistent with most fragments
ending at the predicted nearest cut. The authors identify possible deviations,
including DNA breakage. The representative
distal EcoRV dA in the diagram is a physical library end. Terminal-repeat
and subtelomere filters select the analyzed reads without assigning their
last basecall to that cut. [Published author response, p. 20](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-024-48917-7/MediaObjects/41467_2024_48917_MOESM2_ESM.pdf#page=20)

## 5. Open questions

- The fourth telorette's intended label (printed `T3`, no `T4`).
- Exact SQK-NBD111 kit document and study-used AMII assembly. The paper gives the kit family and the starting step. The specific document and revision remain unlocated.
- Complete commercial AMII strands beyond the inferred cohesive tip.
- The ONT TELO-seq requirements page describes a later commercial implementation with different named expansions. The native run accessions are matched above. Read inspection awaits the cited library preparation guide.

The ligation drawings show one compatible representative G-overhang phase and its sealed telorette-to-chromosome nick. The later ligation view uses the two nicks shown in Figure 1A, with the AMII tip abutting the telorette 5′ phosphate on one strand and the S1 3′ end abutting the opposing AMII 5′ phosphate. The paired local product marks both sealed junctions. The full adapter and historical kit formulation remain unresolved. [Published Figure 1A](https://pmc.ncbi.nlm.nih.gov/articles/PMC11189484/)

Figure 1a shows the distal EcoRV end on the same fragment as the telorette. The C-rich strand carries a retained half-site `{{= teloseq.DISTAL_ECORV_C }}` and terminal 3′ dA. The opposing G-rich strand begins with a recessed 5′ phosphate. The diagram keeps the C-rich 3′ end on the AMII-bearing strand through loading. 🟡 The sequenced strand is drawn from the inferred six-base AMII tip; the unassigned AMII 5′ body of the same covalent strand is a separate placeholder row, so the left edge of the readout is a view boundary and not the physical 5′ terminus. Fixed end bases describe the physical library molecule. The actual nanopore read length varies and can stop before that end. [Published Figure 1a and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11189484/)

The published Telo-seq Methods heat-inactivate EcoRV-HF before
the Klenow dA-tailing reaction. The schematic now shows the
inactivation as a separate step, carrying the blunt distal
fragment ends into tailing. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11189484/)

## 2026-12-20 unresolved-primer pass

Checked the NCBI SRA experiment packages for SRR26842346/SRR26842347 (ncbi-SRR26842347-SRR26842346-experiment-packages.xml): each run deposits one original basecalled FASTQ (FAR62417/FAV29018 .bonito.0.6.2.teloseq.R941C.fastq.gz) and no raw signal file; neither the records nor the Methods state whether adapter sequence was trimmed. The page now says exactly that. AMII placeholders keep their bases open because ONT does not publish the AMII strand sequences; labels now say so.

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 The AMII ligating strand now carries the 17-nt stem `ACTTCGTTCAGTTACGT` before the `ATTGCT` cohesive end, the stretch shared by the Dorado LSK109/LSK110 templates (class b) and the printed Native Adapter top strand (class a); its partner stem follows the printed NA bottom strand by analogy (class d). The readout strand starts at that stem. The AMII 5′ start (AATGT or CCTGT) is not assigned for SQK-NBD111 and stays in the 5′ label.

🔴 Still not published by ONT (class e): the motor protein and its loading, the leader and spacers 5′ of the drawn start, any modifications, and the partner strand's 3′ continuation or tether contact. The WO2018060740 SK007 patent adapter (class c) is not drawn as kit sequence. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
