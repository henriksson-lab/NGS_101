# CELLO-seq — research notes

## Sources read

- 🟢 Berrens et al. 2022, DOI `10.1038/s41587-021-01093-1`: Europe PMC author manuscript PMC7614850 (JATS `PMC7614850.xml.txt` Methods 'CELLO-seq' lines 176–181, 'ONT sequencing' line 207, sarlacc preprocessing line 219; PDF p35 Fig. 1A rendered) and Supplementary Table 5 (`EMS134943-supplement-Supplementary_Table_5.xlsx`, md5-identical to Springer MOESM6). The Springer Supplementary Information PDF (MOESM1) is image-only and was not read.
- 🟢 Berrens et al. 2025, DOI `10.1038/s41596-025-01203-2`, PMC detailed protocol and supplementary materials.

## Construct path

🟢 Poly(A)-primed RT (SuperScript IV with betaine and ET SSB; 10 min 57 °C, 120 min 42 °C) uses a 3′-amino-blocked TSO. Exonuclease I (37 °C 1 h) digests residual oligos, then 95 °C 3 min denatures enzyme and cDNA. Top and bottom splints are pre-annealed in hybridisation buffer and ligated with HiFi Taq DNA ligase plus NAD+ at 55 °C for 1 h, followed by Proteinase K, pooling and 0.5× AMPure XP. 🟢 PCR uses KAPA HiFi Uracil+ with betaine and ET SSB, a proxy qPCR to set 25–29 cycles (10 min extension) and 0.5× AMPure XP; 200 fmol are prepared with ONT SQK-LSK109 (hiPSC, 2-cell blastomeres) or SQK-LSK110 (mESC) and sequenced on MinION R9.4.1. It adds the cellular barcode and a 22-base UMI designed as repeated RYN classes to avoid long homopolymers. 🟢 High PCR duplicate counts are deliberate: noisy ONT reads sharing one long UMI are grouped to form a consensus suitable for locus-specific transposable-element assignment.

## Original oligos and version boundary

🟢 Supplementary Table 5 of the defining paper prints the original phosphorylated oligo(dT), amino-blocked TSO, top splint, and all 96 bottom splints. The page models the first listed bottom splint (`splintlig_spc_idx1`) explicitly. It carries, in order, the Nextera R2-derived tail, a 24-base cell barcode, `AGTGGTATC`, a 22-base patterned UMI (`NRY` repeated seven times plus `N`), the reverse complement of the top splint, and a terminal `T15` tract. The top splint has a 3′ inverted-dT block. The oligo(dT) is `Phos-` + 40-nt handle + `T25VN`.

🟡 Model correction (2026-10-17): the earlier model transcribed the oligo(dT) as `T30VN` and the bottom-splint tail as `T14`; Table S5 prints `T25VN` (67 nt after `Phos-`) and `T15` (162-nt idx1). These were repository transcription errors, not source discrepancies. Some bottom splints carry a 25-nt rather than 24-nt barcode (for example idx53, 163 nt); only idx1 is modelled.

🟢 The later 2025 Nature Protocols article changes this design: its bottom splint uses a 50-base UMI and the article explicitly describes that as replacing the original 22-base UMI. Those oligos define a revised implementation, not missing detail that can be copied into the 2022 construct. The public schematic therefore stays with the defining paper's 22-base design and links the revised protocol separately.

🟡 The published oligos determine the internal splint duplex and identifier-bearing product. The terminal Oxford Nanopore motor-loaded adapter is named by the workflow, but ONT does not publish its oligos; the duplex arm and 3′ dT are inferred from ONT's Dorado LSK109 read motifs (below), and only the motor-protein leader remains undisclosed.

## Open questions

- 🟡 Ligation geometry: the Methods say only that the annealed splint is ligated to first-strand cDNA, and Fig. 1A draws it at the 5′-phosphorylated oligo(dT) end. The bottom splint ends in the full oligo(dT) handle plus `T15` and the top splint is the handle's reverse complement plus an M13-like arm with a 3′ inverted dT; which strand templates the nick between the bottom-splint 3′ end and the cDNA 5′ phosphate is not described. The drawn junction is a model interpretation.
- 🟡 PCR primers: the Methods name only "forward and reverse PCR primers (IDT)" with "All oligo sequences ... in Table S5"; the NexteR1/NexteR2 pair matching the TSO and bottom-splint handles is inferred.
- Deferred: Springer Supplementary Information PDF (image-only), ONT SQK-LSK109/LSK110 guides (end-prep/dA-tailing and adapter geometry), the 2025 Nature Protocols detailed procedure beyond the version boundary.


🟡 In the representative PCR path, the inferred NexteR1 primer uses
its terminal G to pair with the C at the first copied TSO
riboguanosine. Its first extension creates the complementary NexteR2
site. The model checks both inward sites on the resulting duplex and
tracks the intact idx1 barcode and patterned UMI into the representative
amplicon. The Methods identify the primer roles, while Supplementary
Table 5 supplies the candidate sequences. The graph routes the purified
ligation pool into separate proxy qPCR and production aliquots, then
follows the production amplicon through cleanup to ONT preparation.
The ONT ligation view shows the purified amplicon at entry to the delegated workflow
and the stock named for the selected sample. The study guide revisions, end
preparation, stock strands and sealed junction remain open, along with the native
primer assignment and splint nick template.

The study’s Long reads Methods identify kit families by sample type. The
corresponding ONT LSK109 amplicon and LSK110 genomic-DNA guides both
describe a dA-tailing module before adapter ligation. The model shows a
representative end-prepared CELLO-seq amplicon and a separate Quick T4
DNA ligase role for the ONT adapter. The guides support those kit-family
inferences. The study does not identify its guide revisions, terminal
phosphate assignment or exact adapter bond. The LSK110 genomic-DNA
guide’s other repair operations are outside the assigned cDNA geometry.
[ONT LSK109 amplicon guide](https://nanoporetech.com/document/amplicon-sqk-lsk109)
[ONT LSK110 guide](https://nanoporetech.com/document/genomic-dna-by-ligation-sqk-lsk110/)

Both named ONT kit-family guides place an AMPure XP cleanup after
adapter ligation. The workflow now separates the ligation mixture from
the recovered library and preserves the amplicon duplex through that
handoff. LSK109 uses AMX for the hiPSC and 2-cell blastomere libraries;
LSK110 uses AMX-F for the mESC libraries. The guides show alternative
wash buffers, and the study leaves the selected wash and resulting
size preference unassigned.

🟡 AMX ends (2026-12-20). ONT does not publish AMX oligo orders. The ONT
Dorado 2.1.0 custom-primer documentation prints the SQK-LSK109 read-start
motif `AATGTACTTCGTTCAGTTACGTATTGCT` and read-end motif
`AGCAATACGTAACTGAACGAAGT`. The read-end motif is one insert dA followed by
the reverse complement of `ACTTCGTTCAGTTACGTATTGC`, which is the front motif
without its first five bases and final T. The model therefore draws a 22-bp
AMX duplex arm with a 3′ dT on the motor strand ligated to each dA-tailed
amplicon end, all marked inferred, and the motor strand's read-start bases
`AATGT`. These are vendor software recognition templates, not oligo orders.
The motor-protein-bearing leader 5′ of those bases, the AMX 5′ terminal
groups and which adapted strand enters the pore are not disclosed and remain
a labelled placeholder. The same Dorado reasoning is used on the Pore-C page.
[ONT Dorado 2.1.0 custom primers](https://software-docs.nanoporetech.com/dorado/2.1.0/barcoding/custom_primers/)

## First copy in the proxy and production PCRs

The original Methods describe a proxy qPCR aliquot and a separate production
PCR. Supplementary Table 5 prints NexteR1 and NexteR2. The model shows the
first NexteR1 copy within each reaction on its own ligated cDNA aliquot.
This inferred contact uses the complement of the first TSO riboguanosine.
The first copy creates the duplex with an inward NexteR2 site, so the
two-primer geometry describes amplification after that copy. The Methods
identify the primers only by direction in the PCR recipe, so assignment
to the printed NexteR1/NexteR2 pair remains inferred.
[Defining CELLO-seq Methods and Supplementary Table 5](https://doi.org/10.1038/s41587-021-01093-1)


The proxy qPCR and production PCR each show one new NexteR1 copy
paired with its own original ligated strand. Both drawings retain
the inline cell barcode and patterned UMI. The 3′ contact remains
conditional on the copied TSO riboguanosine used by the representative
first-copy model.

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 The AMX top strand now starts with the `AATGT` bases of ONT's Dorado SQK-LSK109 front template (`AATGTACTTCGTTCAGTTACGTATTGCT`, class b: Dorado v0.7.0 `AdapterDetector.cpp` l.49 and the Dorado 2.1.0 custom-primer documentation), followed by the 22-nt arm and the 3′ dT; the 22-nt partner strand comes from the rear template. Drawn inferred for the study's R9-era kit (SQK-LSK109). The AATGT read-start bases now sit on both adapted strands of the ligated view instead of a separate leader row.

🔴 Still not published by ONT (class e): the motor protein and its loading, the leader and spacers 5′ of the drawn start, any modifications, and the partner strand's 3′ continuation or tether contact. The WO2018060740 SK007 patent adapter (class c) is not drawn as kit sequence. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
