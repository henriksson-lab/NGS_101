# Oxford Nanopore Direct cDNA Sequencing (SQK-DCS109)

The historical Oxford Nanopore kit converts poly(A) RNA into strand-switched, PCR-free duplex cDNA. It end-repairs and dA-tails the cDNA, then ligates a dT-overhang sequencing adapter.

## Sources and revision

- 🟢 Oxford Nanopore, [*Direct cDNA Sequencing (SQK-DCS109)*](https://content.protocols.io/files/c2egbafcf.pdf), DCS_9090_v109_revL_14Aug2019, last update 22 December 2020, pp. 1–6. This bench protocol defines the unbarcoded route shown.
- 🟢 Oxford Nanopore, [*Chemistry Technical Document*](https://nanoporetech.com/document/chemistry-technical-document), CHTD_500_v1_revAV_24July2026, historical “Direct cDNA Sequencing Kit” section, lines 1072–1074. It describes the intended dA:dT ligation interface. The general current-kit adapter sequence table does not assign an adapter sequence to SQK-DCS109.
- 🟢 Begik et al., [doi:10.1038/s41592-022-01714-w](https://doi.org/10.1038/s41592-022-01714-w), published Methods “Annealing-based dcDNA-seq library preparation with TGIRT,” PMC9834059 JATS lines 245–247. This separate DCS109 adaptation prints the VNP sequence used there and uses TGIRT plus an in-house complementary oligo. Only the VNP sequence informs the conditional drawing.
- 🟢 The earlier [Oxford Nanopore product brochure](https://store.nanoporetech.jp/sites/default/files/s3/literature/product-brochure.pdf), BR_1009(EN)_V5_30Nov2020, “Which RNA kit?” table, printed p. 15, lists this PCR-free kit, 100 ng poly(A) RNA input and optional Native Barcoding Expansion multiplexing.

## Reaction order

1. 🟢 Mix 100 ng poly(A) RNA, VNP and dNTPs. Incubate at 65 °C for 5 min, then snap-cool.
2. 🟢 Add the RT buffer, RNaseOUT and SSP strand-switching primer. Incubate for 2 min at 42 °C, add Maxima H Minus RT, then incubate 90 min at 42 °C and heat-inactivate for 5 min at 85 °C.
3. 🟢 Digest the RNA template with RiboShredder or RNase Cocktail Enzyme Mix at 37 °C for 10 min. Purify with 17 µL AMPure XP and two 70% ethanol washes, and elute in 20 µL water.
4. 🟢 Add PR2 and LongAmp Taq 2× Master Mix for one second-strand reaction. Incubate for 1 min at 94 °C, 1 min at 50 °C and 15 min at 65 °C. Purify with 40 µL AMPure XP and two 70% ethanol washes, and elute in 21 µL water.
5. 🟢 End-repair and dA-tail with NEBNext Ultra II End Prep for 5 min at 20 °C then 5 min at 65 °C. Purify with 60 µL AMPure XP and two 70% ethanol washes, and elute in 30 µL water. The manual also allows a separate start with 70–200 ng of prepared cDNA at this step.
6. 🟢 Add SQK-DCS109 Adapter Mix and NEB Blunt/TA Ligase Master Mix. Incubate for 10 min at room temperature. Purify with 40 µL AMPure XP, wash twice with Wash Buffer and elute in 25 µL Elution Buffer. Each pore entry begins at a motor-bearing cDNA end.
7. 🟢 For the [Rev L PromethION loading route](https://content.protocols.io/files/c2egbafcf.pdf#page=6), take 24 µL of eluate into 75 µL Sequencing Buffer and 51 µL Loading Beads. Load the 150 µL mixture through the inlet port of a primed flow cell.

## Sequence evidence

The first-copy hybrid in the drawing is a transient state in the same reaction as template switching. The SSP has already been added before reverse transcriptase. Rev L p. 2 specifies one incubation for copying and strand switching.

🟡 The vendor Rev L manual names VNP, SSP and PR2. Begik et al. print the 5′-phosphorylated VNP as {{= direct_cdna.vnp_sequence() }} in their DCS109-derived annealing method. The schematic uses that sequence as an inferred assignment to the Rev L VNP to show the oligo(dT):poly(A) duplex and the VNP-derived first-strand region. The complete input RNA and the VN-anchor pairing positions remain variable.

The conditional SSP interval comes from Bernard et al.’s published
*Caenorhabditis elegans* comparison, which distinguishes libraries made
with the kit-supplied SSP from replacement and no-SSP preparations. The
authors’ preprocessing notebook searches
`TTTCTGTTGGTGCTGATATTGCTGGG` at the transcript-oriented 5′ soft clip.
The schematic uses its 23-base handle as a conditional historical-kit
sequence and shows the complementary copy at the 3′ end of the first
cDNA. The adjoining GGG in the recognition motif supports an illustrative
C tract at the template-switch contact. A read motif cannot identify the
supplied G residues’ chemical modifications, exact length of the
native tract, or complete PR2 order. The shared kit name connects the
MinION comparison to the commercial workflow while leaving Rev L
PromethION stock equivalence inferred.
[Bernard preprocessing notebook, §4](https://github.com/FlorianBrnrd/elegans-trans-splicing/blob/053459e186b7229a786088fa7552613a5e7ab2b8/notebooks/pre-processing.ipynb)

Bernard’s Supplementary Fig. 3 notebook searches the transcript-oriented
3′ soft clip using a poly(A) window followed by
`GAAGATAGAGCGACAGGC`. The latter comprises the reverse complement of
the 18 bases next to the dT tract in the Begik VNP handle. This supports
that shared interval in a separate native comparison. It leaves the
full VNP ordering and kit-specific phosphorylation conditional.
[Bernard Supplementary Fig. 3 notebook, panel a](https://github.com/FlorianBrnrd/elegans-trans-splicing/blob/053459e186b7229a786088fa7552613a5e7ab2b8/notebooks/SupFig3_notebook.ipynb)

Oxford Nanopore’s September 2019 Pychopper recognition FASTA independently
lists the same 26-base SSP interval. Its VNP entry covers the complete
22-base handle and nine adjacent dT bases. The README identifies these
targets as the default read-classification primers for PCS109 and DCS109.
They support the period sequence windows. The full VNP dT tract and VN
anchor still come from the separate Begik preparation. The complete Rev L
primer orders and end modifications remain open.
[2019 Pychopper primer-recognition FASTA](https://github.com/nanoporetech/pychopper/blob/b72e7b013f2421dccab8ee556722b5ae317fb37b/pychopper/primer_data/cDNA_SSP_VNP.fas)

The authors' May 2024 Restrander DCS109 configuration independently
records the same 26-base SSP and 31-base VNP recognition targets.
It uses both targets for DCS109 and PCB109 read orientation. This is
evidence about the classifier's recognition windows. It leaves the
Rev L PR2, motor-bearing adapter and complete supplied oligo orders
open. [Restrander DCS109 configuration, commit c828514](https://raw.githubusercontent.com/mritchielab/restrander/c82851414b3c9471b44a5dcbc1ff1133db22936c/config/DCS109.json)

The successor SQK-LSK114 V14 guide prints its separately supplied PR2 as
`/5Phos/TTTCTGTTGGTGCTGATATTGC`. These 22 bases match the first
22 bases of the Bernard SSP-associated handle. Their reverse complement
matches the terminal 22 bases of the inferred first-strand SSP copy,
starting one base into that copied handle. The primer's 3′ end points
toward the transcript. The diagram shows that historical PR2 contact as
inferred. The remaining copied SSP base lies toward the transcript and
is copied during extension. The exact ordered Rev L stock and its 5′ modifications stay
open. The older commercial kit's adapter and opposite terminal assembly
also remain open.
[ONT V14 direct-cDNA primer table](https://nanoporetech.com/document/ligation-sequencing-v14-direct-cdna-sequencing)

The Rev L second-strand reaction uses PR2 and LongAmp in one tube. The
annealing and extension panels show successive states of that reaction.

## Retained cDNA and motor-facing junction

The Rev L manual puts PR2 and LongAmp in the same one-cycle second-strand reaction. The complementary strand copies the conditional VNP-containing first strand from the candidate PR2 contact. The occupied register of the supplied historical primer remains unverified. The retained duplex then enters the named E7546 end-preparation module. NEB documents 5′ phosphorylation and 3′ dA tailing for that component. The depicted reaction follows the timings in the historical ONT instructions. [Rev L pp. 3–4](https://content.protocols.io/files/c2egbafcf.pdf#page=3) · [NEB E7546 manual, v4.0, September 2022, p. 1](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7546.pdf?hash=EAA5E34C2B8E69F7C6C60E52A935C4A0&rev=20a490890ea84bd5b3d856ffb237ba8d#page=1)

The vendor’s historical DCS109 workflow artwork depicts a motor-bearing adapter at each end of the duplex. The adapter on the VNP side leads into the first cDNA strand and the adapter on the PR2 side leads into the complementary strand. The model pairs an adapter dT with the opposite cDNA strand’s dA at each joint. A VNP-side entry reads the first cDNA in the antisense orientation, approaching the transcript copy from the oligo(dT)-derived region. A PR2-side entry reads the second cDNA in the sense orientation, approaching the transcript from the strand-switch end. The sequence and continuity of the adapter partner arms and the first and last bases retained by base calling remain open. [Rev L p. 5](https://content.protocols.io/files/c2egbafcf.pdf#page=5) · [ONT Chemistry Technical Document, Direct cDNA Sequencing Kit](https://nanoporetech.com/document/chemistry-technical-document#direct-cdna-sequencing-kit) · [Historical SQK-DCS109 workflow artwork, v1](https://nanoporetech.com/api/assets/f/196663/d2a606a80c/2019_01_07_sqk_dcs109_workflow_v1-g4jzdb0pmrgkmvabouvye-3047d6747c69bf20de37e9c76169d02c.svg)

Displayed-strand scope (2026-12-20 repair of the sequencing-ends gate): the two drawn pore-entry strands begin at the adapter-donated dT of the ligation seam and run through the retained cDNA to its end-prep 3′ dA. Their 5′ side is labelled as the motor-bearing adapter strand with bases unassigned, because no inspected ONT document prints the Rev L Adapter Mix strands. The current Chemistry Technical Document (CHTD_500 v1 revAV, section 15) prints LA, NA and RA oligos for current kits only, and DCS109 is not listed there, so they are not applied to this kit. The 3′ dA end is drawn as the end-prep product; whether and how the adapter partner strand is joined to it is not documented for this kit and is not drawn. The known terminal bases are therefore the seam dT with the VNP or PR2 handle, and the dA after the copied SSP or VNP complement.

Rev L primes PromethION inlet port 1 with two 500 µL portions of
the Flush Buffer and Flush Tether mix. The prepared cDNA library then
enters through that same port in its Sequencing Buffer and Loading Beads
mixture. The priming fluid and library enter separately. After loading, Rev L
specifies sealing the inlet and waiting at least 10 minutes before initiating
sequencing. The loaded duplex carries the same adapter contacts into acquisition.
[Rev L p. 6](https://content.protocols.io/files/c2egbafcf.pdf#page=6)

### Matched supplied-SSP comparisons

Bernard’s Supplementary Table 2 reports pass/fail categories and 5′ feature
counts. Table 3 maps each named preparation to its deposited alignments.
For example, supplied-SSP run SSP_1 is SAMN27178168, with SRR18584063 for
genomic alignment and SRR18688508 for transcriptomic alignment. These two records describe alignments of the same experiment. The paper reports MinION
R9.4 and Guppy 2.3.7 with adapter trimming disabled. Supplementary Fig. 8
shows detected SSP motifs in the standard libraries. Figure 1 and Table 1
also report both sense and antisense orientations in the standard supplied-SSP
libraries, with a bias in this worm transcriptome. These alignments
corroborate the two entry orientations drawn by ONT. The complete
motor and partner strands and exact PromethION Rev L read bounds remain open.
[Bernard et al., Methods](https://doi.org/10.1038/s41467-023-36915-0) ·
[Supplementary Information, Tables 2–3](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-023-36915-0/MediaObjects/41467_2023_36915_MOESM1_ESM.pdf#page=14)

The native MinION protocol revision used by Bernard is unspecified. The
production diagram follows the archived PromethION Rev L document.
No deposited reads were sampled. Both complete physical readout
boundaries and the supplied PR2 order still require native evidence.

### Historical kit and revision comparisons

The 2021 DCS109 safety data sheet inventory names VNP, SSP, PR2 and Adapter Mix as separate packaged components. Its indexed composition section identifies the stocks by name and volume. The original PDF endpoint now returns HTTP 404. [Oxford Nanopore safety data sheet, composition](https://assets.ctfassets.net/obrbum38fjyj/ueQhdgC5OYGXNw5aDb3pX/b0592439fe1f72c51a64b924920f0418/SDS_-_SQK-DCS109.pdf#page=3)

The standard direct-cDNA comparison in Begik et al. uses the separately named DCS109 barcoded Rev C workflow for endogenous yeast RNA. Its Methods identify PR2 for second-strand synthesis and AMX after native barcode ligation and pooling on MinION. The study also prints oligos for its distinct FIRST-seq branch. Those orders leave the historical unbarcoded PromethION Rev L stock and both physical ends unassigned. [Begik et al., pp. 22–23](https://pmc-oa-opendata.s3.amazonaws.com/PMC13435471.1/PMC13435471.1.pdf#page=22)

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 The AMX top strand now starts with the `AATGT` bases of ONT's Dorado SQK-LSK109 front template (`AATGTACTTCGTTCAGTTACGTATTGCT`, class b: Dorado v0.7.0 `AdapterDetector.cpp` l.49 and the Dorado 2.1.0 custom-primer documentation), followed by the 22-nt arm and the 3′ dT; the 22-nt partner strand comes from the rear template. Drawn inferred for the study's R9-era kit (SQK-DCS109). Shown as the Adapter Mix stock state (duplex with dT end); the ligated strands keep the adapter in their 5′ labels because the readout end check requires matching duplex ends.

🔴 Still not published by ONT (class e): the motor protein and its loading, the leader and spacers 5′ of the drawn start, any modifications, and the partner strand's 3′ continuation or tether contact. The WO2018060740 SK007 patent adapter (class c) is not drawn as kit sequence. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
