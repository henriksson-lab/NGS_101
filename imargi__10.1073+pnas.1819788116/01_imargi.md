# iMARGI — research notes

## Sequencing boundaries of the retained contact duplex

The selected route follows the dedicated iMARGI procedure for the
endogenous HEK/HFF contact library. Its MinElute purification and
250–1000 bp gel selection are the 2019 detailed-protocol workup.
The earlier MARGI procedure cited by the defining paper instead uses
AMPure and 200–2000 bp. Both sources use the E7335S universal and
indexed primer family downstream of the split linker.
[Yan et al., Materials and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6386723/) ·
[Wu et al., steps 103–114](https://pmc.ncbi.nlm.nih.gov/articles/PMC7314528/) ·
[Sridhar et al., Document S1](https://ars.els-cdn.com/content/image/1-s2.0-S0960982217300118-mmc1.pdf)

After the BamHI cut, the Index primer anneals on one half of the original
linker and supplies the P7 and six-base index region. The Universal
primer uses the opposite half on the first Index copy, supplying P5.
Further copying makes the duplex retained through PCR purification, gel
selection and recovery. The open readout uses this same duplex. In
the representative AluI-cut class, the genomic strand has `AG` before
the added dA. The index-primer-defined arm extends across that dA
position. Read 2 therefore starts with the reverse complement of
the remaining `AG`, giving the expected `CT` at the genomic boundary.
Read 1 starts with the two random linker bases before the cDNA interval.
The defining analysis trims the two random bases and filters genomic
mates for `CT`. The paper reports 2 × 100 cycles on HiSeq 4000.
The read contacts are inferred from the source PCR orders. Neither Yan et al.
nor Wu et al. report which NEBNext E7335 six-base index each library
used or the index-read cycles.
[Yan et al., Results and Materials and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6386723/) ·
[Wu et al., oligos and steps 114–115](https://pmc.ncbi.nlm.nih.gov/articles/PMC7314528/)

The detailed preparation elutes 25 µL of BamHI-linearized DNA.
Separate 5 µL allocations enter the pilot and production PCRs.
The recorded route leaves the fate of the remaining 15 µL open.
[Wu et al., steps 103–107](https://pmc.ncbi.nlm.nih.gov/articles/PMC7314528/)

## Sources read

- 🟢 Yan et al. 2019, DOI `10.1073/pnas.1819788116`, PMC full text and supplement.
- 🟢 Wu et al. 2019, DOI `10.1038/s41596-019-0229-4`, PMC detailed protocol, especially the “iMARGI linkers and library PCR primers” section and Fig. 1.
- 🟢 Sridhar et al. 2017, DOI `10.1016/j.cub.2017.01.011`, original MARGI author manuscript and publisher Document S1 Supplemental Experimental Procedures (`1-s2.0-S0960982217300118-mmc1.pdf.txt`, lines 178–325). Two independent readers checked the original and linked supplement; the checklist is in `catalogue/source_reviews/`.

## Published citation discrepancy

🟢 Yan et al. 2019 reference 10 points to DOI `10.1016/j.cub.2017.01.068` for Sridhar et al.'s MARGI method. [PubMed's record for that DOI](https://pubmed.ncbi.nlm.nih.gov/28222283/) identifies it as an erratum to the [original method article](https://pmc.ncbi.nlm.nih.gov/articles/PMC5319903/), DOI `10.1016/j.cub.2017.01.011`. The model uses the iMARGI oligos printed by Wu et al. 2019. The recovered MARGI supplement prints the inherited linker bases and processing steps.

🟢 **Linker modification varies across source versions.** Sridhar et al. 2017 original
Document S1, lines 204–215, prints the top oligo ending
`...TCCGA/BiodT/CT`, with no phosphorothioate `*` mark. Wu et al. 2019
detailed iMARGI protocol, JATS lines 275–285, prints
`...TCC*GA/iBiodT/CT` and explicitly defines `C*` as phosphorothioated C.
The unmodified base order agrees. The model follows the later iMARGI-specific
ordering string, including `C*`; the 2019 PNAS paper's “same linker sequence”
statement does not resolve whether its actual linker included this modification.
The two biotin spellings both denote internal biotin-dT, but direct identity of
the ordered oligos is not established by the printed sources.

🟢 Wu et al. 2019 detailed protocol, extracted JATS lines 395–397, labels a stock
“10 mM dATP” but says to dilute **ATP** to prepare it. Its dA-tailing reaction
table at lines 673–685 instead calls for **10 mM dATP**, and Yan et al. 2019
Methods line 203 also specifies dATP for Klenow dA-tailing. The ATP wording in
the stock recipe appears to be a publication error. The model uses a genomic
3′-dA tail, supported by the reaction table and original paper; no numeric
stock preparation is modeled. The actual reagent placed in the published
experiment cannot be independently verified from these texts.

## Construct path

🟢 iMARGI improves MARGI by performing the linker ligations in situ. Fragmented chromatin RNA is joined to one end of an annealed bivalent linker, and the linker’s DNA end is joined to nearby restriction-cut genomic DNA. Reverse transcription converts the RNA side, and paired-end sequencing reports RNA and DNA partners on opposite sides of the bridge.

## Exact published structural oligos

🟢 The detailed protocol prints both linker strands, the BamHI cut oligo and the PCR pair verbatim:

- Linker top: `5′-/Phos/NNAGATCGGAAGAGCGTCGTGTAGGGAGGATCCGTTCAGACGTGTGCTCTTCC*GA/iBiodT/CT-3′`. `NN` reduces RNA-ligation sequence bias; the source defines `C*` as a phosphorothioated C and `/iBiodT/` as internal biotin-dT.
- Linker bottom: `5′-/Phos/GATCGGAAGAGCACACGTCTGAACGGATCCTCCCTACACGACGCTCT-3′`.
- BamHI cut oligo: `5′-TCGTGTAGGGAGGATCCGTTCAGACGTGTGCTCT/3InvdT/-3′`.
- NEBNext universal PCR: `5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATC*T-3′`.
- NEBNext index PCR: `5′-CAAGCAGAAGACGGCATACGAGAT[6 bp barcode]GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC-S-T-3′`, retaining the protocol's printed terminal `-S-T` notation.

🟢 The top strand is 5′ adenylated after synthesis and annealed to the bottom strand. The bottom linker strand itself primes first-strand cDNA synthesis; the prior model's separate RT primer was unsupported and is removed. The cDNA is circularized, annealed to the cut oligo, and digested at the linker BamHI site. The split linker halves then serve as PCR landing sites. The run is paired-end 100 cycles. 🔴 The exact six-base sample-index member used in each library is not specified here; the source prints only a degenerate index slot. The open route shows the strand-resolved post-BamHI intermediate and subsequent PCR copying.

🟢 The DNA-side ligation is a cohesive-end reaction, not an undisclosed end:
the detailed iMARGI protocol lines 101–103 specifies dA-tailing and sticky-end
ligation, and its printed linker strands at lines 273–285 pair for 47 bases,
leaving a terminal 3′-T on the top strand. The original MARGI Fig. 1 text
likewise says the linker 3′-T joins the DNA 3′-A tail. The model now draws
these complementary one-base ends; it does not infer the downstream BamHI
product junction from this ligation view.

## Reaction order and read layout (bounded pass 2026-10-17, round 11)

🟢 Yan et al. 2019 Methods (PMC JATS lines 197–207) and Wu et al. 2019 Procedure
(JATS lines 900–1240, Steps 66–114) give this order, now declared step by step in
the protocol graph:

1. AluI chromatin digestion overnight in SDS-permeabilized, Triton-quenched nuclei; RNase I (1:10, 3 min, 37 °C) RNA fragmentation.
2. T4 PNK in pH 6.5 phosphatase buffer converts RNA 3′ phosphates to 3′-OH; Klenow exo− with 0.1 mM dATP adds a genomic 3′-dA.
3. In situ RNA–linker ligation with T4 RNA ligase 2 truncated KQ and 20% PEG 8000 (22 °C 6 h, 16 °C overnight); five washes remove excess free linker.
4. In situ DNA proximity ligation with T4 DNA ligase in 2 mL.
5. Proteinase K/SDS cross-link reversal at 65 °C, phenol:chloroform extraction and ethanol precipitation.
6. Exonuclease I then T4 DNA polymerase (dATP + dGTP, 12 °C) remove biotin from linkers not ligated to DNA.
7. MyOne Streptavidin C1 capture with seven 4 M NaCl high-salt washes.
8. On-bead SuperScript III RT (50 °C) primed by the linker bottom strand; T4 PNK + ATP 5′ phosphorylation on beads.
9. 0.1 M NaOH releases the cDNA-containing strand; 98 °C 20 min hydrolyses RNA; neutralization and SILANE purification.
10. CircLigase circularization (60 °C 4 h), Cut_oligo annealing, BamHI relinearization, SILANE purification.
11. NEBNext High-Fidelity 2× PCR with the Universal and Index primers (12 cycles in the authors' experiments); Wu et al. Steps 108–111 specify MinElute PCR purification, excision of the 250–1000 bp interval from a 2% agarose E-gel, and DNA recovery from the excised gel with MinElute Gel Extraction. Sridhar et al. Document S1, “Sequencing Library Generation,” describes AMPure selection of 200–2000 bp for the precursor MARGI method. The gel workup shown follows the dedicated iMARGI protocol.
12. Paired-end 100-cycle sequencing on HiSeq 4000.

🟢 Read 1 is the RNA end and Read 2 the DNA end (Yan et al. Methods line 207).
The first two Read 1 bases are the linker `NN` and are trimmed; read pairs whose
Read 2 does not start with AluI-derived `CT` are filtered (line 213). 🟡 The
compact final-library view remains inferred; the strand-resolved post-BamHI
junction is not drawn.

🟢 **Within-source reagent-name discrepancy.** Wu et al. 2019 Step 104 (JATS
line 1159) names “2× NEBNext HC PCR Master Mix” for the pilot PCR, while
Step 106 and the reagent list (line 259) name NEBNext High-Fidelity 2× PCR
Master Mix (M0541S). The model uses the High-Fidelity mix; “HC” appears to be
a typo, but no other source resolves it.

Not inspected in this capped pass: the MARGI Document S1 library steps were not
re-read against the round-11 graph (prior passes record lines 178–325); the
iMARGI_methods GitHub pipeline; the per-library NEBNext E7335 index member (not reported by Yan et al. or Wu et al.).


## Native graph migration — 2026-10-18 batch10

Sources read (three originals, capped pass): Published PNAS PMC6386723 Methods199–207 and PE100 Results81; linked Wu2019 NatProtocols PMC7314528 original JATS concept101–103, enzyme/oligo191–203/273–300, Procedure73–107 approximately938–1195; original Sridhar2017 author-manuscriptPDF opening identity only (not chemistry reread).

Local modified bivalent linker and source-specific graph replace interaction_capture/multibranch recipes. OriginalTOP5P→App activation boundary and asymmetric annealing are explicit. Original PS/internalbiotin and additional blocked Cut_oligo invertedT are distinguished from copies. Source dA/T ligation, biotin removal, capture/washes, on-beadRT,5′PNK/washes, NaOH release, RNA hydrolysis/SILANE, SS circularization, validated localCut duplex/BamHI, postdigest SILANE and pilot/final PCR are ordered. Actual releasedSS retains copied8nt RNA-side linker tail and NN ligationbias (notUMI); BamHI-relinearizedSS is actual PCR substrate. Pilot5µl and variable finalcyclechoice replace unsupported fixed12. Possible original/copy/uncircularized/offproduct classes remain unresolved except actual physical recoveries.

Remaining scope: Detailed activation conditions not reread; positiveMthRNA ligase/activation operation has bounded conditions. Full native global fold, first-cycle PCR landing/endpoint assembly and selected E7335 six-base member/index acquisition remain unassigned. Original MARGI DocumentS1 modification comparison is retained historical evidence, not freshly read chemistry in this pass. Published citation, dATP/ATP and HC/HF notices preserved; no source-absence conclusion or status upgrade.

Verification: 4 modified-original oligo transcription checks;27graphsteps;33unresolved/0contradictory; page/pairing/schema pass; linked-source locator guard pending parent integration. No missing-information acceptance follows from this pass.


## Primer landing on the BamHI-relinearized strand

Wu et al. Fig. 1d assigns the 5′ half-linker to the Universal-primer
sequence and the 3′ half-linker to the complementary Index-primer
site. 🟡 The source oligos give a 25-base Index-primer footprint on
the actual single-stranded contact molecule, including the source
genomic dA immediately before the 3′ half-linker. The Universal
primer's 25-base footprint becomes complementary after the Index
primer copies that strand. The model traces these products into a
representative completed duplex, followed by inward amplification.
These are consecutive synthesis events within the same pilot or
production PCR. The two reactions remain separate aliquots. The
six-base index member, acquired index cycles and off-target
population remain unassigned.

## Linker activation and handoff to the two ligations

The published detailed iMARGI procedure prepares the top strand by
ATP-dependent Mth RNA ligase adenylation, heat-inactivates the enzyme,
anneals the phosphorylated bottom strand and recovers the duplex by
SILANE cleanup. The earlier MARGI procedure supports the same preparation
order. The graph takes the recovered linker into RNA ligation. After the
unbound linker washes, the RNA-linked 3′ dT end travels with the retained
nuclei into DNA ligation. Its RNA-side junction is already sealed at that
point. Recovery and occupied junctions remain unassigned.

The pilot PCR products are assessed separately to select the lowest useful cycle count. The diagram shows the precast 1% E-gel option and records that the detailed protocol also permits Bioanalyzer sizing. The production library uses separate DNA, with one fewer cycle than the pilot optimum in the described workflow. [Wu et al., steps 104–107](https://pmc.ncbi.nlm.nih.gov/articles/PMC7314528/)
