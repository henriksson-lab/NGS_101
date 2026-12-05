# SLAM-seq

## 1. What it is

SLAM-seq labels newly synthesized RNA with 4-thiouridine and converts the label into a sequencing-detectable base substitution through thiol alkylation.

## 2. Authoritative source

🟢 Herzog et al., *Thiol-linked alkylation of RNA to assess expression dynamics*, Nature Methods (2017), DOI `10.1038/nmeth.4435`.

🟢 Ameres, Herzog and Reichholf, [*Thiol-linked alkylation for the metabolic sequencing of RNA (SLAMseq)*](https://doi.org/10.1038/protex.2017.105), Protocol Exchange (2017), original authored six-page PDF in the [Research Square archive](https://assets-eu.researchsquare.com/files/nprot-6257/v1/8bc3034f-b1da-42a1-a3bb-5446016a9efc.pdf), pp. 2–5. Its separately linked Tables 1–4 are not in that PDF and remain unavailable.

## 3. Construct-changing operations

🟢 Iodoacetamide alkylates 4-thiouridine. Reverse transcription across the modified base generates characteristic T-to-C mismatches; the downstream RNA library method is otherwise conventional.

## 4. Chemistry and library endpoint

🟢 The paper reports standard alkylation as 10 mM iodoacetamide in 50% DMSO and 50 mM sodium phosphate, pH 8, for 15 min at 50 °C, followed by DTT quenching. IAA attaches a carboxyamidomethyl group to s4U.

🟢 Reverse transcription of alkylated s4U produces the diagnostic T-to-C readout. The defining mRNA experiment used the Lexogen QuantSeq 3′ mRNA library kit and Illumina single-read sequencing.

🟢 The authors' detailed Protocol Exchange PDF specifies Lexogen QuantSeq 3′ mRNA-Seq Library Kit for Illumina, catalog 015 (p. 2), identifies the **FWD** kit (p. 4), and recommends HiSeq 2500 single-read 100 (SR100) mode (pp. 4–5). It describes 100 µM s4U for the tested mESC setting, DTT during RNA isolation, and IAA treatment for 15 min at 50 °C followed by DTT quenching. Table 4, the full IAA reaction setup, is linked separately and has not been checked; the paper's own 10 mM IAA recipe above remains the source for that concentration.

🟡 Native QuantSeq kit adapter strands, index allocation and sequencing-primer landing remain unassigned in the current model. The earlier inferred single-index TruSeq shell has been removed; a version-matched vendor original remains an open source target.

🟢 Supplementary Table 3 does print the oligos for the **separate synthetic let-7 primer-extension control**: RT primer `GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT`, Solexa_PCR_fwd `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT`, and Solexa_IDX_rev `CAAGCAGAAGACGGCATACGAGATNNNNNNGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT` (`N6` is the index in the table). The same table identifies adapter-flanked synthetic let-7 and its s4U-containing counterpart for that control. These oligos substantiate the control-library construction; they do **not** resolve the QuantSeq kit oligos used for the defining transcriptome experiment.

## Bounded curation round 4 (2026-10-16)

Inspected: Published PMC5712218 JATS100–138, carboxyamidomethylation, SLAM-seq in mESCs and RNA library preparation.

Added DTT quench to alkylation transition. Corrected acquisition explanation to study SR50 with SR100 for Fig3 transcriptional-output measurements, distinct from later protocol recommendations; no universal run silently assigned.

Deferred: Published linked ProtocolExchange version, original QuantSeq kit primers and end geometry, RNA precipitation/total RNA mixture states and selected library run. This pass does not establish a complete source review or publication-wide absence.

## Native graph migration, batch 5 (2026-10-18)

Inspected: Published PMC5712218 JATS Online Methods100–138: Carboxyamidomethylation; SLAM-seq in mESCs; RNA library preparation.

Added total-RNA extraction with DTT, mixed labelled/unlabelled RNA retention, excess-DTT quench and ethanol precipitation before QuantSeq. Physical IAA-s4U RNA and first-strand G/A are distinguished from RNA-sense C/T readout, with conversion yield unassigned. Removed inferred generic TruSeq single-index shell and all standard sequencing sites. Native kit-end roles remain explicit. A source boundary follows verified RT: native second-strand/PCR order is unassigned until a version-matched guide is read; the prior speculative internal route has been removed. SR50 versus Fig.3 SR100 is source-qualified.

Deferred: Version-matched QuantSeq guide and native internal primer/end geometry; internal second-strand/PCR route is not reconstructed from kit name alone.; Previously linked authored ProtocolExchange PDF/tables and synthetic-control oligos were not newly read in this pass; historical reviews preserved. This capped pass is not a complete source review and does not accept publication-wide absence.

## QuantSeq FWD first-strand pairing

The 2017 Protocol Exchange original names QuantSeq FWD catalog 015. Lexogen's June 2018 FWD trial-kit manual describes a 5′ Illumina-compatible handle on the oligo(dT) RT primer (printed p. 4). The workflow shows the documented poly(A)/oligo(dT) pairing as a short local window and leaves the full lengths and handle sequence open. The same manual describes RNA removal, random-primed second-strand synthesis, magnetic-bead purification, and i7 indexing. Its exact revision and index layout remain unverified for the original study, so the 2018 values are not copied into the 2017 route. [Lexogen FWD trial-kit manual, section 3 and Appendix D](https://www.lexogen.com/wp-content/uploads/2019/12/015IM046V0140_QuantSeq-FWD_2018-06-11.pdf)

## Total RNA recovery before alkylation

The published mESC Methods (PMC5712218 JATS line 134) describe
TRIzol extraction followed by isopropanol precipitation with
0.1 mM DTT and resuspension in 1 mM DTT. The schematic shows
the extracted RNA fraction and precipitated pellet separately.
Both pulse-labelled and unlabelled RNA proceed to alkylation.
The later ethanol precipitation follows the separate DTT quench.

## QuantSeq FWD library construction after reverse transcription

The authors’ 2017 Protocol Exchange procedure identifies QuantSeq FWD
catalog 015. Lexogen’s 2017 guide orders RNA removal, random-primed
second-strand synthesis, magnetic-bead purification, i7-indexing PCR,
and a final bead cleanup. The graph now shows those steps separately.
The guide documents changes to RNA-removal reagents and purification
volumes over prior versions. Exact study stock formulation, i5 use,
primer orders and index assignments remain open.
[Authors’ Protocol Exchange procedure](https://doi.org/10.1038/protex.2017.105) · [Lexogen 015UG009V0220](https://www.lexogen.com/wp-content/uploads/2017/02/015UG009V0220_QuantSeq-Illumina.pdf)
