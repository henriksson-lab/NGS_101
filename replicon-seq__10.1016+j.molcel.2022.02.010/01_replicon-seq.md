# Replicon-seq

Single-molecule mapping of replisome progression. Molecular Cell (2022), [doi:10.1016/j.molcel.2022.02.010](https://doi.org/10.1016/j.molcel.2022.02.010).

The native library route follows the published Method S1, steps 57–84. The associated manuscript PMC8995386 supports the mapping interpretation. The final main article, individual kit revisions and the occupied AMX contact remain open. [Published Method S1](https://ars.els-cdn.com/content/image/1-s2.0-S1097276522001150-mmc2.pdf)

🟢 This is fork-tethered Mcm4-MNase excision of BrdU-marked replicons, not an alternative mark-calling algorithm or a generic Nanopore platform substitution. Unlabelled parental DNA can also sequence; DNAscent filtering is computational. Main102 warns that MNase cleavage may influence nascent ends in unanticipated ways; there is no model of perfectly defined fork coordinates or guaranteed nascent-specific cleavage.

🟢 W303-derived yeast carries C-terminalMcm4-MNase separated by an8aa linker; an N-terminalCRISPR fusion route also exists and is not implicitly substituted. Cells growYPD25°C/OD6000.35;α-factor arrest2h45min uses hourly5/5/1µg/ml additions. BrdU400µg/ml is added30min before arrest ends. Wash3×prewarmedYPD and release30min25°C inYPD/400µg/mlBrdU.100mlculture is pelleted4000rpm1min, washed ice20mMEDTA/1mMEGTA, repelleted and frozen inliquidnitrogen.

🟢 Thaw10min onice in1mlEDTA/EGTA;10000g30s. Wash3×1mlSolutionA(15mMTrispH7.5/80mMKCl/0.1mMEGTA/proteaseinhibitor/spermidine/spermine). Resuspend570µlA30°C1min;add30µl2%digitonin30°C5min;ice2min. AddCaCl2to2mM and digest onice10seconds with already-cell-associatedMcm4-MNase, not an added freeMNase stock. Stop with610µl2×buffer(400mMNaCl/20mMEDTA/8mMEGTA), pellet10000g20s. The main explicitly says this cleavage component was adapted from Saleh2021 ChEC-seq,10.1007/978-1-0716-1597-3_16; this supports only that component and not inheritance of a ChEC whole library.

🟢 AddZymolyase100T5mg in250µl1Msorbitol/1mMEGTA/10mMβME/50mMTrispH7.5,30°C3min;wash2×Zymolyasebuffer then1×RNasebuffer. Resuspend500µlRNasebuffer,add10µlRNasecocktail37°C2h. AddSDS2%final/Chelex10050mg/ProteinaseK200µg,55°C1h. Two phenol-chloroform phase-lock extractions use gentleinversion/13000rpm5min and aqueouspourtransfer; the first aqueous phase feeds the second extraction. Only the second aqueous phase enters ethanol precipitation, followed by overnight resuspension in 40 µL water. RNA/protein digestion products remain until physical extraction; no implicit instantaneous purification.

## PCR fallback audit

The selected Replicon-seq route takes extracted yeast DNA through repair,
A-tailing and ligation-kit preparation before MinION loading. The author
manuscript describes no amplification on this route. The PCR fallback had
no caller in the graph and has been removed. The current Oxford Nanopore
SQK-LSK110 guide independently describes a PCR-free genomic-DNA workflow.
Its 2026 revision serves as corroboration of the workflow class. The study's
historical guide revisions, ligation adapter and full end geometry remain open.
[Replicon-seq article](https://doi.org/10.1016/j.molcel.2022.02.010)
[Oxford Nanopore SQK-LSK110 guide](https://nanoporetech.com/document/genomic-dna-by-ligation-sqk-lsk110/)

## DNA end preparation

Published Method S1 describes combined repair and end preparation, followed by a water eluate from the first bead cleanup. That eluate feeds ligation. The second cleanup uses Long Fragment Buffer and a separate elution buffer. The associated manuscript describes a separate room-temperature tailing incubation. The open workflow follows Method S1 and shows the inferred blunt and dA-tailed states of the same preparation. The applied kit revision, adapter strands and occupied junction remain open.

## Native DNA loading and acquisition

Method S1 reserves an independent Qubit aliquot before the MinION loading allocation. The WT-rep1 archive GSM5825646 / SRR17666139 stores one variable-length read per spot. The authors assign the ends of an intact nascent replicon to lagging-strand synthesis and leading-strand synthesis at sister forks. Unlabelled DNA also enters the library. DNAscent selects nascent molecules computationally after sequencing. The run-to-kit and occupied adapter assignments remain open. [WT-rep1 archive](https://www.ncbi.nlm.nih.gov/sra/SRR17666139) · [Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC8995386/)

### Scope of the native review

The [defining Molecular Cell paper](https://www.sciencedirect.com/science/article/pii/S1097276522001150) reports a yeast assay. Its human references provide replication context. No human preparation or dataset was identified in the defining source, so the private model follows the yeast library.

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 The AMX top strand now starts with the `AATGT` bases of ONT's Dorado SQK-LSK109 front template (`AATGTACTTCGTTCAGTTACGTATTGCT`, class b: Dorado v0.7.0 `AdapterDetector.cpp` l.49 and the Dorado 2.1.0 custom-primer documentation), followed by the 22-nt arm and the 3′ dT; the 22-nt partner strand comes from the rear template. Drawn inferred for the study's R9-era kit (SQK-LSK109). Applied to the adapter stock state (disabled page).

🔴 Still not published by ONT (class e): the motor protein and its loading, the leader and spacers 5′ of the drawn start, any modifications, and the partner strand's 3′ continuation or tether contact. The WO2018060740 SK007 patent adapter (class c) is not drawn as kit sequence. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
