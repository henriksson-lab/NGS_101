# MASD-seq — selected Appendix cfDNA preparation

Defining publication: [Methyltransferase-assisted single duplex sequencing for detecting circulating tumor DNA](https://doi.org/10.1038/s44321-026-00509-2), 2026.

This is a source-qualified private partial model. Published main90/96–100/298–310, Appendix PartI126–502(printed14–20), and the original TableEV1 workbook were inspected. Three-original combined-reader cap is closed; the peer-review file and data-only workbooks were not opened. Mandatory primer scraping returned source pointers, followed against these originals. Full cfDNA product paths, conversion yields and read landing are not validated or publicly promoted.

🟢 The selected input is20ng extracted plasma cfDNA. Tissue MspI-RRS, WGS and the separate bisulfite comparison remain distinct preparations. MspI-RRS's CIP/ddGTP/end-repair/VAHTS-UMI recipe is not inherited into MASD-seq.

🟢 Appendix PartI uses one50µl reaction containing42µl cfDNA,5µl10×rCutSmart,1µl8mMSAM,1µlMspI100U/µl and1µlM.SssI20U/µl at37°C1h. Restriction and CpG methylation occur together, not in an invented sequential intermediate. The intended CpG methylation protects CpGs during conversion, and overwrites original CpG methylation information. Incomplete digestion/methylation remains possible.150µlAMPure cleanup and two200µl70%ethanol washes give41µl eluate;40.5µl enters ligation, with the remainder explicit.

🟢 Selected Appendix hairpin ordering:

```
5'-p-CGGCCGCAGTCDDDD/Int Biotin dT/DDDDGACTGCGGC-3'
```

TableEV1 lists this same ordering and a second `CGGCCGCTCAG...CTGAGCGGC` hairpin variant; the selected Appendix explicitly uses the former. D denotesA/G/T, not unrestrictedN. Eight random positions flank the internal biotin-dT and have source UMI meaning. Main310 records a4-base computational UMI tag when available; its complete correspondence to the eight source random positions remains unassigned. No random bases are complemented by eye.

🟡 Local fold is computed from that whole source ordering: the two terminal arms contain an exactly complementary9bp stem, a9nt D4–biotin-dT–D4 loop and a2nt5′CG cohesive interface. The paired-end Scene is a local view of two arms of the same covalent oligo; the complete ordering is retained separately. The fold can pair; no thermodynamic occupancy or homogeneous folding is predicted.

🟢 Whole Y-strand orderings:

```
5'-ACACTCTTTCCCTACACGACGCTCTTCCGATCT*G-3'
5'-p-CGCAGATCGGAAGAGCACACGTCTGAACTCCAGTC-3'
```

The top strand has the stated terminal phosphorothioate; the bottom strand has5′phosphate. Appendix says all adapter Cs are methylation-modified. TableEV1's original rich-text runs mark body Cs in red and the initial bottomCGC in blue as part of the reconstituted NotI site. Blue is a recognition-site annotation and does not establish that those Cs are unmodified. The selected model follows Appendix's all-C instruction and retains this annotation scope.

🟡 Exact source Y orderings compute a14bp terminal stem with unpaired fork arms and a bottom-strand5′CG interface. Both adapter interfaces are compatible with the MspI5′CG end derived from its source C|CGG cut. This narrow known cohesive geometry is modeled; entire sealed fragment sequences, ligation alternatives and their proportions remain unassembled.

**Published main/Appendix differences are not silently repaired:**

| Component | Main source | Appendix selected here |
| --- | --- | --- |
| Methylation order | Fig1caption96 puts methylation after hairpin ligation | Methods298/Results98 and Appendix PartI perform concurrent methylation/digestion before ligation |
| Ligase amount | Main298:2000U |2µl at2000U/µl, i.e.4000U |
| Ligation duration | Main298:1h at20°C |30min at20°C, then65°C10min |
| Formamide elution | Main300:10µl |20µl,65°C5min |
| Deamination MgCl2 | Main300:5µM |3.5µl100mM stock in70µl, i.e.5mM |

The Appendix protocol supplies the selected operational values because it is the explicit step-by-step preparation. The source discrepancies remain unresolved. Appendix's DEA buffer is literally labeled1× while7µl is used in70µl; no corrected stock strength is invented. Post-NotI150µl beads are also retained literally instead of recalculating a3× volume from51µl.

🟢 In the selected50µl ligation, hairpin8ng and Y-adapter4ng are source-ready stocks. Their preparation products feed ligation once, with no new free strands added again. NotI20U37°C15min cuts adapter-dimer classes; physical cleanup follows, rather than declaring all dimers destroyed. Elute40µl after150µlAMPure.

🟢 Capture uses MyOne StreptavidinC1(typically10µl), washed three times and resuspended40µl2×wash buffer before40µlDNA addition. Bind15min at room temperature; the noncaptured supernatant is explicitly discarded, then retained beads are washed three times with200µl1×buffer.95%formamide/10mMEDTA(pH8.2),65°C5min releases DNA into transferred supernatant. This is not a covalent biotin-cleavage reaction. Residual bead-associated DNA remains an unresolved physical fraction.60µlAMPure cleanup gives28µl eluate, of which27µl enters protection.

🟢 EM-seqE7125 oxidation/protection uses the declared45µl mixture plus5µl freshly diluted1:1000Fe active reagent,37°C1h, then1µlstop reagent37°C30min. The source describes TET2 oxidation and beta-glucosyltransferase protection; exact kit component identities are not imported from another protocol.150µlAMPure yields54µl;53.55µl enters the70µl APOBEC/UvrD reaction. Appendix uses1.75µl100mMATP,3.5µl100mMMgCl2,1µlAPOBEC mix,2.5µlUvrD(20µg/ml,50ng) and0.7µlBSA,37°C90min. Its separate initial denaturation step is omitted. Helical strand separation and C→chemicalU conversion occur together while successfully ligated original strands remain covalently linked.

🟢210µlAMPure yields23.5µl;22.5µl enters50µlPCR with25µlKAPAHiFiHotStartUracilPlusKK2802 and2.5µlUDI primer mix. Source forward/reverse complete fixed arms and two8nt sample-index windows are modeled, with actual index values unassigned. PCR98°C1min;14cycles98°C20s/65°C30s/72°C30s;72°C1min. Final60µlAMPure yields25µl. Qubit/fragment-analyzer QC is separate from production. NovaSeqXPlus uses150bp paired-end reads. Chemical U versus the reported DNA T base is explicitly distinguished; the graph does not predict a duplex error rate or correction of all transition classes.

Main90 explicitly describes modification from five-letter sequencing(10.1038/s41587-022-01652-0), and main98 scopes inheritance to its UvrD-assisted EM-seq component while changing original-strand linkage and adapters. That method is currently only a queued candidate, so no imported constructor or registered-parent link is manufactured. CODEC is a comparison, not an asserted ancestor. Historical kits and remaining geometry are unreviewed, not confirmed absent.


## Indexed PCR on the converted Y–hairpin molecule

The published Appendix, pp. 15–16 and 19–20, prints both methylated Y-adapter
strands and both UDI primers (SEQ ID NOs. 5–6). A representative substrate is
one covalent strand through the two original genomic arms and the intervening
hairpin. The native biotin-bearing molecule stays in the PCR tube. Its daughter
copies the loop bases and both original arms without transferring the biotin
modification. Genomic sequence and chemical uracil positions remain unassigned.

The first reverse UDI extension has a 31-base footprint at the Y-bottom
3′ end. The reverse primer also contributes its P7 and i7 sequences and the two
additional bases outside this footprint. The forward UDI then pairs across
33 bases on the copy of the Y-top arm. The two early copies are shown within
the same physical 14-cycle reaction. The mature duplex has both inward-facing
sites. No sample-specific UDI words, conversion efficiency or yield are assigned.

## Recovered library and acquired reads

The representative indexed duplex remains visible through the final
AMPure cleanup, analytical split and loading. The published cfDNA
Methods specify paired-end 150-base NovaSeq X Plus reads. The model
declares both lengths, with acquired index cycles and native
sequencing-primer contacts still open.
[Published MASD-seq library Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13658776/)

The published supplemental protocol, Part I §7, calls for separate Qubit dsDNA HS quantification and fragment-size assessment. The graph allocates analytical aliquots for both and retains the production library for sequencing. The cited size range is an expected QC profile.

## Full Appendix and delegated deamination review (2026-12-20)

Reread the published Methods (main 90–100 and 296–312) and Appendix Part I
in full: Sample Collection and Plasma Processing and §§1–7 (printed
pp. 14–21). Every graph input and step now has its Appendix section recorded.

The Methods say that processing after capture “followed the UvrD
helicase-assisted EM-seq protocol of five-letter seq”. The delegated
original is Füllgrabe et al. 2023 (10.1038/s41587-022-01652-0,
PMC10567558), Methods, five-letter seq library preparation. Its
deamination uses 70 µL with 1.75 µL 100 mM ATP, 3.5 µL 100 mM MgCl₂,
APOBEC3A and 2.5 µL UvrD at 37 °C for 1.5 h. MASD-seq repeats this
pattern with the NEBNext E7125 module and NEB UvrD (M1202S). The
delegate supports the Appendix 5 mM MgCl₂ value over the main-text
5 µM. Its own TET2 reagents, adapters and PCR are not used here.

The four main-text/Appendix differences in the table above are now
declared as source discrepancies on the page and in the central
register. The model uses the Appendix values.

🟡 The readout draws TruSeq Read 1 and Read 2 contacts, inferred from
the TruSeq arms printed in the Y adapter and UDI primers (standard
vendor chemistry). The index cycles are not reported and are shown
as unassigned.
