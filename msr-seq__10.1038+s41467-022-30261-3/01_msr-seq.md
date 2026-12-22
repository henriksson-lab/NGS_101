# MSR-seq — source-qualified partial preparation

[Defining paper](https://doi.org/10.1038/s41467-022-30261-3), *A multiplex platform for small RNA sequencing elucidates multifaceted tRNA stress response and translational regulation*.

Three published originals inspected: PMC9072684 main49–65/165–203/301 and actualFig1p3, SI1Figure1 controls, and actualData5 MOESM8 oligo workbook. This is a private partial model, not complete reaction or source-absence review.

🟢 The capture-hairpin oligo (CHO) contains5′phosphate/rA, a sample barcode, internal biotin-dT, an embedded hairpin primer-binding site and3′rU/phosphate. Initial RNA3′ligation/barcoding is followed by streptavidin capture and optional pooling. CIP exposes the hairpin3′OH for on-bead self-primedRT; RNaseH removesRNA. Periodate blocks the unextendedCHO's terminalrU while DNA-ended extendedcDNA survives as a second-ligation substrate. SourceFig1d/SI1d explicitly test deoxy-ended ligation. The physical retained-hairpin/bead route differs from free-adapter/circle preparations; sample count or stress panels alone are not methods.

🟢 Select standard deacylated totalRNA, not β-elimination/CMC/AlkB:100mMTris9/37°C30min, neutralize180mMNaOAc4.8 and select ethanol cleanup. Up to1µgRNA in50µl firstligation:1UµlRnl1,buffer,15%PEG8000,50µMATP,1mMhexaamminecobaltchloride,5%DMSO,1µMCHO;16°C12+h. Add equal water; source12µlC1 per50pmolCHO example/15minRT, remove supernatant/highsalt+low-saltwash. Pool individually barcoded retained beads when selected; no invented common precursor or volume/equimolar rule.

🟢 CIP50µl.04Uµl/10mMMg/.5mMZn/20mMHEPES7.3 at37°C30min, wash/resuspend20µl. Add5µlSSIVVILO5×master to25µl,55°C10min (overnight35°C alternative not merged), wash. RNaseH50µl.4Uµl/37°C15min, wash/resuspend40µl. Add10µl250mMperiodate/.5MNaOAc5,RT30min;167mMribosequench5min;wash. Secondligation50µl2UµlRnl1/2µML2/25%PEG/50µMATP/7.5%DMSO/1mMcobaltRT12+h;dilute50µlwater/wash/resuspend6µl peroriginalsample. Stored4°C/−20°C alternatives need not be actual fate of the selected trace.

🟢 Use5–10% of bead slurry in50µlQ5PCR (.02Uµl,buffer,.2mMdNTP,.5µMindexprimer/.5µMmultiplexprimer),9–15cycles98°C10s55°C15s72°C20s. ZymoDNAcleanup,10%nativeTBEgel desiredsize,crush/500mMNaOAc5/overnight/ethanol. SourceHiSeq/NextSeqpaired-end baseline read lengths unassigned; do not import the100bp CMC-specific run into all tRNA libraries. PCR products are off-bead; actual residual beads and selected library pool/loading stocks remain separate.

🟢 Data5 provides separate read1/read2 and3nt/4ntCHO families and warns its indexedPCR fullbodies differ from commercial IlluminaRPLprimers. A selected source-provided reference family/order is not proof of the exact study sample pairing. Preserve5′rA, internalbiotin-dT nucleotide,3′rU/3P, and secondadapter terminalddC nucleotide. Data5 describes L2N6 as diversity; main315 calls it UMI specifically in the CMC read-processing context. BaselineN6 meaning remains scoped rather than automatically assigning a molecule-UMI. SampleCHO4nt and PCR6nt indexes have distinct structured meanings. All full product/hairpin occupancy/RT-/ligation yields and read landing remain unassembled.

## Selected capture and self-priming schematic

🟢 Figure 1a–b and the Read2 four-base capture hairpin order in Supplementary Data 5 establish the backbone order from sample RNA to the adapter's 5′ rA. The private preview marks that junction and shows removal of the terminal rU phosphate. 🟡 The selected extended strand shows the adapter's original rU joined to copied DNA. The drawing follows covalent order with the sequence of the sample RNA, copy length and occupied fold left unassigned.

The Results paragraph describing CHO features says that second ligation requires 2′ and 3′ hydroxyls. Figure 1d reports ligation with DNA-ended test substrates, and the later Results paragraph describing phase-specific terminal chemistry identifies the extended DNA-ended strand as an eligible second-ligation substrate. The model follows those experiments and applies the ribose 2′,3′ diol requirement to periodate oxidation. [Published Figure 1 and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC9072684/)

The contemporary NEB M0491 PCR reference provides a check on the separate Q5 enzyme, buffer, nucleotide and primer inputs. Its generic cycling recommendations differ from the study's explicit program. The exact vendor revision cited by the paper remains open, and no new vendor-only values were adopted. Full second-ligation and PCR molecular products, sequence-primer landing, and the actual barcode and run pairing are still pending. [NEB Q5 PCR reference](https://www.neb.com/en-us/protocols/pcr-using-q5-high-fidelity-dna-polymerase-m0491)


## Contacts in library PCR

Figure 1a and the PCR Methods place the twice-ligated bead-associated cDNA
in PCR. Supplementary Data 5 supplies the selected Read2 four-base CHO, L2
and custom PCR oligo orders. The multiplex primer’s 3′ span pairs across
L2’s fixed DNA and terminal ddC. The ddC is on the template, while the
primer supplies the extendable 3′ end. Copying toward the CHO can create
a second site for the indexed primer. Both contacts are regional and
leave actual CHO/index combinations, occupied sites and complete PCR
products open.

## Conditional Read 2 library and barcode placement

The selected workbook orders support a conditional duplex from the
multiplex primer through the six variable L2 bases, the RNA-derived
insert, the copied CHO and the indexed PCR primer. The exact workbook
orders place the full TruSeq Read 2 primer site immediately adjacent to
the copied CHO barcode. Read 2 begins with the four-base barcode of the
example, followed by the CHO's terminal bases and the variable insert.
This agrees with the published decomposition of the Read2 CHO family
and the read-processing Methods, which set demultiplexing according to
the selected CHO design.

The private workflow carries the conditional off-bead product through
column cleanup, gel selection and into the terminal library. Its CHO
and I1 index retain separate feature identities. The actual combination
used in a study library, complete native inserts, physical Read 1
placement and baseline cycle/index mask remain open. No reads were
sampled.
[Published Methods and Supplementary Data 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC9072684/)

### Conditional index primer site

The same conditional duplex provides a full site for the standard
TruSeq Index 1 primer. In this orientation, the calculated read begins
with ATCACG, the reverse complement of the workbook I1 ordering
CGTGAT. This index is distinct from the CHO barcode that begins the
Read 2 insert read. The paper’s baseline read-processing section
establishes paired insert reads. The exact instrument index acquisition
and Read 1 primer placement remain open.
[Published Methods and Supplementary Data 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC9072684/)


Read processing and mapping in the published Methods describe paired acquisition and a barcode-bearing mate that varies with the sample. The sequencing handoff preserves the selected duplex and leaves the sample-specific platform, mate and instrument setup open.

The published Results describe free capture-hairpin products generated by reverse-transcriptase terminal transferase activity and carried through PCR. The final preparative gel can remove these amplicons by size selection. The selected band’s residual carryover is unassigned.

## Representative orders and the second-ligation wording (2026-12-20 review)

🟢 The model's CHO is `read2_bc1` (barcode TTCC) from the Supplementary Data 5 sheet "Read 2 4 nt Barcode primers", and its indexed PCR primer is index 1 (CGTGAT) from the "Index PCR primers" sheet, with the shared multiplex primer. 🟡 These are representative orders. The other Read 2 four-base CHOs and custom indexes follow the same route and differ only at the barcode and index positions. The Methods, the GSE198441 sample records and Supplementary Data 5 do not assign orders to samples. The schematic therefore shows one labelled example and leaves the pairing unassigned.

🟢 Published discrepancy, shown on the schematic and in the central register. The CHO feature list (Results, feature vi) says "Only 2′,3′ hydroxyls allow for the ligation of the second adapter". The following paragraph and Figure 1d describe ligation of L2 to the deoxyribonucleotide 3′ end of the extended cDNA. Figure 1d reports measured ligation to oligonucleotides ending in dA, dC, dG and T. The model ligates L2 to the DNA 3′ end. It uses the ribose cis-diol only to explain why periodate inactivates free CHO.
