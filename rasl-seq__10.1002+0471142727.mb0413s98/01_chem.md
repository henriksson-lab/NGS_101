# RASL-seq: purified-RNA preparation

Li, Qu and Fu (2012), **RASL-seq for Massively Parallel and Quantitative Analysis of Gene Expression**, DOI10.1002/0471142727.mb0413s98. The actual original read is the associated author manuscript PMC3325489.1/NIHMS368182; no complete equivalence to a final publisher body is asserted.

## Scope and sources

🟢 Associated manuscript planning45–47, materials63–85 and BasicProtocol95–197 inspected. One original, investigation closed. Mandatory oligo scraper ran; whole PCR orderings were checked in the main original. No whole target-probe panel, complete RNA/DNA intermediate or linked-source audit is claimed. The private model selects isolated total RNA, not the separate MELT cell-lysate alternative.

## Physical preparation boundary

🟢 Two DNA probes hybridize adjacently to a target transcript, often across an exon junction, while biotinylated oligo(dT)25 and streptavidin beads capture polyadenylated RNA. After washing, T4DNA ligase joins the DNA probes on the RNA template. Heat releases probes; selected supernatant feeds indexed PCR, then pooled products are column-purified and sequenced. There is no reverse-transcription step in this selected route, and the sequenced probe DNA is not asserted to be a direct RNA copy.

🟢 Planning45 assigns the phosphate to the probe whose3′ part corresponds to the index-primer arm and whose5′ part is a20-nt target arm; planning47 puts the common P5 arm at the5′ end of the other probe, followed by its20-nt target arm. Planning calls the phosphorylated probe the one on the “3′ side” of the junction, while Materials63 and the Figure 1 legend call it “upstream”. 🟡 Ligation requires the donor5′ phosphate to meet the acceptor3′ OH at the nick, so the phosphorylated probe must pair on the RNA5′ (upstream) side; Planning's wording reads correctly in the probe/product frame. The model therefore uses the RNA frame of Materials and Figure 1 and does not treat the wording as a published conflict. Gene-specific20+20 target arms are designed by the user and stay variable; no example probe is labelled a published instance.

## Verbatim historical primer orderings

🟢 Materials85: barcoding primer `5′-CAAGCAGAAGACGGCATACGAG(XXXXXXX)TAGCTGATGCTACGACCACAGG-3′`.
The literal P7-labelled prefix is `CAAGCAGAAGACGGCATACGAG` (not the longer modern canonical P7), the middle window is a seven-base sample code, and the3′ index-primer sequence is `TAGCTGATGCTACGACCACAGG`. Common P5: `AATGATACGGCGACCACCGAGAT`. Canonical constants are sliced only where the complete source ordering verifies them. The actual sample code is unassigned locally and is not a UMI.

🟢 Oligo(dT)25 is biotinylated, but the source's inspected text does not assign an attachment position in this model; a5′ modification is not invented. Both DNA probe and oligo(dT)/bead components are represented as constituents of the single binding-cocktail addition. Known5′ phosphate on the ligation donor is retained. The RNA-splinted ends are drawn from the source probe design (below), not filled from a DNA-templated DASL recipe.

## Step order and physical fates

🟢 Approximately1µg RNA in20µl → add20µl2×binding cocktail →65°C10min/45°C60min → magnetically aspirate, leaving approximately10µl →five50µl washes →one50µl ligation-buffer wash →add20µl1×ligation buffer with5WeissU T4DNA ligase →37°C60min →three washes →resuspend in30µl water →65°C5min →magnetic stand →transfer5µl supernatant to fresh PCR plate. Original plates, including untransferred material, are stored−20°C as backup. Complete eluate purity is not assumed, and the backup is not mislabelled as discarded template.

🟢 Add10µl PCR cocktail with source AmpliTaqGold, both primers, buffer/Mg/dNTP →94°C10min then20–25cycles94°C30s/58°C30s/72°C30s →gel-check a subset of wells →pool PCR products from1–4plates →NucleoSpinExtractII →analytical Qubit allocation →sequence. Stock versus final concentrations in the described additions are not silently recalculated as source facts. Bulk mix components are produced once and contribute their enzyme/primer/buffer roles without duplicate stock additions.

🟢 The physical pool includes other actual PCR wells as an unassembled contributing stock. Random or unrelated ligation products can remain through preparation; later counting of intended ligation products is computational filtering, not perfect DNA removal.

## Endpoint and remaining limits

🟢 Basic Protocol steps 24–25 of the associated author manuscript
(PMC3325489, text lines 193–197) specify a 40-cycle P5 read of the ligated
probe region. The next acquisition strips the sequencing products and
uses the index primer to read the sample code. The graph records this
second acquisition as an index read. Materials line 85 gives a seven-base
sample code. The total index acquisition cycle count remains unassigned.
The 114-nt gel band is a source expectation. [Associated author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC3325489/)

Actual sample-index choices and the historical flow-cell implementation remain unassigned; the Illumina stripping and re-priming are standard vendor chemistry (2026-12-20 rule). No missing-information claim is made.

## Probe ligation geometry and readout (hold discharge, 2026-12-20)

🟡 The ligation-ready view pairs both 20-nt arms on the RNA: the P5-arm probe ends with a free3′ OH and the5′-phosphorylated index-arm probe starts at the adjacent base. This follows from Planning45–47, Materials and Figure 1. The arm lengths are confirmed by arithmetic: P5 primer23 + two arms40 + index arm22 + sample code7 + P7 prefix22 = {{= len(chem.protocol_graph().sequencing['library'].library) }} nt, the band expected in step 21.

🟢 Step 24 reads40 nt from the P5 primer, exactly the two target arms. 🟡 Step 25 primes “with the index primer” to read the code. The printed index primer `5′-TAGCTGATGCTACGACCACAGG-3′` lies between the code and the target arms in the amplicon, and an oligo with that sequence would read into the arms. The page uses the reverse complement `5′-CCTGTGGTCGTAGCATCAGCTA-3′`, marked inferred, and declares this as a source discrepancy. The actual index sequencing primer stock and index cycle count are not printed.

The Wiley version-of-record PDF returned HTTP 403 on 2026-12-20 (`pdf:` row in catalogue/extra_sources.tsv). The accepted author manuscript of the same unit is the text used; equivalence to the publisher typesetting is not asserted.

## PCR contacts on released probe pairs

The probe-planning section places the common P5 region upstream of one target arm and the index-primer region downstream of the other. The regional model carries an inferred ligated pair with two 20-base arms through wash and heat release. The indexed primer copies that joined strand and contributes the seven-base sample-code region. The modeled P5 contact is on the same first copy used to display the representative indexed product. Individual target probes and the historical flow-cell implementation remain open.

The January 2011 NucleoSpin Extract II Rev. 11 manual identifies silica binding, washing and recovery of amplified DNA as the delegated cleanup (sections 2.3 and 5). The source does not establish a special cut-off or guide revision for the selected preparation. [Manufacturer's manual](https://www.bioke.com/blobs/manuals/MN/NS/UM_PCRcleanup_Gelex_NSExII.pdf)
