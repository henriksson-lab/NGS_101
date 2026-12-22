# DPC-Seq — thymidine glycol enzyme trapping

[DNA–Protein Cross-Linking Sequencing for Genome-Wide Mapping of Thymidine Glycol](https://doi.org/10.1021/jacs.1c10490),2022.

🟢 Read the final published article (user-supplied publisher PDF, 2026-12-22; J. Am. Chem. Soc. 2022, 144, 454−462) and its Supporting Information ja1c10490_si_001. The published Experimental Section for DPC-Seq agrees with the associated author manuscript PMC8755629 used earlier. SI Table S1 lists the model ODNs, ligation and qPCR primers and CRISPR guides; it holds no library oligos. SI Figure S12 states that DNA recovered from the membrane "was employed for PCR amplification". The mandatory scraper was run on the source directory.

🟢 This DPC-Seq creates a covalent enzyme–DNA conjugate to enrich thymidine glycol, unlike the homonymous method isolating endogenous protein crosslinks. DNA extraction uses the source Monarch kit with0.1mM butylated hydroxytoluene to reduce artifactual damage. The selected NGS preparation fragments DNA with NEBNext dsDNAFragmentase to100–300bp, followed by bead purification/size selection. Sonication is explicitly avoided in this source; no sonication is imported from the endogenous method.

🟢 Select10µg DNA after fragmentation/workup. SMUG1/Fpg/EndoIV pretreatment37°C60min precedes bead cleanup. This removes interfering lesion/AP-site classes without asserting perfect Tg specificity or complete repair. Operative114 does not supply all enzyme volumes; validation98's model-DNA amounts are not silently made the genomic recipe.

🟢 Label with0.8µMNTHL1 in40µl50mMTris7/1mMEDTA/1mMDTT/10mMNaBH3CN,37°C60min. NTHL1 bears the source C-terminalHis6 and becomes part of the trapped DNA–protein product. It is a molecular contributor, not a fresh invisible catalytic stock at later stages. The trapping/reduction chemistry does not imply a single exact ligation-ready genomic end.

🟢 Capture with20µlHisPurNi-NTA in800µlPBS containing50µg single-stranded salmon-sperm blocking DNA,4°Covernight. Pellet6000g and discard the supernatant; wash twicePBS and twice20mMTris7.5/0.2%Tween. Captured conjugates, unbound His-tagged protein and nonspecific/blocking DNA are not assumed perfectly separated. Blocking DNA is a real incoming molecular stock and can contribute background.

🟢 End preparation and adapter ligation occur ON RESIN, before protease release: add50µlwater/3µlEndPrep enzyme/7µlbuffer (NEB E7103S),20°C1h/65°C30min with mixing. Add30µlLigationMasterMix/2.5µlNEBNextAdaptor/1µlenhancer,20°C1h, flipping every10min. Add3µlUSER37°C30min. Historical adapter ordering, ligation-ready substrate/adapter geometry and exact USER cleavage paths remain unassembled; a generic kit constructor is not inherited. Parallel input ligation is a separate comparator.

🟢 Wash twicePBS and twice washing buffer, then elute20µlPBS/500mMimidazole37°C30min with interval mixing. The source explicitly applies the preceding two-stage enrichment procedure:10%SDS-PAGE90V60min, nitrocellulose transfer, select the50–250kDa conjugate band, cut1–2mm pieces, wash500µl30mMTris8. Add20µlProteinaseK and130µlTris8,55°Covernight then70°C20min. Transfer150µlliquid and purify by QIAquick NucleotideRemoval. The remaining membrane and unreleased material are separate physical fractions, not implicitly returned to production.

🟢 Protease treatment leaves peptide–DNA crosslink remnants; it is not chemical restoration of pristine template. The associated main58 reports Q5 stalling by those remnants and interprets amplification as preferentially recovering the complementary strand. This observation does not define a single-base damage-readout or every molecular fate. Bioanalyzer QC, library PCR with the kit (see "Library completion" below), a second Bioanalyzer assessment and HiSeq4000 multiplexed sequencing follow. The two analytical QC allocations remain separate from production; no second adapter ligation is modelled because SI Figure S12 states PCR amplification of the recovered DNA.

## Library completion (inferred, 2026-12-22)

🟡 The Methods name only the kit (E7103S), the NEBNext Adaptor and USER (E7500S); the oligo set is not given. Under the 2026-12-20 standard-chemistry rule the model draws the NEBNext hairpin adaptor (3′ dT pairing with the insert dA), USER opening of its dU loop, and PCR with the NEBNext Universal primer and an NEBNext Index primer (6-nt i7 window, single-index family) as inferred. The i7 member is a per-sample value. A dual-index NEBNext set would add an i5 window between P5 and Read 1 without changing the Read 1 site.

🟡 The peptide remnant left by proteinase K stops Q5 (SI Figure S14), so the Index-primer copy of the Tg-derived strand cannot reach the Read 1 arm. The amplifiable copy comes from the complementary strand, as the authors propose. The final library therefore carries the opposite-strand insert, with an A at the former Tg position in the drawing.

## Published discrepancies

- Kit name versus catalogue number: the Methods write "NEBNext Ultra DNA Library Prep Kit (NEB, E7103S)", but E7103 is NEBNext Ultra II with Sample Purification Beads (NEB manual v6.1). The model follows the catalogue number; the adaptor, USER and primers are the same for both generations.
- Reductant: the Figure 1A legend says the DPC is stabilized by NaBH4 reduction, while the Results, Figure 1B legend and DPC-Seq Methods use NaBH3CN. The model uses NaBH3CN.

Both are declared as SourceDiscrepancy on the page.

## Earlier bounded reviews (history; superseded by "Library completion" above)

The associated manuscript names E7103S for on-resin end preparation. The [NEB manual v6.1, May 2020](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7645.pdf#page=1) identifies E7103S as Ultra II DNA Library Prep and describes end repair, 5′ phosphorylation and dA-tailing in Figure 1. The manuscript’s on-resin incubation differs from the vendor’s standard incubation. The model preserves the study conditions. Its inferred molecular state shows an unknown, paired genomic interval with a single added 3′ dA at either end and 5′ phosphates. The depiction is representative of the named reagent’s intended conversion. It leaves the internal peptide adduct and the mixture’s residual species unresolved.

The study adapter stock, complete ligation product, exact USER cleavage products, and subsequent amplification/index chemistry stay open. E7103S identifies the end-prep kit, while the manual lists the adapter oligos separately. The associated manuscript alone does not establish the oligo lot or the final publication’s detailed method. The publisher’s available abstract identifies the supporting PDF, including Table S1. It does not substitute for the full methods or the supporting PDF.

The associated manuscript's DPC-Seq methods name NEBNext Adaptor and USER
E7500S. E7103 v6.1 Figure 1 and §2.2 show the compatible NEBNext hairpin
and list multiple separately supplied oligo sets. The [NEB E7500-family
guide v8.0, June 2024](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7710)
(pp. 3–4) confirms the vendor hairpin's terminal 3′ dT and the USER
opening of its deoxyuridine-containing loop. The private model shows the
dA/dT base pair as a conditional vendor contact. The study's exact adaptor
stock and the molecule after on-resin ligation and USER remain unresolved.
No public reads were inspected.
## Selected parental HEK293T acquisition

The matched Tg-enriched sample GSM5580233 / SRR15905056 and independent
input GSM5580231 / SRR15905054 each store one fixed 101-base HiSeq 4000
read. The selected genomic enrichment assay interprets fragment coverage.
The sequencing-primer register and index acquisition remain open.
[Selected enriched archive record](https://www.ncbi.nlm.nih.gov/sra/SRX12195495) · [Matched input record](https://www.ncbi.nlm.nih.gov/sra/SRX12195493)

The manuscript calls the preparation NEBNext Ultra and gives E7103S.
NEB guide version 6.1_5/20 identifies E7103S as Ultra II with purification
beads. The guide supports an inferred local dA/dT contact and USER-mediated
opening for the compatible hairpin class. The kit orders its oligos
separately. The actual oligo stock and native product geometry remain open.
[Historical NEB guide](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7645.pdf#page=1)
