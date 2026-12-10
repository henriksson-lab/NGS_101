# DPC-Seq — thymidine glycol enzyme trapping

[DNA–Protein Cross-Linking Sequencing for Genome-Wide Mapping of Thymidine Glycol](https://doi.org/10.1021/jacs.1c10490),2022.

This source-positive private preparation uses the associated author manuscript PMC8755629, selected Methods84/98/108/110–116 and supporting-information identity132–134. The declared published ACS article route returned HTTP403 and the associated SI route was gated. Full published-main/SI applicability remains unreviewed; no final/author-manuscript equivalence is assumed. Historical discovery identity/overview is tracked history and does not supply new chemistry. The standard source fetch and mandatory scraper were run. The actual associated SI route is gated; a zero-hit scraper does not establish absent oligos. No source-absence or complete molecular review is claimed.

🟢 This DPC-Seq creates a covalent enzyme–DNA conjugate to enrich thymidine glycol, unlike the homonymous method isolating endogenous protein crosslinks. DNA extraction uses the source Monarch kit with0.1mM butylated hydroxytoluene to reduce artifactual damage. The selected NGS preparation fragments DNA with NEBNext dsDNAFragmentase to100–300bp, followed by bead purification/size selection. Sonication is explicitly avoided in this source; no sonication is imported from the endogenous method.

🟢 Select10µg DNA after fragmentation/workup. SMUG1/Fpg/EndoIV pretreatment37°C60min precedes bead cleanup. This removes interfering lesion/AP-site classes without asserting perfect Tg specificity or complete repair. Operative114 does not supply all enzyme volumes; validation98's model-DNA amounts are not silently made the genomic recipe.

🟢 Label with0.8µMNTHL1 in40µl50mMTris7/1mMEDTA/1mMDTT/10mMNaBH3CN,37°C60min. NTHL1 bears the source C-terminalHis6 and becomes part of the trapped DNA–protein product. It is a molecular contributor, not a fresh invisible catalytic stock at later stages. The trapping/reduction chemistry does not imply a single exact ligation-ready genomic end.

🟢 Capture with20µlHisPurNi-NTA in800µlPBS containing50µg single-stranded salmon-sperm blocking DNA,4°Covernight. Pellet6000g and discard the supernatant; wash twicePBS and twice20mMTris7.5/0.2%Tween. Captured conjugates, unbound His-tagged protein and nonspecific/blocking DNA are not assumed perfectly separated. Blocking DNA is a real incoming molecular stock and can contribute background.

🟢 End preparation and adapter ligation occur ON RESIN, before protease release: add50µlwater/3µlEndPrep enzyme/7µlbuffer (NEB E7103S),20°C1h/65°C30min with mixing. Add30µlLigationMasterMix/2.5µlNEBNextAdaptor/1µlenhancer,20°C1h, flipping every10min. Add3µlUSER37°C30min. Historical adapter ordering, ligation-ready substrate/adapter geometry and exact USER cleavage paths remain unassembled; a generic kit constructor is not inherited. Parallel input ligation is a separate comparator.

🟢 Wash twicePBS and twice washing buffer, then elute20µlPBS/500mMimidazole37°C30min with interval mixing. The source explicitly applies the preceding two-stage enrichment procedure:10%SDS-PAGE90V60min, nitrocellulose transfer, select the50–250kDa conjugate band, cut1–2mm pieces, wash500µl30mMTris8. Add20µlProteinaseK and130µlTris8,55°Covernight then70°C20min. Transfer150µlliquid and purify by QIAquick NucleotideRemoval. The remaining membrane and unreleased material are separate physical fractions, not implicitly returned to production.

🟢 Protease treatment leaves peptide–DNA crosslink remnants; it is not chemical restoration of pristine template. The associated main58 reports Q5 stalling by those remnants and interprets amplification as preferentially recovering the complementary strand. This observation does not define a single-base damage-readout or every molecular fate. Bioanalyzer QC, historical NEBNextUltraDNA library finish, a second Bioanalyzer assessment and HiSeq4000 multiplexed sequencing follow. The two analytical QC allocations remain separate from production; the opaque kit finish receives a molecular preparation contribution without inventing a second adapter ligation. PCR cycle count, complete kit/read/index geometry and exact sequences remain unassembled; no second adapter-ligation step is invented solely from the general library-finish sentence.

Remaining targets are the exact published main/SI, its TableS1 model oligos and directly applicable historical kit original. They are source/version work, not accepted evidence that information is absent. The selected genomic NGS branch does not inherit validation spikes, radiolabeling or qPCR recipes automatically.

## Bounded on-resin end-preparation review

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
