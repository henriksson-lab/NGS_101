# PacBio Iso-Seq express 2.0 with SMRTbell prep kit 3.0

## Source scope

- 🟢 PacBio, [Preparing Kinnex-compatible cDNA using Iso-Seq express 2.0 kit](https://www.pacb.com/wp-content/uploads/Procedure-checklist-%E2%80%93-Preparing-Kinnex-compatible-cDNA-using-Iso-Seq-express-2.0-kit-1.pdf), 102-396-000 Rev10 (September 2026): source for the full-length cDNA front end. Pages 1 and 13 send monomer SMRTbell libraries to the multiplexed amplicon procedure below. Its revision history lists "Remove SPK3 library preparation" at Rev09 (July 2026), so revisions up to Rev08 carried their own SMRTbell 3.0 section.
- 🟢 PacBio, [official Iso-Seq v2 primer FASTA](https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/REF-primers/IsoSeq_v2_primers_12.fasta): exact bc01–bc12 cDNA PCR primer family and opposite amplification primer.
- 🟢 PacBio, [Preparing multiplexed amplicon libraries using SMRTbell prep kit 3.0](https://www.pacb.com/wp-content/uploads/Procedure-checklist-Preparing-multiplexed-amplicon-libraries-using-SMRTbell-prep-kit-3.0.pdf), 102-359-000 Rev08 (August 2026), sections 1–5: the downstream monomer route named by Rev10. It gives the repair & A-tailing, adapter ligation, nuclease and annealing reagents and conditions, but prints no adapter or primer bases.
- 🟡 PacBio, [Iso-Seq library preparation using SMRTbell prep kit 3.0 training overview](https://www.pacb.com/wp-content/uploads/Iso-Seq-library-preparation-using-SMRTbell-prep-kit-3.0-training.pdf), PN 102-393-400 v01 (April 2022). It describes the earlier Iso-Seq express workflow (NEBNext Single Cell/Low Input module with oligo-dT30VN RT primer, PacBio express oligo kit 101-737-500, 24 barcoded primer pairs). This is a different cDNA version from express 2.0 and is not used for oligo identities. Its workflow page agrees with the downstream order: repair/A-tailing, ligation, nuclease, each with 1.3X cleanups.
- 🟢 PacBio, [historical Iso-Seq-specific 102-396-000 Rev07](https://web.archive.org/web/20251120030033id_/https://www.pacb.com/wp-content/uploads/Procedure-checklist-Preparing-Iso-Seq-libraries-using-SMRTbell-prep-kit-3.0.pdf), June 2025. The official original was recovered from the November 2025 archive capture. Sections 4–7 establish the earlier non-barcoded adapter route when using cDNA primer barcodes. Section 7.1 names Standard primer, while the custom-volume appendix names Kinnex primer. The current Rev08 delegate names Standard primer in §5.1 and Appendix A1.
- 🟢 PacBio, [Iso-Seq-specific 102-396-000 Rev08](https://pacbio.cn/wp-content/uploads/Procedure-checklist-Preparing-Iso-Seq-libraries-using-SMRTbell-prep-kit-3.0.pdf#page=19), May 2026. This revision added Revio SPRQ-Nx. It still names Standard in §7.1 and Kinnex in Appendix A1. It is an earlier version of the Iso-Seq checklist. The selected downstream amplicon procedure has a different document number, 102-359-000.
- 🟢 PacBio, [earlier SMRTbell prep kit insert 102-167-100 Rev05](https://www.pacb.com/wp-content/uploads/Package-Insert-SMRTbell-Prep-Kit-3.0.pdf), 2022, p. 1. It identifies the same overhang adapter stock 102-167-800 as Rev08.
- 🟢 PacBio, [Revio SPRQ technical overview 103-585-900 Rev01](https://www.pacb.com/wp-content/uploads/Technical-overview-Revio-system-ICS-v13.3-and-SPRQ-chemistry-training.pdf), December 2024, pp. 12 and 35–37. Standard sequencing primer 102-797-700 is shared across the original and SPRQ Revio polymerase packages. Their enzyme and loading control stocks are distinct.

## Molecular path

From 102-396-000 Rev10, sections 2–3:

1. Mix 300 ng total RNA (RIN ≥7) with the Iso-Seq RT primer mix, then 70 °C for 5 min and hold at 20 °C.
2. Add the RT buffer and RT enzyme mix and incubate 42 °C for 45 min.
3. Add 2 µL Iso-Seq Express TSO 2.0 and incubate 42 °C for 15 min. Template switching is a separate addition after first-strand synthesis.
4. Clean up with 1.3X SMRTbell beads and elute in 21 µL.
5. Run PCR with the Iso-Seq cDNA PCR mix, the cDNA amplification primer and one bc01–bc12 primer: 98 °C 45 s; **12 cycles** of 98 °C 10 s, 60 °C 15 s, 72 °C 3 min for SMRTbell prep kit 3.0 (10 cycles for Kinnex); then 72 °C 5 min.
6. Clean up with 1.1X beads (0.9X for longer cDNA) and elute in 47 µL. Proceed with at least 100 ng. Barcoded cDNAs may be pooled by equal mass up to 500 ng.

From 102-359-000 Rev08, sections 1–5:

1. Clean up the input with 1.3X beads.
2. Repair & A-tailing (Repair buffer, End repair mix, DNA repair mix): 37 °C 30 min, then 65 °C 5 min.
3. Adapter ligation (SMRTbell adapter, Ligation mix, Ligation enhancer): 20 °C 30 min, then a 1.3X cleanup.
4. Nuclease treatment: 37 °C 15 min, then a 1.3X cleanup.
5. The selected Revio SPRQ branch of section 5 anneals the Standard sequencing primer, binds SPRQ sequencing polymerase and recovers the complex in Loading Buffer 96 after a 1.3X cleanup. A 1 µL Qubit dsDNA HS aliquot supplies the measured concentration for the SMRT Link loading calculator. The retained library is diluted for the reagent plate and receives
   the separately diluted SPRQ sequencing-control reagent 103-508-800.
   The platform loading guide prepares 26 µL of final mixture with the bound
   Iso-Seq complex, 1 µL of diluted control, and SPRQ loading buffer. It
   transfers 23 µL of the mixture to the sequencing plate. The 200–400 pM
   target in the amplicon procedure applies to this
   route. The earlier Iso-Seq Rev07 used 200–300 pM.

The PacBio 103-705-200 Rev01 amplicon overview names the same prep kit
and adapter stock. Pages 28–30 show that the ligation cleanup feeds the
nuclease step and a separate bead cleanup. The treatment and cleanup
remove unligated DNA and excess adapter, and the recovered closed
templates continue to primer annealing. The source leaves the cleavage
sites and individual fragment yields open.
[PacBio amplicon overview, pp. 28–30](https://www.pacb.com/wp-content/uploads/Technical-overview-Multiplexed-amplicon-and-hybrid-capture-library-preparation-using-SMRTbell-prep-kit-3.0.pdf#page=29)

The official FASTA establishes complete PCR oligo identities, including the
selected barcode; it does not by itself establish their initial footprints on
the unbarcoded RT/template-switch product. The junction diagram derives a
hairpin 3′ dT end from the cDNA's 3′ dA tail and the PacBio kit insert,
which identifies orange-cap adapter 102-167-800 as the overhang adapter in
reagent box 102-141-700. The listed SMRTbell prep bundle 102-182-700 includes
that box. The A/T bases survive at both cap contacts in the sealed
product and through its polymerase circuit. The two hairpin bodies have
schematic widths. Their complete sequences and stem footprints remain open.
[PacBio library preparation kits](https://www.pacb.com/products-and-services/consumables/library-prep-and-barcoding-kits/)
[PacBio kit insert](https://www.pacb.com/wp-content/uploads/Insert-SMRTbell-prep-kit-3.0.pdf)

Standard-hairpin check (2026-12-20). The standard-chemistry rule would allow the
classic SMRTbell hairpin (`lib/pacbio.py`) to be drawn as inferred unless the
kit's adapter is known to differ. 🔴 The kit-3.0 documents on disk (kit insert,
Rev07/Rev08 Iso-Seq checklists, Rev08 amplicon delegate, Iso-Seq kit-3.0
training, 103-705-200 Rev01, 103-645-000 Rev02, Revio SPRQ insert and training)
print no 102-167-800 bases. They do show that the kit-3.0 adapter generation
departs from the classic cap. The Iso-Seq training (p. 19) says each
barcoded adapter 3.0 carries a 5-bp padding sequence and a 10-bp barcode, and
PacBio 101-742-600 v04 slide 14 draws that plate (102-009-200) as the 27-base
classic loop closed by barcode and buffer in place of the classic 9-bp
`TCTCTCTCT` stem. SMRT Link run design also names a separate "Overhang –
SMRTbell prep kit 3.0" adapter design (103-705-200 Rev01 pp. 37 and 63). The
loop and its 5′ `AACGGAGGAGGAGGA` primer contact are thus shared by both drawn
generations, but the stem that forms the insert–hairpin seam is not. Nothing
establishes the non-barcoded 102-167-800 stem or the Standard primer bases.
The classic hairpin is therefore not drawn here. The hairpin bodies remain
placeholders and the closed-template ends gate stays open. A PacBio document
that prints or draws the non-barcoded adapter 3.0, or an adapter-containing
subread or ZMW BAM from an unbarcoded kit-3.0 library, would resolve it.
[PacBio 101-742-600 v04, slide 14](https://web.archive.org/web/20240423100327id_/http://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Multiplexed-Microbial-Library-Prep-Customer-Training.pdf#page=14)

PacBio’s July 2025 Ampli-Fi overview independently lists the same kit
bundle, reagent box and orange-cap adapter in its inventory diagram. The
Ampli-Fi chemistry applies to genomic DNA. The inventory corroborates the
reagent identifier for this Iso-Seq model and leaves the cap sequence open.
[PacBio 103-645-000 Rev02, p. 7](https://www.pacb.com/wp-content/uploads/Technical-overview-Amplifying-genomic-DNA-for-SMRTbell-library-preparation-and-HiFi-sequencing.pdf#page=7)

The Revio SPRQ bundle (103-520-100) includes polymerase reagent kit
103-496-900. Its insert (103-548-900 Rev02) identifies Standard sequencing
primer 102-797-700, SPRQ sequencing polymerase 103-512-800 and loading
buffer 103-485-400. The Standard primer anneals at a loop. SMRT Link
describes matching loops at both ends of a standard monomer, consistent
with adding the same adapter stock at both boundaries. The exact ordered
primer and hairpin sequences, occupied contact and first copied base remain open.
[PacBio Revio consumables](https://www.pacb.com/products-and-services/consumables/hifi-sequencing-kits/)
[Revio SPRQ polymerase kit insert](https://www.pacb.com/wp-content/uploads/Insert-Revio-SPRQ-polymerase-kit.pdf)
[PacBio SMRT Link v13.1, p. 25](https://www.pacb.com/wp-content/uploads/SMRT-Link-User-Guide-v13.1.pdf#page=25)

The delegated 102-359-000 Rev08 checklist calls for Qubit measurement
of a separately diluted 1 µL sample after closed-library recovery. The
concentration and fragment size determine whether the retained 25 µL input
needs dilution before primer annealing. The later Qubit measurement on a
polymerase-bound sample sets the plate-loading dilution. Both checkpoints
carry the same Iso-Seq molecule forward in the retained fractions.
[PacBio 102-359-000 Rev08, §§4.21–4.23 and 5.23–5.24](https://www.pacb.com/wp-content/uploads/Procedure-checklist-Preparing-multiplexed-amplicon-libraries-using-SMRTbell-prep-kit-3.0.pdf#page=12)

## Open questions

- PacBio’s format specification distinguishes the complete ZMW output,
  which traverses both hairpins, from the on-instrument Revio HiFi insert
  consensus. Its Revio file-structure example uses `default` for the
  standard unbarcoded TC6 adapter class. That filename convention leaves
  the relationship to the specific 102-167-800 stock and its oligo order
  unassigned. [PacBioFileFormats v13.1](https://pacbiofileformats.readthedocs.io/en/13.1/Primer.html) · [Revio file naming](https://pacbiofileformats.readthedocs.io/en/13.1/FileStructure.html)
- Complete SMRTbell adapter sequences and ligation seams, stem footprint and Standard sequencing primer bases. A/T pairing supports one base at each contact.
- RT primer mix and TSO 2.0 bases. They are not printed in Rev10. Rev10 identifies the stocks as 103-104-000 and 103-104-300. The oligo-dT30VN in the 2022 training belongs to the earlier NEB-based workflow.
- The sequence-level specificity and products of the nuclease mix.

## Local chemistry ownership migration — 2026-10-18

Removed the unused shared template-switch illustration. Its fixed14-A/14-T
tracts and invented TSO-terminal bases are not used to fill the current RT
primer or TSO2.0 gaps. Native RT/template-switch states instead declare the
source reagent roles and variable-length RNA/cDNA regions. PCR consumes the
actual unbarcoded single-stranded precursor; its binding geometry remains an
explicit implementation boundary rather than using the already barcoded PCR
product as the template. bc01 is the selected representative primer, while all
twelve alternatives and the opposite primer remain source-listed and checked
against the complete official FASTA.

The local polymerase traversal preserves the sample-barcode feature and unknown
insert/hairpin lengths. Drawing widths are not molecular lengths. Unknown
hairpin end chemistry is now set structurally on the dumbbell, preventing the
renderer from labelling it a direct repaired junction. The inspected Rev08
procedure's1.3X amplicon-input cleanup now precedes repair/A-tailing, distinct
from the preceding Rev10 PCR cleanup. The selected closed topology is a
candidate shown from a ligation mixture; nuclease specificity and other
products are unresolved, and hydrolysis is not equated with physical discard.

Re-read three originals: printed102-396-000 Rev10 SEP2026 RT/template-switch
and PCR sections2–3; official IsoSeq_v2_primers_12.fasta; printed102-359-000
Rev08 AUG2026 input-cleanup and nuclease/cleanup sections1 and4. These are the
already selected, directly linked modern monomer route. The older2022 NEB
workflow and historical Rev07 are separate. The bundle scraper
was run; the original source passages and sequence records were read directly.
This migration does not establish absent publication information.


The Rev10 RT primer mix first enters the annealing tube with RNA and
water. The same Express 2.0 reagents appear in the Iso-Seq front end of
the Kinnex full-length training. Page 17 depicts poly(T) recognizing
poly(A), which supports the contact in this diagram. Its length is
illustrative. First-strand cDNA starts at the 5′ RT-primer end and gains
the TSO-derived region at its 3′ end. PCR copies that unbarcoded precursor,
including the tail interval, and introduces bc01 on the opposite strand.
The exact pre-PCR primer contacts remain open.
[PacBio full-length training, p. 17](https://www.pacb.com/wp-content/uploads/Technical-overview-Kinnex-library-preparation-using-Kinnex-full-length-RNA-kit-training.pdf#page=17)

## Monomer cDNA selection and read processing

The post-PCR selection in Rev10 §3.2 recovers cDNA with a choice of two bead ratios. The 0.9X option favors longer cDNA. For multiplexed preparations, Rev10 §3.3 pools equal masses from separately barcoded samples before the delegated monomer preparation. The bc01 diagram follows one representative cDNA; the later 1.3X input cleanup feeds that cDNA into end repair. [PacBio 102-396-000 Rev10, §§3.2–3.3](https://www.pacb.com/wp-content/uploads/Procedure-checklist-%E2%80%93-Preparing-Kinnex-compatible-cDNA-using-Iso-Seq-express-2.0-kit-1.pdf) · [PacBio 102-359-000 Rev08, §1.5](https://www.pacb.com/wp-content/uploads/Procedure-checklist-Preparing-multiplexed-amplicon-libraries-using-SMRTbell-prep-kit-3.0.pdf)

On the selected Revio route, HiFi reports the insert consensus. The documented Iso-Seq analysis assigns the sample by the barcoded cDNA PCR primer and clips both cDNA PCR primers. Transcript refinement then trims poly(A). PacBio's worked UHRR monomer example `m64307e_230628_025302` uses the same Iso-Seq v2 primer family on Sequel II. Its input is already a HiFi consensus BAM and leaves the Revio SPRQ hairpin seams and Standard sequencing-primer register open. [PacBio Iso-Seq CLI workflow](https://isoseq.how/clustering/cli-workflow.html) · [PacBio UHRR monomer example](https://isoseq.how/clustering/examples.html#multiplexed-samples)
