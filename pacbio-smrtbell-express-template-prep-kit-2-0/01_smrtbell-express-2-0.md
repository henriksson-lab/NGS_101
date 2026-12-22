# PacBio SMRTbell Express Template Prep Kit 2.0

## 1. What it is

The selected unbarcoded human genomic DNA route removes single-stranded overhangs,
repairs the duplex, dA-tails both ends and ligates a hairpin adapter to each end. The
route uses the guide's option without additional size selection. The product is a covalently closed SMRTbell: one continuous strand folded into
a dumbbell so a polymerase can read both insert strands repeatedly.

Commercial defining source: PacBio “Preparing gDNA Libraries Using the SMRTbell Express
Template Preparation Kit 2.0,” procedure **101-693-800 Version 01 (January 2019)**.

## 2. Sources read

- 🟢 PacBio procedure 101-693-800 Version 01, archived with the publication supplement linked in the manifest.
- 🟢 PacBio customer training PN 101-742-500 Version 01 (February 2019), [large-insert library preparation](https://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Large-Insert-gDNA-Library-Prep-Customer-Training.pdf), PDF pp. 7 and 9.
- 🟢 PacBio product note, “SMRTbell express template prep 2.0 for large-insert libraries.”
- 🟢 Travers *et al.*, *Nucleic Acids Research* (2010), doi:[10.1093/nar/gkq543](https://doi.org/10.1093/nar/gkq543), for the published closed SMRTbell topology.

## 3. Insert preparation

🟢 The guide covers 10 kb, greater-than-15 kb and greater-than-30 kb libraries. After
shearing and a 0.45X AMPure PB concentration, DNA Prep Enzyme (with NAD and 1:5-diluted
DNA Prep Additive, Reaction Mix 1) removes single-stranded overhangs for 15 min at 37 °C.
The preceding 0.45× bead concentration keeps a saved supernatant and elutes the
retained fraction in 46 µL. The guide sets aside 1 µL for a separate 1:10 dilution
in Elution Buffer 100-159-800. It uses 1 µL of that dilution for the Qubit dsDNA HS
assay and leaves 9 µL for optional PFGE. The other 45 µL of the concentrated
eluate enters the first reaction (procedure p. 12, steps 12–16).
DNA Damage Repair Mix v2 is added for 30 min at 37 °C. End Prep Mix ("End-Repair/A-tailing")
acts for 10 min at 20 °C and 30 min at 65 °C, producing dA-tailed insert ends. All four
enzymatic steps are additions to one tube (procedure pp. 13–14).

🟡 5′ phosphorylation of the insert ends is inferred from ligation competence; the
procedure names the step "End-Repair/A-tailing" without stating it.

## 4. Close the SMRTbell

🟢 Overhang Adapter v3 (101-654-000), Ligation Mix (101-654-100), Ligation Additive
(101-654-200) and Ligation Enhancer (101-654-300) act for 60 min at 20 °C. These
stocks are identified in the October 2018 SDS for kit 100-938-900.
[PacBio 101-692-200 Rev01, p. 1](https://www.pacb.com/wp-content/uploads/SDS-SMRTbell-Express-Template-Prep-Kit-2.0.pdf)

The January 2019 procedure adds Overhang Adapter v3 to the dA-tailed reaction
before the Ligation Mix, Additive and Enhancer. The same adapter's reported
3′ dT contacts each of the two opposed insert dA ends. Both resulting pairs
are retained in the closed library. [Procedure 101-693-800 Version 01, p. 14](https://public-pages-files-2025.frontiersin.org/articles/705973/file/data_sheet_1.pdf/705973_supplementary-materials_datasheets_1_pdf/1#page=14)

The period kit insert also identifies Overhang Adapter v3 (101-654-000)
and Sequencing Primer v4 (101-654-600) for kit 100-938-900. It describes
a diffusion-loading kit. The insert lists the stock identities and
leaves the hairpin sequence and primer register open.
[PacBio kit insert 101-685-400 Rev. 01](https://web.archive.org/web/20210507135641id_/https://www.pacb.com/wp-content/uploads/Insert-SMRTbell-Express-Template-Prep-Kit-2.0.pdf)

The current vendor insert retains both stock numbers and the diffusion loading
scope. Its inventory does not specify either stock's ordered sequence or the
occupied primer register.
[PacBio kit insert 101-685-400 Rev. 05, ©2024](https://www.pacb.com/wp-content/uploads/Insert-SMRTbell-Express-Template-Prep-Kit-2.0.pdf)

The contemporaneous PacBio training document identifies a **T overhang** on this
adapter (PDF p. 7) and explicitly describes **A/T ligation** (PDF p. 9). The kit procedure's dA-tailed insert therefore pairs with the
reported adapter T end. Slide 9 specifies this chemistry for both barcoded and
unbarcoded Express 2.0 adapters. The terminal strand polarity follows from the
paired dA/dT ends. The other stem bases and the length of the unbarcoded hairpin
remain unassigned.

🟢 The ligation (97 µL Reaction Mix 4) is purified with 44 µL (0.45X) AMPure PB beads,
eluted at 37 °C (31 µL if size selection follows, 11 µL otherwise; procedure pp. 15–16).
Optional BluePippin size selection (>15 kb or >30 kb) is followed by a 1X AMPure PB
cleanup (pp. 17–18). The library then goes to primer annealing and polymerase binding.

**Model correction (2026-10-17).** Earlier versions of this model and page drew a
post-ligation nuclease digestion of molecules with free ends. Procedure 101-693-800 v01
has no such step: ligation is followed directly by bead purification. The training
document's workflow comparison (PN 101-742-500 v01) places an ExoIII/ExoVII step only in
the older SMRTbell Template Prep Kit 1.0 column. The graph now draws the 0.45X AMPure PB
cleanup; bead purification does not select by topology, so the purified library is not
claimed to be free of incompletely ligated molecules.

🟡 The shared `Dumbbell` constructor guarantees the topology: insert strand 1 → right
hairpin → reverse complement of the insert → left hairpin → origin. The second insert
strand and repeated polymerase circuit are derived rather than transcribed twice.

The complete Overhang Adapter v3 body remains unassigned. The ligation view shows the source-reported terminal T and the closed hairpin topology.

## 5. Sequencing

🟢 The procedure (p. 19) uses Sequencing Primer v4 for diffusion loading and directs primer annealing and polymerase binding to [SMRT Link v6 Sample Setup](https://www.pacb.com/wp-content/uploads/SMRT_Link_User_Guide_v600.pdf#page=9). Sample Setup calculates reagent volumes and conditions for the selected primer, binding kit, insert size and loading mode, with an optional complex cleanup.

February 2019 training slide 22 refers to Sample Setup and PacBio checklist
101-348-800 for AMPure PB purification of the polymerase-bound complexes.
That optional cleanup is separate from the 0.45× purification immediately
after hairpin ligation. The selected view follows the no-complex-cleanup
option of Sample Setup and carries the bound complex into diffusion loading.
The exact checklist URL returned HTTP 404 on December 20, 2026, and the Wayback
availability lookup found no exact capture for that URL.
[February 2019 training slides 22 and 31](https://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Large-Insert-gDNA-Library-Prep-Customer-Training.pdf#page=22)

🟡 PacBio’s [Express Template Prep 2.0 multiplexed microbial training](https://web.archive.org/web/20240423100327id_/http://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Multiplexed-Microbial-Library-Prep-Customer-Training.pdf#page=14) identifies Sequencing Primer v4 as the primer supplied with Barcoded Overhang Adapter Kits 8A and 8B on slide 12 and depicts the primer sequence on slide 14. The January 2019 large-insert guide names the same primer for the unbarcoded Overhang Adapter v3 route. The October 2018 kit table identifies its stock as 101-654-600. The model shows this primer in the annealing step and infers a local complementary segment on one loop. Its location in the complete unbarcoded hairpin remains unassigned.

The polymerase traverses the forward insert, opposite hairpin, reverse-complement insert and first hairpin repeatedly to support circular consensus sequencing.

Sample Setup can also specify pre-extension before data acquisition. If
chosen, the instrument starts synthesis and replaces the sequencing reagents
before recording. The generic library specifies neither that setting nor
the first recorded base. [SMRT Link v6 Sample Setup, printed pp. 8–9](https://www.pacb.com/wp-content/uploads/SMRT_Link_User_Guide_v600.pdf#page=10)

Each polymerase read follows one closed molecule. Adapter intervals separate successive
insert passes, which supply the observations for one insert consensus. The kit procedure
specifies the unbarcoded diffusion-loading route. Pass count, polymerase read length and
the consensus retained for an individual molecule depend on the sequencing movie and
the library. The February 2019 training slide 23 reproduces the relevant table from
101-461-600 Version 05 draft. It recommends 2–8 pM on plate for the Express 2.0
non-size-selected diffusion library and lists 10-hour movies. The full copy of the
card recovered from the same historical URL prints Version 11, November 2020, and
is a separately dated reference. [Travers et al., template structure and analysis](https://doi.org/10.1093/nar/gkq543)

## 6. Open questions

- Complete Overhang Adapter v3 body and exact primer landing coordinates.
- Library-specific primer/polymerase concentrations from the Sample Setup calculation.
- The optional BluePippin size selection and 1X AMPure PB branch is described here but not
  drawn as a graph branch.

### Preserve the saved AMPure supernatant

PacBio procedure 101-693-800 v01, p. 15, instructs the reader to save the cleared 0.45× AMPure supernatant in a separate tube. The selected bead fraction is washed and then eluted. The graph records the saved supernatant separately from discarded washes and spent beads. It uses the 11 µL elution documented for the route without further size selection.

The defining guide, p. 16, directs a 1 µL eluate aliquot to a separate 1:10 dilution for the Qubit dsDNA HS assay. The retained library goes to primer annealing. The actual loading concentration and acquired pass lengths depend on sample setup and the run. [PacBio Express 2.0 large-insert gDNA training](https://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Large-Insert-gDNA-Library-Prep-Customer-Training.pdf)

The end-prepared insert shows both 3′ dA overhangs before ligation. The open workflow
shows that the AMPure PB pellet first holds the closed templates and elution
then transfers the templates into the retained liquid for annealing. The separate
Qubit aliquot and saved fractions appear in the full preparation view.

### Local primer window and Sequel loading

The Primer v4 contact is shown between unresolved flanks of the same
hairpin strand. The inferred extension direction follows the 3′ end of
the bound primer; the full loop sequence and position relative to the insert
remain open. The bound library is presented for Sequel diffusion loading,
as prescribed for this primer on page 19. Sequel Sample Setup takes the
measured library concentration, available volume, average insert size,
primer, binding kit and diffusion selection to generate conditions for
both annealing and binding. Sample Setup offers an optional internal
control. The generic library has no assigned control or specific run
settings.
[PacBio Procedure 101-693-800 v01, p. 19](https://public-pages-files-2025.frontiersin.org/articles/705973/file/data_sheet_1.pdf/705973_supplementary-materials_datasheets_1_pdf/1#page=19)
· [PacBio SMRT Link v6 Sample Setup, pp. 8–9](https://www.pacb.com/wp-content/uploads/SMRT_Link_User_Guide_v600.pdf#page=10)

The two barcoded adapter designs on slide 14 share the same 27-base loop
around the 15-base Primer v4 contact. The printed sequences and the
loop-to-stem junction in each diagram support this common comparator.
The adjacent stems and barcode regions differ. The exact loop-to-insert
register and the remaining hairpin bases of unbarcoded Overhang Adapter
v3, 101-654-000, are still unassigned.
[PacBio 101-742-600 Version 04, slide 14](https://web.archive.org/web/20240423100327id_/http://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Multiplexed-Microbial-Library-Prep-Customer-Training.pdf#page=14)

### Archived Sequel comparison

Leung et al. used Express 2.0 for endogenous fly genomic DNA with Sequel
Binding and Sequencing Kits 3.0 and 10-hour Sequel acquisitions. Their
methods report analyzing original subreads and scraps BAM files. ENA
links the cited project PRJNA948012 to the three Sequel runs SRR23949364,
SRR23949365 and SRR23949366, with no submitted-file paths listed. The
NCBI public inventory for the matching *D. kikkawai* run SRR23949366
lists a normalized SRA object and no BAM file. This record leaves the
library's use of the no-additional-size-selection branch and the exact
primer stock and register open. No reads were sampled, and the comparison
does not assign any of the unbarcoded hairpin bases.
[Leung et al., PacBio long-read sequencing and Data availability](https://doi.org/10.1093/g3journal/jkad191)
· [ENA PRJNA948012](https://www.ebi.ac.uk/ena/browser/view/PRJNA948012)
· [NCBI SRR23949366](https://www.ncbi.nlm.nih.gov/sra/SRR23949366)

## Standard SMRTbell hairpin (2026-12-20)

Under the 2026-12-20 standard-chemistry rule, both caps are drawn with the widely published
SMRTbell overhang hairpin: 8-base TCTCTCTC stem and the 27-base loop
(`{{= smrtbell2.BARCODED_REFERENCE_LOOP }}`) that PacBio's own Express 2.0 training prints for
its barcoded adapters. 🟡 PacBio does not print the Overhang Adapter v3 body, so the hairpin and
the Primer v4 contact on its loop are inferred. Request #222 was withdrawn.

## Round 2026-12-20 prose review (unresolved-primers queue)

🟡 The readout no longer uses the generic "read orientation and cycle boundaries
unresolved" table. Because the hairpins are drawn as the standard SMRTbell overhang
hairpin (`lib/pacbio.py`, inferred under the 2026-12-20 standard-chemistry rule,
kit Express 2.0 with Overhang Adapter v3 101-654-000), the read path is determined:
Sequencing Primer v4 pairs once within the 27-base loop, the polymerase extends into
the stem, the adapter dT and the insert, and successive passes alternate strands.
The local primer window now shows the flanking standard-hairpin bases instead of
unknown placeholders. PacBio still does not print the Overhang Adapter v3 body
itself; that is why the hairpin remains marked inferred.
