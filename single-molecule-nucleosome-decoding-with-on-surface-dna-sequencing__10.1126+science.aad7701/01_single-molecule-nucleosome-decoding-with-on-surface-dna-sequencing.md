# Single-molecule nucleosome decoding with on-surface DNA sequencing — bounded source notes

Defining DOI: https://doi.org/10.1126/science.aad7701

Associated author manuscript NIHMS791916/PMC4904710; one original. Publishedfinal/SI chemistry equivalence unverified.

🟢 Main35–59/Fig1A/Fig4A: isolate MNase-digested mononucleosomes, ligate fluorescent biotinylated oligonucleotide adaptors at freeDNAends, glycerol-gradientpurify **adapter-ligated mononucleosomes**, and capture on PEG-streptavidin slides. Source does not justify generic endrepair/ligation-stock/biotinposition/wholeadapterdefaults; complete ligation geometry remains unavailable.

🟢 Surface nucleosome positions are first imaged by TIRF; the **adapter fluorophore is chemically cleaved** before fluorescent histone-antibody measurements. SourceprototypeAlexa555 adapter label andAlexa647 antibody label describe distinct physical label stocks; exact linkage/endposition unassigned. Repeated antibody binding/dissociation is recorded over time rather than permanently barcode-labeling DNA; modification calls are computational from observations. SelectedESC H3K27me3/H3K4me3 sequencing branch is distinct from other specimen/drugtreatment/peptide-control applications, not multiple protocols.

🟢 For on-surface DNA sequencing, increase salt to evict histoneoctamers **while retaining double-stranded nucleosomalDNA** at the same mapped surfacecoordinates. USER excises uracils specifically incorporated into the **non-biotinylated adapter strand**, exposing the known sequencing-primer site. Exact dUpositions/wholeends/remainingstrandintervals and release yields are unassembled; do not remove the biotinylated anchoring strand by analogy with another USERadapter.

🟢 A complementary primer is hybridized; Fig4A describes DNA labelAlexa647/primerlabelAlexa555 in a binding image. Exact label locations/primersequence and complete sequencingcycle recipe remain unavailable to this pass. Source directsinglemoleculeSBS repeats nucleotideaddition, then cleavageoffluorescentlabelandterminator. No PCR or Illumina library finishing/readmask is invented. Sameflowcell x-ycoordinate integrates antibody-imaging history and DNA read computationally; x-ycoordinates are not DNAsequencebarcodes or UMIs. Surface binding is physical; alignment/assignment is computational.

🟡 Private graph preserves actual modified reagent classes (fluorescentbiotinadapter plus dU-containing nonbiotinated strand), glycerolselectedsurface preparation, dye removal before antibodyimaging, retainedDNA versus evictedhistones, USER specificity and subsequent on-surface sequencing. Sequence/end/modification coordinates, ligase/imaging/USER stock formulations, complete platform mechanics and actual analytical/loading allocations remain unassembled. SourceSI index says MaterialsMethods/FigsS1–14; actualDOCX failed, so no sequence/sourceabsence assertion or detailed vendor/predecessor recipe inherited.

Source investigation closed at selected1/1/3originals beforeimplementation. Mandatorybundle scraper run; sourcefacts followed toselectedoriginals, inaccessibleoligos notcalledabsent.

Deferred:

- ActualMaterialsMethods/FigsS1–14 DOCX source needed; source index does not disclose wholeadapter table body.
- Main citedsinglemoleculeSBSref22 original and complete surface/imaging/fluorophore-cleavage recipes ordinaryunread.
- FullnativeDNAends/modifiedadapter/primersequence/capturestoichiometry/readgeometry remain unassembled.


The associated manuscript's Fig. 4A places USER digestion on the retained
surface DNA after histone eviction. The model now represents the strand-specific
digestion and sends the exposed, still-tethered template to primer hybridization.
The figure establishes exposure of the primer site. Cleavage positions and
physical recovery or retention of the excised material remain open.

## Private surface-DNA handoff

The associated manuscript, Figure 4A and the on-surface sequencing
paragraph, describe double-stranded DNA remaining on the slide after
histone eviction. USER then exposes an adapter interval on that
retained DNA, followed by complementary primer annealing. The private
workflow now draws the local duplex, the exposed interval and the
primer-bound state in sequence. Region widths are schematic and no
biotin position, cleavage coordinates or ordered oligo sequence is
assigned. The complete Materials and Methods supplement and the exact
single-molecule sequencing chemistry remain open.
[Associated manuscript and Figure 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC4904710/)

Figure 4A identifies USER action on the non-biotinylated adapter strand after the histones are evicted. The graph distinguishes the glycosylase and Endonuclease VIII roles in the NEB M5505 reference formulation while keeping both in one preparation. The study stock catalog version, exact cleavage coordinates and fate of released fragments remain open.

[NEB USER enzyme M5505](https://www.neb.com/en/products/m5505-user-enzyme)

## Sequencing readout and surface material

Figure 1A panel 4 distinguishes the adaptor fluorophore released by
chemical cleavage from the nucleosome that remains captured for antibody
imaging. The graph now tracks the cleaved fluorophore separately and leaves
its later fate open. The readout leads with the two illustrated SBS cycles
in Figure 4A panel 4 and the coordinate join in panel 5. The open route
follows the tethered DNA from histone eviction through strand-specific
USER treatment to primer binding and imaging. Nucleosome isolation,
surface capture and antibody imaging appear in their own disclosure. The
original supplement is still required to establish full surface adapter,
priming and acquisition geometry. [Associated manuscript, Figures 1A and 4A](https://pmc.ncbi.nlm.nih.gov/articles/PMC4904710/)

## Tethered strand before and after primer-site exposure

Figure 4A shows DNA remaining on the slide after histone eviction.
The complementary, uracil-bearing adapter span covers the priming
interval before cleavage. The retained strand is drawn with the
same inferred Figure 4 adapter sequence on both sides of that
reaction. The model records the cleaved material separately and
keeps its recovery and fragment boundaries open. The sequencing
primer binds to the newly exposed interval.
[Associated article, Fig. 4A](https://pmc.ncbi.nlm.nih.gov/articles/PMC4904710/)
[Issued US11479805B2, Fig. 4 and SEQ IDs 4–6](https://patents.google.com/patent/US11479805B2/en)

## 2026-12-20 hold review attempt: `strand_fates`

The graph hold `strand_fates` (native surface adapter, uracil chemistry, ligation and tether
geometry, SBS acquisition) needs the original Materials and Methods supplement. Retrieval was
attempted for the published Science Supplementary Materials
(https://www.science.org/doi/suppl/10.1126/science.aad7701, Cloudflare challenge, HTTP 403) and
the PMC author-manuscript supplement through Europe PMC (HTTP 500/403). pmc.ncbi.nlm.nih.gov is
under an active fetcher cool-down and was not requested. 🔴 Neither supplement was read; the hold
stays uncovered and the page remains a disabled private preview. No absence claim is made.
Next: an interactive browser download of the Science supplement into the source directory,
recorded in `MANIFEST.tsv`, then `get_sources.py --revalidate`.
