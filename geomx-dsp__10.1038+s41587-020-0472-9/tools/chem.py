"""GeoMx DSP NGS readout page model."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import digital_spatial_tags as dsp
from chemdraw import Scene
from pcr import PCRGeometry
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            Disposition, SourceClaim, SourceDiscrepancy, StepKind, Terminal)


TITLE = "GeoMx DSP — photocleaved spatial tags with NGS readout"
NOTES = "01_geomx_dsp.html"
SOURCE = ('Defining method: <a href="https://doi.org/10.1038/s41587-020-0472-9">'
          'Merritt et al., <i>Nature Biotechnology</i> (2020)</a>. Library preparation: '
          '<a href="https://www.brukerspatialbiology.com/wp-content/uploads/2022/06/'
          'MAN-10153-01-GeoMx-DSP-NGS-Readout-User-Manual.pdf">GeoMx DSP NGS Readout '
          'User Manual MAN-10153-01</a>.')
SUMMARY = ("Patterned UV releases target-identifying synthetic tags from a selected "
           "tissue area. A well-specific unique-dual-index PCR preserves that AOI, while "
           "a 12-nt RTS ID identifies the RNA or protein target and a 14-nt UMI counts molecules.")
CAVEAT = ("The vendor publishes the construct order and exact lengths but not the tag or "
          "Seq Code bases. Canonical TruSeq bases are shown with inferred styling solely "
          "to explain standard-primer binding; UMI, RTS-ID and UDI values remain placeholders.")
FINAL_LIBRARY, SEQ_PRIMERS = dsp.library()
READ_LENGTHS = {"Read 1": 27, "Index 1 (i7)": 8, "Index 2 (i5)": 8, "Read 2": 27}
SHOW_READ_CONTENT = True
FINAL_CAPTION = ("Vendor-published final order and lengths. Inferred canonical adapter "
                 "bases are visibly marked; the central 14-nt UMI and 12-nt target ID, "
                 "and the two AOI indexes, are structured features with undisclosed values.")
SEQUENCING_INTRO = ("MAN-10153-01 specifies paired-end 2×27 plus two 8-cycle index "
                    "reads. Read 1 sees UMI then RTS ID; Read 2 sees RTS ID then UMI. "
                    "Index 2 orientation depends on the Illumina instrument workflow. "
                    "The defining article's own runs used longer reads (MiSeq 2×75 or "
                    "NextSeq 2×37); see the source note above.")


def oligos():
    return ()


def final_rows():
    return dsp.final_rows(FINAL_LIBRARY)


def seqcode_template(tag):
    scene = Scene()
    scene.strand("tag", list(tag), label="Rehydrated photocleaved single-stranded tag")
    for number in (1, 2):
        scene.mark("tag", f"proprietary SPR{number} PCR handle",
                   f"SPR{number} Seq Code primer region")
    return scene

def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    tissue=graph.input("tissue","fixed tissue with target molecules",
                       MaterialKind.BIOLOGICAL,primary=True)
    probe=graph.input("probe","affinity probe carrying a photocleavable DSP tag",
                      MaterialKind.MOLECULAR)
    bound=graph.product("bound","probe-bound fixed tissue",MaterialKind.MOLECULAR,
                        state=tuple(dsp.probe_rows()))
    graph.react("bind_probe","Bind target-specific tagged probes in tissue",
                StepKind.GENERIC,
                ((tissue,InputRole.TEMPLATE),(probe,InputRole.STRUCTURAL)),
                (bound,),changes_molecule=False)
    uv=graph.input("patterned_uv","patterned UV cleavage condition",MaterialKind.CONDITION)
    tags=graph.product("tags","photocleaved tags collected from one AOI",
                       MaterialKind.MOLECULAR,state=dsp.photocleaved_tag())
    residual=graph.product("residual_tissue","residual tissue-bound probe material",
                           MaterialKind.WASTE)
    graph.react("photocleave","Release synthetic tags from the selected AOI",
                StepKind.CHEMICAL_CONVERSION,
                ((bound,InputRole.TEMPLATE),(uv,InputRole.CONDITION)),(tags,residual))
    graph.discard(residual,"tissue-bound probe remnants are not part of the collected library")
    # MAN-10153-01 Library Preparation steps 3-7 (Table 5): the collection plate is
    # dried (bench overnight or 65 C, 1 h, lid open) and rehydrated in nuclease-free
    # water (10 uL RNA, 80 uL protein) before 4 uL enters each PCR well.
    drydown=graph.input("drydown_rehydration",
                        "dry-down (65 °C 1 h or overnight) and rehydration in water "
                        "(10 µL RNA / 80 µL protein, 10 min RT)",MaterialKind.CONDITION)
    rehydrated=graph.product("rehydrated_tags","rehydrated AOI aspirate in one plate well",
                             MaterialKind.MOLECULAR,state=dsp.photocleaved_tag())
    graph.react("rehydrate","Dry down the collection plate and rehydrate each aspirate",
                StepKind.GENERIC,
                ((tags,InputRole.TEMPLATE),(drydown,InputRole.CONDITION)),
                (rehydrated,),changes_molecule=False)
    aliquot=graph.product("seqcode_aspirate","Aspirate aliquot transferred from the AOI well",
                          MaterialKind.MOLECULAR,state=rehydrated.state)
    rest=graph.product("aspirate_remainder","Untransferred collection-well aspirate",
                       MaterialKind.MOLECULAR,state=rehydrated.state)
    graph.react("allocate_seqcode","Transfer the aspirate aliquot into the PCR plate",
                StepKind.SPLIT,((rehydrated,InputRole.TEMPLATE),),(aliquot,rest),
                changes_molecule=False,source=SOURCE)
    graph.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,
                                 "The readout guide does not assign a downstream fate here."))
    primers=graph.input("seqcode_primer_well","Matching GeoMx Seq Code Primer Plate well",
                        MaterialKind.MOLECULAR,source=SOURCE)
    i5=graph.product("i5_primer","i5 Seq Code contribution from that well",
                     MaterialKind.OLIGO,inferred=True)
    i7=graph.product("i7_primer","i7 Seq Code contribution from that well",
                     MaterialKind.OLIGO,inferred=True)
    graph.react("seqcode_well_contents","Account for both Seq Code primers in the transferred well stock",
                StepKind.GENERIC,((primers,InputRole.TEMPLATE),),(i5,i7),
                changes_molecule=False,source=SOURCE)
    polymerase=graph.input("pcr_polymerase",
                           "GeoMx 5X PCR Master Mix (composition not disclosed; Table 6 "
                           "program begins with 37 °C 30 min UDG incubation, 50 °C 10 min "
                           "UDG deactivation)",MaterialKind.CATALYST)
    amplified=graph.product("amplified",FINAL_LIBRARY.name,MaterialKind.LIBRARY,
                            state=FINAL_LIBRARY,inferred=True,
                            source=SOURCE+" (canonical TruSeq arms inferred)")
    graph.react("seqcode_pcr","UDG pre-incubation, then 18-cycle PCR with the AOI-specific unique-dual-index pair",
                StepKind.PCR,
                ((aliquot,InputRole.TEMPLATE),(i5,InputRole.STRUCTURAL),
                 (i7,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),
                (amplified,),geometry=PCRGeometry.unavailable(
                    seqcode_template(aliquot.state),
                    reason="Manual Figure 2 identifies both terminal SPR regions on the incoming tag. Exact Seq Code sites and oligo sequences remain open."))
    peers=graph.input("other_rp_wells","PCR product aliquots from the other wells",
                      MaterialKind.MOLECULAR)
    pooled=graph.product("pooled_amplicons","GeoMx DSP PCR product pool before bead recovery",
                         MaterialKind.MOLECULAR,state=FINAL_LIBRARY,inferred=True)
    graph.react("pool_wells","Combine the per-well PCR product aliquots",StepKind.POOL,
                ((amplified,InputRole.TEMPLATE),(peers,InputRole.TEMPLATE)),(pooled,),
                changes_molecule=False)
    library=pooled
    cleanup_scope=[]
    for repeat, recovered_id in ((1,"first_ampure_eluate"),(2,"library")):
        step=f"cleanup_{repeat}"
        beads=graph.input(f"ampure_{repeat}",f"1.2× AMPure XP for pass {repeat}",
                          MaterialKind.SELECTION)
        recovered=graph.product(recovered_id,f"GeoMx DSP pool recovered after AMPure pass {repeat}",
                                MaterialKind.LIBRARY,state=FINAL_LIBRARY,inferred=True)
        cleanup_waste=graph.product(f"cleanup_waste_{repeat}","Excluded bead supernatant and washes",
                                    MaterialKind.WASTE)
        graph.react(step,f"Recover the pooled library by AMPure pass {repeat}",StepKind.CLEANUP,
                    ((library,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),
                    (recovered,cleanup_waste),changes_molecule=False)
        graph.discard(cleanup_waste,"Physical bead-cleanup fractions.")
        cleanup_scope.extend((step,beads.id))
        library=recovered
    # Merritt 2020 published Online Methods, "Next-generation sequencing readout for
    # photocleaved oligonucleotide counting" (publisher PDF, read 2026-10-17): same PCR
    # (4 uL aspirate, 1 uM i5/i7, 1x NSTG master mix, 37 C 30 min, 50 C 10 min, 18
    # cycles, two 1.2x AMPure XP) but MiSeq 2x75 or NextSeq 2x37 runs.
    graph.annotate(SourceDiscrepancy(
        "library","Run length: defining article versus commercial manual",
        (SourceClaim("Merritt et al. 2020, Online Methods, 'Next-generation sequencing "
                     "readout for photocleaved oligonucleotide counting'",
                     "Libraries were paired-end sequenced on a MiSeq (2 × 75) or "
                     "NextSeq (2 × 37) instrument."),
         SourceClaim("MAN-10153-01 (April 2022), sequencing run settings",
                     "Paired-end Read 1 = 27, Index 1 = 8, Index 2 = 8, Read 2 = 27.")),
        "The page draws the commercial 2×27 run with two 8-cycle index reads, because "
        "the page describes the commercial Seq Code library prepared per MAN-10153-01.",
        "The article and manual agree on the PCR program and cleanups; only the run "
        "length differs. The 26 informative tag bases fit within all three read lengths.",
        "The article does not state its index-read lengths or whether its prototype tag "
        "arms equal the commercial SPR1/SPR2 lengths."))
    graph.sequence(library,SequencingPlan(
        library=FINAL_LIBRARY, primers=tuple(SEQ_PRIMERS),
        acquired_roles=tuple(READ_LENGTHS), read_lengths=READ_LENGTHS,
        read_length_basis="recommended",
        limitation="Commercial MAN-10153-01 run settings. The defining study used other "
                   "paired-end settings and did not report its index cycle counts.",
    ))
    graph.declare_reviewed_scope((
        "tissue","probe","bind_probe","patterned_uv","photocleave",
        "drydown_rehydration","rehydrate","allocate_seqcode","seqcode_primer_well",
        "seqcode_well_contents","i5_primer",
        "i7_primer","pcr_polymerase","seqcode_pcr","other_rp_wells","pool_wells",*cleanup_scope,"library"),SOURCE)
    return graph.require_publishable()
