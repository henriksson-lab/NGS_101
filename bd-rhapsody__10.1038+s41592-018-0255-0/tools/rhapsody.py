"""Construct model for the documented BD Rhapsody WTA alpha workflow.

Provenance.  The platform paper (Yoon et al., Nat Methods 2019) is a kit user and prints
no Rhapsody oligo.  The one real sequence drawn here, `RANDOMER_HANDLE`, is printed by BD
itself in the Whole Transcriptome Analysis Alpha Protocol 23-21179-00 (12/2018), a vendor
document mirrored in the scg_lib_structs repository under `data/BD/` (the manifest records
the mirrored copy and the hand-fetched one as md5-identical, so it is an ordinary vendor
original whichever name it sits under).

The remaining bead details are unresolved in the checked sources.  The BD instrument user guide (Doc ID
214062 Rev. 2.0) gives only the cartoon order `Univ | CL | UMI | poly(T)` with the legend
"Univ: universal oligo; CL: cell label; UMI: Unique Molecular Identifier" -- an order, not
bases and not lengths.  The checked guides give no bead bases, cell-label or UMI length, no
Universal Oligo sequence and no library-primer sequence, so those are symbolic placeholders created
`inferred=True`; the drawing therefore claims no width for them.

The scg_lib_structs drawn page is **not** a source here: it is inspiration only, nothing
is taken from it, and agreement with it is not verification.  Its own author describes its
bead and primer sequences as an educational guess reconstructed from read data, which is
not a vendor or author statement; an earlier revision of the research note reproduced
them, and they are no longer asserted anywhere.
"""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import Construct,Scene,Segment,feature, revcomp
from pcr import PCRGeometry
from protocol_graph import (InputRole,MaterialKind,ProtocolGraph,SequencingPlan,SourceClaim,
                            SourceDiscrepancy,StepKind,Disposition,Terminal)

CELL_LABEL=feature("cell_label","cell_barcode","whitelist",whitelist="bd-rhapsody-cell-label-set")
UMI_FEATURE=feature("umi","umi","random")
FEATURES={"cell label":CELL_LABEL,"cell label'":CELL_LABEL,"UMI":UMI_FEATURE,"UMI'":UMI_FEATURE}

# Printed by BD in Whole Transcriptome Analysis Alpha Protocol 23-21179-00 (12/2018).
RANDOMER_HANDLE="TCAGACGTGTGCTCTTCCGATCT"
RANDOM_NT=9
DRAWN_POLYT=15  # visual tract only; BD does not publish the bead oligo's exact sequence

def _s(n,t,g=None,**kw):
    kw.setdefault("feature",FEATURES.get(n)); return Segment(n,t,g,**kw)

def bead_capture_segments():
    """BD's published cartoon order only; every unresolved region is symbolic.

    BD gives neither bases nor lengths for the universal region, cell label or UMI, so
    each is a symbolic placeholder: the drawing must not imply a cycle count BD has not
    published.
    """
    return [_s("bead universal region","[UNIVERSAL OLIGO]",inferred=True,placeholder=True),
            _s("cell label","[CELL LABEL]","cbc",inferred=True,placeholder=True),
            _s("UMI","[UMI]","umi",inferred=True,placeholder=True),
            _s("poly(T)","T"*DRAWN_POLYT,inferred=True)]

def randomer_segments():
    return [_s("published R2-side handle",RANDOMER_HANDLE,"r2"),
            _s("random N9","N"*RANDOM_NT,placeholder=True)]

def capture_scene():
    mrna=[_s("mRNA body","XXXXXXXXXXXX",placeholder=True),
          _s("poly(A)","A"*DRAWN_POLYT)]
    sc=Scene();sc.strand("mRNA",mrna,label="mRNA")
    sc.anneal("bead oligo",bead_capture_segments(),to="mRNA",
              pair=("poly(T)","poly(A)"),label="bead oligo")
    sc.arrow("bead oligo","reverse transcriptase")
    return sc

def bead_cdna():
    return Construct([*bead_capture_segments(),
                      _s("first-strand cDNA","XXXXXXXX...XXXXXXXX",placeholder=True)],
                     name="bead-bound first-strand cDNA")

def random_priming_scene():
    template=[_s("bead-proximal cDNA","XXXXXXXX...XXXXXXXX",placeholder=True),
              _s("random site","XXXXXXXXX",placeholder=True)]
    sc=Scene();sc.strand("first strand",template,label="bead-bound cDNA")
    sc.anneal("Randomer",randomer_segments(),to="first strand",
              pair=("random N9","random site"),label="Randomer")
    sc.arrow("Randomer","Klenow exo-")
    return sc

def rpe_product():
    return Construct([*randomer_segments()[:-1],
                      _s("random-primed cDNA","XXXXXXXX...XXXXXXXX",placeholder=True),
                      _s("poly(A) copy","AAA",placeholder=True),
                      _s("UMI'","[UMI]","umi",inferred=True,placeholder=True),
                      _s("cell label'","[CELL LABEL]","cbc",inferred=True,placeholder=True),
                      _s("bead universal complement","[UNIVERSAL OLIGO]",inferred=True,
                         placeholder=True)],name="released RPE product")

def final_library():
    return Construct([
        _s("unresolved P5/Read-1 arm","[P5 / READ 1 ARM]",inferred=True,placeholder=True),
        _s("cell label","[CELL LABEL]","cbc",inferred=True,placeholder=True),
        _s("UMI","[UMI]","umi",inferred=True,placeholder=True),
        _s("poly(T)/cDNA","TTTXXXXXXXX...XXXXXXXX",placeholder=True),
        _s("published Randomer handle",RANDOMER_HANDLE,"r2"),
        _s("unresolved index/P7 arm","[i7 / P7 ARM]",inferred=True,placeholder=True),
    ],name="BD Rhapsody WTA library boundary")

def _validate():
    if "".join(s.top for s in randomer_segments()) != RANDOMER_HANDLE+"N"*RANDOM_NT:
        raise ValueError("Randomer no longer matches the BD alpha protocol")
    capture_scene().rows();random_priming_scene().rows()
_validate()

def spri_cleanup(graph, template, key, label):
    beads = graph.input(key + "_beads", "SPRIselect", MaterialKind.SELECTION)
    eluate = graph.product(key + "_eluate", "Recovered DNA eluate", MaterialKind.MOLECULAR,
                           state=template.state, inferred=template.inferred, source=template.source)
    waste = graph.product(key + "_removed", "Separated cleanup fractions", MaterialKind.WASTE)
    graph.react(key, label, StepKind.CLEANUP,
                ((template, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (eluate, waste))
    graph.discard(waste, "The guide carries the eluate forward.")
    return eluate


def protocol_graph():
    source=("Chemistry authority: BD Whole Transcriptome Analysis Alpha Protocol "
            "23-21179-00 (December 2018); application paper (catalogue identity, not platform-development authority): "
            "https://doi.org/10.1038/s41592-018-0255-0")
    graph=ProtocolGraph("BD Rhapsody WTA",authority=source)
    cells=graph.input("cells","single-cell suspension",MaterialKind.BIOLOGICAL,primary=True)
    beads=graph.input("capture_beads","cell-labelled capture beads (bases unverified)",
                      MaterialKind.ADAPTER,state=tuple(bead_capture_segments()),
                      inferred=True,source=source+" (exact bead sequence unresolved in checked guides)")
    microwells=graph.input("microwells","BD microwell array",MaterialKind.CONDITION)
    captured=graph.product("captured_rna","microwell-confined bead-captured poly(A) RNA",
                           MaterialKind.MOLECULAR,state=capture_scene(),inferred=True,
                           source=source+" (bead bases unresolved in checked guides)")
    empty=graph.product("empty_wells","unproductive cell/bead loading outcomes",
                        MaterialKind.WASTE)
    graph.react("partition_capture","INFERRED — Load cells and beads into microwells (the checked guide gives bead region order, not bases or lengths)",StepKind.PARTITION,
                ((cells,InputRole.TEMPLATE),(beads,InputRole.STRUCTURAL),
                 (microwells,InputRole.CONDITION)),(captured,empty))
    graph.discard(empty,"wells without a productive cell-bead pairing do not yield library")
    rt=graph.input("reverse_transcriptase","reverse transcriptase",MaterialKind.CATALYST)
    first=graph.product("first_strand",bead_cdna().name,MaterialKind.MOLECULAR,
                        state=bead_cdna(),inferred=True,
                        source=source+" (bead-proximal bases unresolved)")
    graph.react("reverse_transcribe","INFERRED — Synthesize bead-barcoded first-strand cDNA",
                StepKind.REVERSE_TRANSCRIPTION,
                ((captured,InputRole.TEMPLATE),(beads,InputRole.STRUCTURAL),
                 (rt,InputRole.CATALYST)),(first,))
    exonuclease=graph.input("exonuclease","Exonuclease I",MaterialKind.CATALYST)
    alkali=graph.input("rna_removal","RNA-removal condition",MaterialKind.CONDITION)
    cleaned=graph.product("cleaned_first_strand","RNA-free bead-bound first-strand cDNA",
                          MaterialKind.MOLECULAR,state=bead_cdna(),inferred=True,
                          source=source+" (bead-proximal bases unresolved)")
    cleanup_waste=graph.product("cleanup_waste","unused capture oligos and removed RNA",
                                MaterialKind.WASTE)
    graph.react("cleanup","INFERRED — Remove unused capture oligos and RNA",StepKind.CLEANUP,
                ((first,InputRole.TEMPLATE),(exonuclease,InputRole.CATALYST),
                 (alkali,InputRole.CONDITION)),(cleaned,cleanup_waste))
    graph.discard(cleanup_waste,"unused oligos and RNA are excluded from RPE products")
    randomer=graph.input("randomer","published BD Randomer",MaterialKind.OLIGO,
                         state=tuple(randomer_segments()))
    klenow=graph.input("klenow","Klenow exo-minus polymerase",MaterialKind.CATALYST)
    extended=graph.product("rpe_product","RPE preparation before release from beads",MaterialKind.MOLECULAR,
                           state=rpe_product(),inferred=True,
                           source=source+" (universal bead-arm complement unresolved)")
    graph.react("random_extension","INFERRED — Extend the random primer toward the bead (the Randomer is printed; copied bead bases remain unverified)",
                StepKind.EXTENSION,
                ((cleaned,InputRole.TEMPLATE),(randomer,InputRole.STRUCTURAL),
                 (klenow,InputRole.CATALYST)),(extended,))
    heat = graph.input("rpe_release_condition", "Heat release and magnetic separation",
                       MaterialKind.CONDITION)
    released = graph.product("released_rpe", "RPE supernatant collected from the magnet",
                             MaterialKind.MOLECULAR, state=extended.state,
                             inferred=True, source=extended.source)
    beads_left = graph.product("release_beads", "Leftover capture beads", MaterialKind.MOLECULAR)
    graph.react("rpe_release", "Heat-release RPE products and collect the supernatant",
                StepKind.EXTRACTION, ((extended, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (released, beads_left))
    graph.mark_terminal(Terminal(beads_left.id, Disposition.UNRESOLVED,
                                 "The guide allows optional bead storage."))
    purified_rpe = spri_cleanup(graph, released, "rpe_cleanup", "Purify released RPE material")
    universal=graph.input("universal_oligo","Universal Oligo (bases unverified)",MaterialKind.OLIGO,
                          inferred=True,source=source+" (sequence unresolved)")
    rpe_reverse=graph.input("rpe_reverse","BD AbSeq Primer",MaterialKind.OLIGO,
                            inferred=True,source=source+" (sequence unresolved)")
    rpe_mix_stock = graph.input("rpe_polymerase", "BD PCR MasterMix for RPE PCR",
                                MaterialKind.MOLECULAR, source=source + "; RPE PCR Mix")
    mix_source = source + "; BD Rhapsody WTA alpha guide, Performing RPE PCR, steps 1–3"
    prepared_mix = graph.product("rpe_pcr_mix", "Purified RPE product in the prepared PCR mixture",
                                 MaterialKind.MOLECULAR, state=purified_rpe.state, inferred=True)
    graph.react("prepare_rpe_pcr", "Add one prepared primer and master-mix allocation to the RPE eluate",
                StepKind.GENERIC,
                ((purified_rpe, InputRole.TEMPLATE), (universal, InputRole.STRUCTURAL),
                 (rpe_reverse, InputRole.STRUCTURAL), (rpe_mix_stock, InputRole.STRUCTURAL)),
                (prepared_mix,), changes_molecule=False, source=mix_source)
    graph.declare_reviewed_scope(("prepare_rpe_pcr",), mix_source)
    aliquots = [
        graph.product(f"rpe_pcr_tube_{n}", f"Aliquot of prepared RPE PCR mix in tube {n}",
                      MaterialKind.MOLECULAR, state=prepared_mix.state)
        for n in (1, 2)
    ]
    graph.react("split_rpe_pcr", "Allocate RPE material by splitting the prepared PCR mix",
                StepKind.SPLIT, ((prepared_mix, InputRole.TEMPLATE),), aliquots,
                changes_molecule=False, source=mix_source)
    products = []
    rpe_program = graph.input("rpe_pcr_program", "Source 13-cycle program for both RPE PCR tubes",
                              MaterialKind.CONDITION, source=mix_source + " and step 4")
    graph.declare_reviewed_scope((rpe_program.id,), mix_source + " and step 4")
    for n, aliquot in enumerate(aliquots, start=1):
        product = graph.product(f"amplified_rpe_{n}", f"Amplified RPE in tube {n}",
                                MaterialKind.MOLECULAR, state=aliquot.state,
                                inferred=True, source=source + " (primer boundaries unresolved)")
        forward = graph.product(f"rpe_tube_{n}_universal", "Universal oligo carried in this tube",
                                MaterialKind.OLIGO)
        reverse = graph.product(f"rpe_tube_{n}_reverse", "AbSeq primer carried in this tube",
                                MaterialKind.OLIGO)
        polymerase = graph.product(f"rpe_tube_{n}_polymerase", "Polymerase carried from the BD PCR MasterMix",
                                   MaterialKind.CATALYST)
        mix_other = graph.product(f"rpe_tube_{n}_mix_other", "Other constituents of the carried master mix",
                                  MaterialKind.MOLECULAR)
        components = f"rpe_tube_{n}_components"
        graph.react(components, "Identify primer and master-mix contributions in this aliquot",
                    StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE),),
                    (forward, reverse, polymerase, mix_other), changes_molecule=False, source=mix_source)
        graph.declare_reviewed_scope((components,), mix_source)
        graph.react(f"rpe_pcr_{n}", f"Amplify RPE material in tube {n}", StepKind.PCR,
                    ((aliquot, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                     (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                     (mix_other, InputRole.STRUCTURAL), (rpe_program, InputRole.CONDITION)),
                    (product,), source=mix_source, geometry=PCRGeometry.unavailable(
                        aliquot.state, reason="The primers and catalyst remain co-present from the "
                        "prepared mix. Exact pairing on the recovered RPE fragment remains unresolved."))
        products.append(product)
    pooled = graph.product("pooled_rpe_pcr", "Combined RPE PCR products", MaterialKind.MOLECULAR,
                           state=products[0].state, inferred=True, source=products[0].source)
    graph.react("pool_rpe_pcr", "Combine both RPE PCR products", StepKind.POOL,
                tuple((product, InputRole.TEMPLATE) for product in products), (pooled,))
    amplified = spri_cleanup(graph, pooled, "rpe_pcr_cleanup", "Purify the combined RPE PCR product")
    index_source = source + "; BD Rhapsody WTA alpha guide, Performing WTA Index PCR, steps 1 and 4"
    index_precursor = Scene()
    retained_segments = amplified.state.segments
    randomer_handle = retained_segments[0]
    index_precursor.strand("RPE-derived strand", retained_segments,
                           label="RPE-derived orientation of purified amplicon")
    index_precursor.anneal(
        "copied Randomer interval",
        [_s("copied handle", revcomp(randomer_handle.top), "r2", inferred=True)],
        to="RPE-derived strand", pair=("copied handle", randomer_handle.name),
        label="INFERRED — complementary Randomer interval only",
    )
    index_precursor.note("copied Randomer interval",
                         "This interval is internal sequence evidence. The PCR-defined ends are unresolved.")
    diluted = graph.product("diluted_rpe", "RPE PCR product after guide-reference concentration adjustment",
                            MaterialKind.MOLECULAR, state=index_precursor, inferred=True)
    diluent = graph.input("rpe_index_diluent", "Teknova DNA Suspension Buffer, when dilution is required",
                          MaterialKind.CONDITION, source=index_source)
    graph.react("dilute_rpe_for_index_pcr", "INFERRED — adjust the recovered RPE product concentration if required",
                StepKind.GENERIC, ((amplified, InputRole.TEMPLATE), (diluent, InputRole.CONDITION)),
                (diluted,), changes_molecule=False, source=index_source)
    index_template = graph.product("rpe_index_template", "10 µL of concentration-adjusted RPE product for index PCR",
                                   MaterialKind.MOLECULAR, state=diluted.state, inferred=True)
    remainder = graph.product("rpe_index_remainder", "Any RPE product outside the PCR aliquot",
                              MaterialKind.MOLECULAR, state=diluted.state, inferred=True)
    graph.react("allocate_rpe_index_template", "INFERRED — transfer the guide-specified RPE aliquot",
                StepKind.SPLIT, ((diluted, InputRole.TEMPLATE),), (index_template, remainder),
                changes_molecule=False, source=index_source)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "The guide does not establish a downstream fate here."))
    graph.declare_reviewed_scope((diluent.id, "dilute_rpe_for_index_pcr",
                                  "allocate_rpe_index_template"), index_source)
    library_forward=graph.input("library_forward","library forward primer (bases unverified)",
                                MaterialKind.OLIGO,inferred=True,
                                source=source+" (sequence unresolved)")
    library_reverse=graph.input("library_reverse","BD Library Reverse Primer from set 1–4 (selected member and bases unverified)",
                                MaterialKind.OLIGO,inferred=True,
                                source=source+" (sequence unresolved)")
    library_pol = graph.input("library_polymerase", "BD PCR MasterMix for WTA Index PCR",
                              MaterialKind.MOLECULAR, source=source + "; WTA Index PCR Mix")
    index_water = graph.input("index_pcr_water", "Nuclease-free water in WTA Index PCR Mix",
                              MaterialKind.CONDITION, source=index_source)
    prepared_index = graph.product("prepared_index_mix", "Selected single-library WTA Index PCR mix",
                                   MaterialKind.MOLECULAR)
    graph.react("prepare_index_mix", "Prepare the mix including one Library Reverse Primer",
                StepKind.GENERIC, ((library_pol, InputRole.TEMPLATE),
                                   (library_forward, InputRole.STRUCTURAL),
                                   (library_reverse, InputRole.STRUCTURAL),
                                   (index_water, InputRole.CONDITION)), (prepared_index,),
                changes_molecule=False, source=index_source)
    graph.declare_reviewed_scope((index_water.id, "prepare_index_mix"),
                                 index_source + "; WTA Index PCR Mix table")
    index_forward = graph.product("prepared_index_forward", "Forward primer carried in WTA Index PCR mix",
                                  MaterialKind.OLIGO)
    index_reverse = graph.product("prepared_index_reverse", "Reverse primer carried in WTA Index PCR mix",
                                  MaterialKind.OLIGO)
    index_enzyme = graph.product("prepared_index_enzyme", "PCR catalyst carried in WTA Index PCR mix",
                                 MaterialKind.CATALYST)
    graph.react("index_mix_inventory", "Identify contributions within the prepared PCR mix",
                StepKind.GENERIC, ((prepared_index, InputRole.TEMPLATE),),
                (index_forward, index_reverse, index_enzyme), changes_molecule=False,
                source=index_source)
    graph.declare_reviewed_scope(("index_mix_inventory",), index_source)
    final=final_library()
    index_product=graph.product("index_pcr_product", "WTA Index PCR product before fractionation",
                                MaterialKind.MOLECULAR,state=final,
                          inferred=True,source=source+" (outer arms unresolved)")
    graph.react("library_pcr","INFERRED — Add the indexed sequencing-library arms",StepKind.PCR,
                ((index_template,InputRole.TEMPLATE),(index_forward,InputRole.STRUCTURAL),
                 (index_reverse,InputRole.STRUCTURAL),(index_enzyme,InputRole.CATALYST)),
                (index_product,),geometry=PCRGeometry.unavailable(
                    index_template.state, reason="The guide transfers an aliquot after concentration adjustment when needed. The local duplex view carries the RPE-derived interval through that transfer. "
                    "The selected single-library mix already contains the forward and reverse contributions. The guide adds the reverse primer separately when preparing multiple libraries. Exact orders and occupied contacts remain unresolved."))
    cleanup_source = "BD WTA alpha guide 23-21179-00, Purification of the WTA Index PCR product, steps 1–21"
    water = graph.input("index_cleanup_water", "Nuclease-free water for post-PCR dilution",
                        MaterialKind.CONDITION, source=cleanup_source)
    diluted_pcr = graph.product("diluted_index_pcr", "Diluted post-index PCR preparation",
                                MaterialKind.MOLECULAR, state=index_product.state)
    graph.react("dilute_index_product", "Dilute the completed WTA Index PCR",
                StepKind.GENERIC, ((index_product, InputRole.TEMPLATE), (water, InputRole.CONDITION)),
                (diluted_pcr,), changes_molecule=False, source=cleanup_source)
    transfer = graph.product("index_cleanup_transfer", "Transferred portion of diluted PCR",
                             MaterialKind.MOLECULAR, state=diluted_pcr.state)
    remainder = graph.product("index_cleanup_remainder", "Untransferred diluted PCR",
                              MaterialKind.MOLECULAR, state=diluted_pcr.state)
    graph.react("allocate_index_cleanup", "Transfer the source aliquot into the size-selection tube",
                StepKind.SPLIT, ((diluted_pcr, InputRole.TEMPLATE),), (transfer, remainder),
                changes_molecule=False, source=cleanup_source)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "The guide carries only the transferred aliquot into size selection."))
    first_beads = graph.input("index_first_cut_beads", "SPRIselect for the first cut",
                              MaterialKind.SELECTION, source=cleanup_source)
    supernatant = graph.product("index_first_cut_supernatant", "First-cut supernatant carried forward",
                                MaterialKind.MOLECULAR, state=index_product.state)
    first_bound = graph.product("index_first_cut_bound", "First-cut bead-bound fraction",
                                MaterialKind.WASTE)
    graph.react("index_first_cut", "Retain the first-cut supernatant",
                StepKind.CLEANUP, ((transfer, InputRole.TEMPLATE), (first_beads, InputRole.SELECTION)),
                (supernatant, first_bound), source=cleanup_source)
    graph.discard(first_bound, "The guide transfers the supernatant away from the first bead fraction.")
    second_beads = graph.input("index_second_cut_beads", "Fresh SPRIselect for the second cut",
                               MaterialKind.SELECTION, source=cleanup_source)
    library=graph.product("library",final.name,MaterialKind.LIBRARY,state=final,
                          inferred=True,source=source+" (outer arms unresolved)")
    second_removed = graph.product("index_second_cut_removed", "Second-cut supernatant and washes",
                                   MaterialKind.WASTE)
    graph.react("index_second_cut", "Retain, wash and elute the second-cut bead-bound library",
                StepKind.CLEANUP, ((supernatant, InputRole.TEMPLATE), (second_beads, InputRole.SELECTION)),
                (library, second_removed), source=cleanup_source)
    graph.discard(second_removed, "The guide carries the second-cut bead eluate to sequencing.")
    graph.declare_reviewed_scope((water.id, "dilute_index_product", "allocate_index_cleanup",
                                  first_beads.id, "index_first_cut", second_beads.id,
                                  "index_second_cut"), cleanup_source)
    graph.sequence(library,SequencingPlan(
        acquired_roles=("Read 1","Index 1 (i7)","Read 2"),
        read_lengths={"Read 1":101,"Read 2":101},
        read_uses={"Read 1":"extract","Index 1 (i7)":"demultiplex","Read 2":"include"},
        limitation=("The paired 101-cycle lengths describe the Yoon et al. study run. "
                    "The checked BD sources do not establish primer sites or confirm this run layout for the alpha comparison route.")))
    graph.annotate(SourceDiscrepancy(
        "library_pcr","The paper and BD's WTA alpha protocol describe different library routes",
        (SourceClaim("Yoon et al. 2019 Methods, 'Single-cell gene expression (BD Rhapsody system)' (PMC6677388 JATS lines 437-443)",
                     "beads subjected to second strand cDNA synthesis, adaptor ligation and universal amplification with 22 PCR cycles; sequencing libraries then made by random priming PCR"),
         SourceClaim("BD WTA alpha protocol 23-21179-00 (12/2018), RPE, RPE PCR and WTA Index PCR sections",
                     "random priming and extension on the beads with the Randomer and Klenow exo-, 13-cycle RPE PCR, 8-9-cycle index PCR; no ligation step")),
        "The page draws BD's documented RPE route because it is the only route with a printed oligo (the Randomer).",
        "Both are published descriptions of BD Rhapsody whole-transcriptome library preparation; neither prints the bead, adaptor or library-primer bases.",
        "Which route Yoon et al. actually ran, and the ligation route's adaptors, remain unresolved. The capture/RT/Exonuclease I steps come from instrument guide Doc ID 214062 Rev. 2.0, whereas the alpha protocol cites Rev. 1.0."))
    graph.declare_reviewed_scope((
        "cells","capture_beads","microwells","partition_capture","reverse_transcriptase",
        "reverse_transcribe","exonuclease","rna_removal","cleanup","randomer","klenow",
        "random_extension","rpe_release_condition","rpe_release","rpe_cleanup_beads","rpe_cleanup",
        "universal_oligo","rpe_reverse","rpe_polymerase","split_rpe_pcr",
        "rpe_pcr_1","rpe_pcr_2","pool_rpe_pcr","rpe_pcr_cleanup_beads","rpe_pcr_cleanup",
        "library_forward","library_reverse","library_polymerase","library_pcr","library"),source)
    return graph.require_publishable()
