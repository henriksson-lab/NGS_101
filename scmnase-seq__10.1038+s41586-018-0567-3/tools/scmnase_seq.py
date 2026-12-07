"""Molecular construct model for scMNase-seq.

The inspected supplement specifies universal adapters through a cited method.
The delegated ligation procedure supports the end class. Exact study adapter strands remain unresolved.
"""
from __future__ import annotations

from protocol_graph import DetailView, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import role
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry
import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene

PCR_CYCLES = 23
SIZE_SELECTION_BP = (160, 300)


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


def inferred(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    """An unverified adapter reference region, always dotted."""
    return Segment(name=name, top=top, tag=tag, inferred=True, **kw)


def digested_fragment_scene() -> Scene:
    """Representative nucleosome-protected fragment left by MNase."""
    return Scene.duplex([seg("MNase-protected genomic fragment", "XXX...XXX",
                             placeholder=True)], label="protected DNA")


def a_tailed_fragment_scene(core=None) -> Scene:
    """End-repaired fragment with one unpaired 3'-A at each end."""
    if core is None:
        core = Construct([inferred("end-repaired fragment", "XXX...XXX", placeholder=True)])
    return dA_tailed_scene(EndPreparedDuplex(core,five_prime_phosphate=True,three_prime_overhang="A",overhang_inferred=True), label="fragment")


def adapter_bottom() -> list[Segment]:
    return [
        inferred("Read 1 arm", il.TRUSEQ_READ1[:-(len(il.STEM_COMPLEMENT) + 1)], "r1"),
        inferred("stem complement", il.STEM_COMPLEMENT, "r1"),
        inferred("3' T", "T", "r1"),
    ]


def adapter_top() -> list[Segment]:
    return [
        inferred("stem", il.STEM, "r2"),
        inferred("unpaired Read 2 arm", il.INDEX1_PRIMER[len(il.STEM):20], "r2"),
    ]


def adapter_scene() -> Scene:
    """Inferred TruSeq fork; Scene enforces the 12-bp stem."""
    sc = Scene()
    sc.strand("bottom", adapter_bottom(), label="3'-T strand")
    sc.anneal("top", adapter_top(), to="bottom", pair=("stem", "stem complement"),
              label="5'-phosphorylated strand", mod5="p",
              unpaired=("unpaired Read 2 arm",))
    sc.ligation_end("bottom", "3' T", kind="cohesive", polarity="3-prime", owner="adapter")
    return sc


def ligated_fragment_scene(tailed=None):
    left_arm = inferred("5′ adapter arm", "[5′ arm]", placeholder=True)
    join_t = inferred("adapter-derived T", "T")
    source_tail = a_tailed_fragment_scene() if tailed is None else tailed
    core, tail = source_tail.strands["top"].segs
    join_a = inferred("insert-derived A", tail.top)
    right_arm = inferred("3′ adapter arm", "[3′ arm]", placeholder=True)
    parts = [left_arm, join_t, core, join_a, right_arm]
    scene = Scene()
    scene.strand("top", parts, label="Inferred ligated local junctions")
    scene.anneal("bottom", parts, to="top", pair=(core.name, core.name), label="",
                 unpaired=(left_arm.name, right_arm.name))
    for strand in ("top", "bottom"):
        scene.junction(strand, join_t.name, core.name, "adapter ligation")
        scene.junction(strand, join_a.name, right_arm.name, "adapter ligation")
    return scene


def p5_primer() -> list[Segment]:
    return [inferred("P5", il.P5, "p5"),
            inferred("Read 1 continuation", il.TRUSEQ_READ1[4:], "r1")]


def indexed_p7_primer() -> list[Segment]:
    return [inferred("P7", il.P7, "p7"),
            role("unassigned cell index",tag="cbc",molecular_feature=feature("cell_i7","cell_barcode","unknown"),inferred=True),
            inferred("Read 2", il.TRUSEQ_READ2, "r2")]


SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])


def final_library(insert_nt: int = 44, *, genomic_interval=None) -> Construct:
    """PCR-completed single-index library; required primer sites are validated here."""
    if genomic_interval is None:
        genomic_interval = (seg("MNase-protected genomic insert", "X" * insert_nt, placeholder=True),)
    lib = Construct([
        inferred("P5", il.P5, "p5"),
        inferred("Read 1 arm", il.TRUSEQ_READ1[4:], "r1"),
        *genomic_interval,
        inferred("dA junction", "A"),
        inferred("Index 1 / Read 2 arm", il.INDEX1_PRIMER, "r2"),
        role("i7 reverse complement",tag="cbc",molecular_feature=feature("cell_i7","cell_barcode","unknown"),inferred=True),
        inferred("P7 reverse complement", il.P7_RC, "p7"),
    ], name="scMNase-seq library")
    for primer in SEQ_PRIMERS:
        if sp.locate(lib, primer) is None:
            raise ValueError(f"{primer.name} does not land on {lib.name}")
    return lib


def protocol_graph():
    source="Lai et al.2018,doi:10.1038/s41586-018-0567-3,Supplementary Methods pp2–3; cited Barski et al. 2007, Experimental Procedures pp835–836"
    inferred_source=source+"; conditional TruSeq reference, not verified study reagents"
    g=ProtocolGraph("scMNase-seq",authority=source)
    cell=g.input("cell","one cell lysed in Triton/CaCl2 buffer",MaterialKind.BIOLOGICAL,primary=True)
    enzyme=g.input("nuclease","MNase1:3000 in lysis buffer,37°C5min",MaterialKind.CATALYST)
    digested=g.product("digested_fragments","MNase-protected genomic fragments",MaterialKind.MOLECULAR,state=digested_fragment_scene())
    g.react("digest","Digest one lysed cell with micrococcal nuclease",StepKind.DIGESTION,
        ((cell,InputRole.TEMPLATE),(enzyme,InputRole.CATALYST)),(digested,))
    pk=g.input("proteinase_k","1µl20mg/ml proteinase K",MaterialKind.CATALYST)
    stop=g.input("stop_buffer","80µl0.15%SDS/10mM EGTA Stop Buffer;55°C1h",MaterialKind.CONDITION)
    stopped=g.product("stopped_dna","protein-depleted MNase digest",MaterialKind.MOLECULAR,state=digested.state)
    g.react("stop_digest","Stop MNase with EGTA/SDS and digest proteins",StepKind.DEPROTEINIZATION,
        ((digested,InputRole.TEMPLATE),(pk,InputRole.CATALYST),(stop,InputRole.CONDITION)),(stopped,))
    extraction = g.input("dna_extraction", "Phenol–chloroform extraction", MaterialKind.CONDITION)
    aqueous = g.product("aqueous_dna", "Extracted aqueous DNA fraction",
                        MaterialKind.MOLECULAR, state=stopped.state)
    separated = g.product("extraction_reject", "Fractions excluded from aqueous DNA recovery",
                          MaterialKind.WASTE)
    g.react("extract_dna", "Extract the MNase digest with phenol–chloroform", StepKind.EXTRACTION,
            ((stopped, InputRole.TEMPLATE), (extraction, InputRole.CONDITION)),
            (aqueous, separated), changes_molecule=False)
    g.discard(separated, "Excluded from the aqueous fraction sent to precipitation.")
    precipitant = g.input("dna_precipitant", "Ethanol and glycogen", MaterialKind.SELECTION)
    recovered = g.product("recovered_dna", "Precipitated MNase-protected DNA",
                          MaterialKind.MOLECULAR, state=aqueous.state)
    supernatant = g.product("precipitation_supernatant", "Unretained precipitation fraction",
                            MaterialKind.WASTE)
    g.react("recover_dna", "Precipitate extracted DNA with ethanol and glycogen", StepKind.CLEANUP,
            ((aqueous, InputRole.TEMPLATE), (precipitant, InputRole.SELECTION)),
            (recovered, supernatant), changes_molecule=False)
    g.discard(supernatant, "Excluded from the precipitated DNA used for library preparation.")
    kinase=g.input("end_repair_kinase","PNK in the cited end-preparation procedure",
                   MaterialKind.CATALYST,inferred=True,source=inferred_source)
    repair=g.input("end_repair_mix","Klenow in the cited end-preparation procedure",
                   MaterialKind.CATALYST,inferred=True,source=inferred_source)
    polished=blunt_duplex_scene(Construct(recovered.state.strands["top"].segs),
                         label="Representative blunt end-repaired duplex",
                         five_prime_phosphates=(True, True))
    repaired=g.product("repaired_fragments","Blunt protected DNA in the cited procedure",
                       MaterialKind.MOLECULAR,state=polished,inferred=True,source=inferred_source)
    g.react("end_prepare","INFERRED — polish the fragment ends in the cited workflow",StepKind.END_REPAIR,
        ((recovered,InputRole.TEMPLATE),(kinase,InputRole.CATALYST),
         (repair,InputRole.CATALYST)),(repaired,),source=inferred_source)
    tailing=g.input("tailing_enzyme","Taq dA addition in the cited procedure",
                    MaterialKind.CATALYST,inferred=True,source=inferred_source)
    tailed=g.product("a_tailed_fragments","Representative duplex with opposed 3′ dA overhangs",
                    MaterialKind.MOLECULAR,state=a_tailed_fragment_scene(Construct(repaired.state.strands["top"].segs)),
                    inferred=True,source=inferred_source)
    g.react("tail_duplex","INFERRED — create the two dA ligation ends",StepKind.TAILING,
        ((repaired,InputRole.TEMPLATE),(tailing,InputRole.CATALYST)),(tailed,),source=inferred_source)
    g.declare_reviewed_scope((kinase.id, tailing.id, "tail_duplex", repaired.id), inferred_source)
    native_adapter_stock = Scene()
    native_adapter_stock.strand("universal adapter supply", [
        inferred("Ordered adapter strands unassigned", "[universal adapter]", placeholder=True),
    ], label="Universal adapter stock named in Supplementary Methods")
    adapters=g.input("adapters","Source universal adapters; ordered oligos unresolved",
                     MaterialKind.ADAPTER, state=native_adapter_stock, source=source)
    ligase=g.input("ligase","DNA ligase for cited universal-adapter method",MaterialKind.CATALYST)
    genomic_interval = repaired.state.strands["top"].segs
    ligated_state = Scene.duplex(genomic_interval, label="Internal interval of the retained adapter-bearing DNA")
    ligated_state.note("top", "Ordered universal adapters and occupied joins are outside this interval.")
    ligated=g.product("ligated_fragments","universal-adapter-ligated protected DNA",MaterialKind.MOLECULAR,
        state=ligated_state, inferred=True, source=inferred_source)
    g.react("adapter_ligation","INFERRED — ligate the source-type universal adapters",StepKind.LIGATION,
        ((tailed,InputRole.TEMPLATE),(adapters,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),(ligated,),
        geometry=AdapterLigationGeometry.unavailable(
            "The retained fragment’s dA ends follow the cited Barski end preparation. "
            "The historical TruSeq donor is a compatibility reference. The exact native stock "
            "and occupied junction remain unresolved.", tailed.state, native_adapter_stock),
        source=inferred_source)
    g.annotate(DetailView("adapter_ligation", "INFERRED — conditional TruSeq donor geometry",
        "This reference illustrates compatible end chemistry. It does not identify the study stock.",
        state=adapter_scene()))
    g.annotate(DetailView("adapter_ligation", "INFERRED — product window for the conditional dA:dT contact",
        "This compatibility view maps the candidate ligation joins. The universal adapter orders "
        "and occupied joins in the study remain open.",
        state=ligated_fragment_scene(tailed.state)))
    p5 = g.input("p5_primer", "Source opposing PCR primer role; oligo unassigned",
                 MaterialKind.OLIGO, source=source)
    p7 = g.input("indexed_p7_primer", "Source indexed PCR primer role; oligo and index unassigned",
                 MaterialKind.OLIGO, source=source)
    polymerase=g.input("pcr_polymerase","index PCR polymerase (formulation unassigned)",MaterialKind.CATALYST)
    amplified=g.product("indexed_amplicons","indexed amplified protected fragments (conditional arms)",MaterialKind.MOLECULAR,state=final_library(genomic_interval=ligated.state.strands["top"].segs),
        inferred=True,source=inferred_source)
    g.react("indexed_pcr","Index-amplify adapter-ligated fragments:23 cycles",StepKind.PCR,
        ((ligated,InputRole.TEMPLATE),(p5,InputRole.STRUCTURAL),(p7,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),(amplified,),
        geometry=PCRGeometry.unavailable(ligated.state,
            reason="The study-specific universal adapters/indexed primers and their precursor sites are unassigned. The retained adapter-ligated DNA has no base-resolved primer footprint."))
    primer_reference = Scene()
    primer_reference.strand("opposing reference", p5_primer(),
                            label="INFERRED TruSeq P5-side compatibility reference")
    primer_reference.strand("indexed reference", indexed_p7_primer(),
                            label="INFERRED TruSeq indexed P7-side compatibility reference")
    g.annotate(DetailView("indexed_pcr", "INFERRED — conditional TruSeq primer stocks",
                          "The supplement names indexed PCR. These compatibility examples do not "
                          "identify study oligo orders or occupy a verified site on its precursor.",
                          state=primer_reference))
    selector=g.input("size_selection","E-gel160–300bp fraction",MaterialKind.SELECTION)
    library=g.product("library","size-selected scMNase library (conditional arms)",MaterialKind.LIBRARY,state=amplified.state,inferred=True,source=inferred_source)
    rejected=g.product("rejected_sizes","E-gel off-size DNA",MaterialKind.WASTE)
    g.react("size_select","Select160–300bp library fragments by E-gel",StepKind.SELECTION,
        ((amplified,InputRole.TEMPLATE),(selector,InputRole.SELECTION)),(library,rejected))
    g.discard(rejected,"off-size E-gel fractions are not recovered")
    instrument = g.input("hiseq_2500", "Illumina HiSeq 2500", MaterialKind.CONDITION,
                         source=source)
    submitted = g.product("submitted_library", "Recovered scMNase library at paired-end acquisition",
                          MaterialKind.LIBRARY, state=library.state, inferred=True)
    g.react("submit_library", "Submit the E-gel-selected library for paired-end sequencing",
            StepKind.GENERIC, ((library, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
            (submitted,), changes_molecule=False, source=source)
    g.declare_reviewed_scope((instrument.id, "submit_library", submitted.id), source)
    g.sequence(submitted,SequencingPlan(acquired_roles=("Read 1","Read 2"),
        read_uses={"Read 1":"include","Read 2":"include"},
        limitation="Supplementary Methods specify paired-end HiSeq 2500. Run lengths/index acquisition and study adapters remain unassigned; exact reference sites do not establish an experimental run mask."))
    g.declare_reviewed_scope(("cell","nuclease","digest","proteinase_k","stop_buffer","stop_digest","dna_extraction","extract_dna","dna_precipitant","recover_dna",
        "end_repair_mix","end_prepare","adapters","ligase","adapter_ligation","p5_primer","indexed_p7_primer","pcr_polymerase","indexed_pcr","size_selection","size_select","library"),source)
    return g.require_publishable()
