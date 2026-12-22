"""Molecular construct model for scMNase-seq.

The inspected supplement specifies universal adapters through a cited method.
The delegated ligation procedure supports the end class. Lai et al. and the cited methods do not
print the adapter or PCR primer orders; the model draws Illumina Multiplexing kit 1005709 parts as
inferred references (adapter, PCR Primer 1.0/2.0 and PCR Primer Index 1 as a representative).
"""
from __future__ import annotations
from copy import deepcopy

from protocol_graph import DetailView, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from pcr import PCRGeometry, PCRPrimer
from adapter_ligation import AdapterLigationGeometry
import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature, revcomp
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene

MULTIPLEX_OLIGO_URL = (
    "https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsMultiplexOligo.htm"
)
MULTIPLEX_GUIDE_URL = (
    "https://manualzz.com/doc/10606272/illumina-pe-930-1002--pe-102-1001--pe-102-1002-dna-sequen..."
)
MULTIPLEX_OLIGO_SOURCE = "Illumina 1000000002694 v22, pp. 100–101 (kit 1005709)"
MULTIPLEX_PHOS_STRAND = "GATCGGAAGAGCACACGTCT"
MULTIPLEX_INDEX_NT = 6
# Kit 1005709 "PCR Primer, Index 1" (Illumina 1000000002694 v22 p.100); representative member.
REPRESENTATIVE_INDEX = "CGTGAT"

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
        inferred("unpaired Read 2 arm", MULTIPLEX_PHOS_STRAND[len(il.STEM):], "r2"),
    ]


def adapter_scene() -> Scene:
    """Historical Multiplexing adapter fork with a checked 12-bp stem."""
    sc = Scene()
    sc.strand("bottom", adapter_bottom(), label="3'-T strand")
    sc.anneal("top", adapter_top(), to="bottom", pair=("stem", "stem complement"),
              label="5'-phosphorylated strand", mod5="p",
              unpaired=("unpaired Read 2 arm",))
    sc.ligation_end("bottom", "3' T", kind="cohesive", polarity="3-prime", owner="adapter")
    return sc


def ligated_fragment_scene(tailed, donor):
    """Assemble a compatible two-ended product from the retained insert and donor orders."""
    long_arm = donor.strands["bottom"].segs
    short_arm = donor.strands["top"].segs
    top_body, top_a = tailed.strands["top"].segs
    bottom_body, bottom_a = tailed.strands["bottom"].segs
    scene = Scene()
    scene.strand("top", [*long_arm, top_body, top_a, *short_arm],
                 label="INFERRED — adapter-ligated duplex")
    scene.anneal("bottom", [*long_arm, bottom_body, bottom_a, *short_arm],
                 to="top", pair=(bottom_body.name, top_body.name),
                 unpaired=(long_arm[0].name, short_arm[-1].name))
    for strand, body, tail in (("top", top_body, top_a), ("bottom", bottom_body, bottom_a)):
        scene.junction(strand, long_arm[-1].name, body.name, "")
        scene.junction(strand, tail.name, short_arm[0].name, "")
    return scene


def p5_primer() -> list[Segment]:
    return [inferred("P5", il.P5, "p5"),
            inferred("Read 1 continuation", il.TRUSEQ_READ1[4:], "r1")]


def indexed_p7_primer() -> list[Segment]:
    return [inferred("P7", il.P7, "p7"),
            inferred("kit Index 1 (representative of 12)", REPRESENTATIVE_INDEX, "cbc",
                     feature=feature("cell_i7", "cell_barcode", "whitelist",
                                     whitelist="Illumina Multiplexing indexes 1–12")),
            inferred("indexed primer 3′ end", il.TRUSEQ_READ2[:13], "r2")]


def p7_preindex_primer() -> list[Segment]:
    return [inferred("PCR Primer InPE 2.0", il.TRUSEQ_READ2, "r2")]


SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])


def final_library(insert_nt: int = 44, *, genomic_interval=None, junction=None) -> Construct:
    """PCR-completed single-index library; required primer sites are validated here."""
    if genomic_interval is None:
        genomic_interval = (seg("MNase-protected genomic insert", "X" * insert_nt, placeholder=True),)
    lib = Construct([
        inferred("P5", il.P5, "p5"),
        inferred("Read 1 arm", il.TRUSEQ_READ1[4:], "r1"),
        *genomic_interval,
        junction if junction is not None else inferred("dA junction", "A"),
        inferred("Index 1 / Read 2 arm", il.INDEX1_PRIMER, "r2"),
        inferred("i7 index 1, read orientation", revcomp(REPRESENTATIVE_INDEX), "cbc",
                 feature=feature("cell_i7", "cell_barcode", "whitelist",
                                 whitelist="Illumina Multiplexing indexes 1–12")),
        inferred("P7 reverse complement", il.P7_RC, "p7"),
    ], name="scMNase-seq library")
    for primer in SEQ_PRIMERS:
        if sp.locate(lib, primer) is None:
            raise ValueError(f"{primer.name} does not land on {lib.name}")
    return lib


def protocol_graph():
    source="Lai et al.2018,doi:10.1038/s41586-018-0567-3,Supplementary Methods pp2–3; cited Barski et al. 2007, Experimental Procedures pp835–836"
    inferred_source = source + "; inferred kit 1005709 reference beside unassigned study stocks"
    g=ProtocolGraph("scMNase-seq",authority=source)
    cell=g.input("cell","one cell lysed in Triton/CaCl2 buffer",MaterialKind.BIOLOGICAL,primary=True)
    enzyme=g.input("nuclease","MNase1:3000 in lysis buffer,37°C5min",MaterialKind.CATALYST)
    digested=g.product("digested_fragments","MNase-protected genomic fragments",MaterialKind.MOLECULAR,state=digested_fragment_scene())
    g.react("digest","Digest one lysed cell with micrococcal nuclease",StepKind.DIGESTION,
        ((cell,InputRole.TEMPLATE),(enzyme,InputRole.CATALYST)),(digested,))
    pk=g.input("proteinase_k","1µl20mg/ml proteinase K",MaterialKind.CATALYST)
    stop=g.input("stop_buffer","80 µL stop buffer with EGTA and SDS",MaterialKind.CONDITION)
    quenched=g.product("quenched_mnase_digest","MNase digest after stop-buffer and protease addition",
                       MaterialKind.MOLECULAR,state=digested.state)
    retained_pk=g.product("proteinase_k_in_digest","Proteinase K carried in the stopped mixture",
                          MaterialKind.CATALYST)
    g.react("quench_mnase","Add the stop buffer and proteinase K to the MNase digest",
        StepKind.QUENCHING, ((digested,InputRole.TEMPLATE),(stop,InputRole.CONDITION),
                             (pk,InputRole.CATALYST)),(quenched,retained_pk),source=source)
    stopped=g.product("stopped_dna","Protein-depleted MNase digest",MaterialKind.MOLECULAR,
                      state=quenched.state)
    g.react("stop_digest","Incubate the stopped digest for protein removal",
        StepKind.DEPROTEINIZATION, ((quenched,InputRole.TEMPLATE),(retained_pk,InputRole.CATALYST)),
        (stopped,),source=source)
    g.declare_reviewed_scope(("quench_mnase",),source)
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
    g.react("end_prepare","INFERRED — protected fragments become blunt",StepKind.END_REPAIR,
        ((recovered,InputRole.TEMPLATE),(kinase,InputRole.CATALYST),
         (repair,InputRole.CATALYST)),(repaired,),source=inferred_source)
    tailing=g.input("tailing_enzyme","Taq dA addition in the cited procedure",
                    MaterialKind.CATALYST,inferred=True,source=inferred_source)
    tailed=g.product("a_tailed_fragments","Representative duplex with opposed 3′ dA overhangs",
                    MaterialKind.MOLECULAR,state=a_tailed_fragment_scene(Construct(repaired.state.strands["top"].segs)),
                    inferred=True,source=inferred_source)
    g.react("tail_duplex","INFERRED — each strand gains a 3′ dA",StepKind.TAILING,
        ((repaired,InputRole.TEMPLATE),(tailing,InputRole.CATALYST)),(tailed,),source=inferred_source)
    g.declare_reviewed_scope((kinase.id, tailing.id, "tail_duplex", repaired.id), inferred_source)
    donor_reference = adapter_scene()
    adapters = g.input(
        "adapters", "INFERRED — kit 1005709 candidate for the universal adapter",
        MaterialKind.ADAPTER, state=donor_reference, inferred=True, source=MULTIPLEX_OLIGO_SOURCE,
    )
    ligase = g.input("ligase", "DNA ligase for cited universal-adapter method", MaterialKind.CATALYST)
    ligated_state = ligated_fragment_scene(tailed.state, donor_reference)
    ligated_state.note("top", "Compatible product using both historical adapter orders. "
                       "The selected scMNase-seq stock remains unverified.")
    ligated = g.product("ligated_fragments", "universal-adapter-ligated protected DNA",
                       MaterialKind.MOLECULAR, state=ligated_state, inferred=True, source=inferred_source)
    g.react(
        "adapter_ligation", "INFERRED — reference adapters join both ends",
        StepKind.LIGATION,
        ((tailed, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
        (ligated,),
        geometry=AdapterLigationGeometry.known(
            "cohesive", tailed.state, donor_reference,
            statement="Barski’s 3′ dA tail supports the end class. The deposited mESC sample "
                      "cites Jin, whose library method points to Hu’s kit 1005709. "
                      "The marked 3′ dA/dT contacts apply to this vendor reference. "
                      "The exact native stock and occupied junction remain unresolved.",
            contact_pairs=tuple((donor_reference.overhangs[0], end)
                                for end in tailed.state.overhangs),
        ),
        source=inferred_source,
    )
    for side in ("top", "bottom"):
        local_contact = deepcopy(tailed.state)
        donor_tip = donor_reference.strands["bottom"].segs[-1]
        recipient_tip = local_contact.strands[side].segs[-1]
        local_contact.anneal("reference donor tip", [donor_tip], to=side,
                             pair=(donor_tip.name, recipient_tip.name),
                             label="Conditional multiplexing adapter 3′ dT")
        local_contact.ligation_end("reference donor tip", donor_tip.name, kind="cohesive",
                                   polarity="3-prime", owner="adapter")
        g.annotate(DetailView("adapter_ligation", f"INFERRED — conditional multiplexing-adapter contact on {side} strand",
            "The historical compatibility reference pairs its 3′ dT to this retained fragment's "
            "3′ dA. This local comparison leaves native donor identity, occupied geometry and "
            "sealed nicks unresolved.", state=local_contact))
    p5 = g.input("p5_primer", "INFERRED — Multiplexing PCR Primer 1.0 (adds P5)",
                 MaterialKind.OLIGO, source=MULTIPLEX_OLIGO_SOURCE, inferred=True,
                 state=Construct(p5_primer(), name="Multiplexing PCR Primer 1.0"))
    inpe2 = g.input("preindex_primer", "INFERRED — Multiplexing PCR Primer 2.0 (extends the Read 2 arm)",
                    MaterialKind.OLIGO, source=MULTIPLEX_OLIGO_SOURCE, inferred=True,
                    state=Construct(p7_preindex_primer(), name="Multiplexing PCR Primer 2.0"))
    p7 = g.input("indexed_p7_primer", "INFERRED — PCR Primer, Index 1 (adds i7 and P7; representative)",
                 MaterialKind.OLIGO, source=MULTIPLEX_OLIGO_SOURCE, inferred=True,
                 state=Construct(indexed_p7_primer(), name="PCR Primer, Index 1"))
    polymerase=g.input("pcr_polymerase","index PCR polymerase (not named by Lai et al.)",MaterialKind.CATALYST)
    g.declare_reviewed_scope((p5.id, inpe2.id, p7.id), MULTIPLEX_OLIGO_SOURCE)
    program = g.input("indexed_pcr_program", "23 cycles; 98 °C for 10 s, 67 °C for 30 s, 72 °C for 30 s",
                      MaterialKind.CONDITION, source=source)
    g.declare_reviewed_scope((program.id,), source)
    genomic, tail = tailed.state.strands["top"].segs
    amplified=g.product(
        "indexed_amplicons", "Indexed amplified protected fragments (conditional arms)",
        MaterialKind.MOLECULAR,
        state=final_library(genomic_interval=(genomic,), junction=tail),
        inferred=True, source=inferred_source,
    )
    g.react("indexed_pcr","PCR copies acquire a cell index",StepKind.PCR,
        ((ligated,InputRole.TEMPLATE),(p5,InputRole.STRUCTURAL),(inpe2,InputRole.STRUCTURAL),
         (p7,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST),
         (program,InputRole.CONDITION)),(amplified,),
        geometry=PCRGeometry.exact(
            Construct(ligated.state.strands["top"].segs, name="adapter-ligated top strand"),
            PCRPrimer("Multiplexing PCR Primer 1.0", il.P5 + il.TRUSEQ_READ1[4:], 20, inferred=True),
            PCRPrimer("Multiplexing PCR Primer 2.0", il.TRUSEQ_READ2, 20, inferred=True),
            statement="Kit 1005709 reference: PCR Primer 1.0 and 2.0 land on the two ligated "
                      "adapter arms. PCR Primer, Index 1 then anneals to the 13-base Read 2 "
                      "start that PCR Primer 2.0 adds and contributes i7 and P7. Lai et al. "
                      "print no primer orders; index 1 stands for the 12 kit indexes."))
    g.annotate(DetailView(amplified.id, "INFERRED — retained ligation precursor in the PCR mixture",
                          "The adapter-bearing genomic fragment supplies the copied sequence. "
                          "The final size selection does not assign recovery of the original strands.",
                          state=ligated.state))
    primer_reference = Scene()
    primer_reference.strand("opposing reference", p5_primer(),
                            label="INFERRED kit 1005709 InPE 1.0")
    primer_reference.strand("preindex reference", p7_preindex_primer(),
                            label="INFERRED kit 1005709 InPE 2.0")
    primer_reference.strand("indexed reference", indexed_p7_primer(),
                            label="INFERRED kit 1005709 indexed-primer family")
    g.annotate(DetailView("indexed_pcr", "INFERRED — three primer roles in kit 1005709",
                          "Illumina guide 1005361 Rev. D lists InPE 1.0, InPE 2.0 and one index primer. "
                          "Lai et al. and the cited Barski/Jin methods print no primer orders, so "
                          "these kit parts are inferred references.",
                          state=primer_reference))
    selector=g.input("size_selection","E-gel 160–300 bp fraction",MaterialKind.SELECTION)
    library=g.product("library","size-selected scMNase library (conditional arms)",MaterialKind.LIBRARY,state=amplified.state,inferred=True,source=inferred_source)
    rejected=g.product("rejected_sizes","E-gel off-size DNA",MaterialKind.WASTE)
    g.react("size_select","160–300 bp library fragments are retained",StepKind.SELECTION,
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
        limitation="Supplementary Methods specify paired-end HiSeq 2500 but give no run lengths or index-read cycles. Primer sites come from the inferred kit 1005709 reference and do not establish an experimental run mask."))
    g.declare_reviewed_scope(("cell","nuclease","digest","proteinase_k","stop_buffer","stop_digest","dna_extraction","extract_dna","dna_precipitant","recover_dna",
        "end_repair_mix","end_prepare","adapters","ligase","adapter_ligation","pcr_polymerase","indexed_pcr","size_selection","size_select","library"),source)
    return g.require_publishable()
