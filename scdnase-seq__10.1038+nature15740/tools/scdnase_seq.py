"""Molecular construct model for scDNase-seq (Pico-Seq).

The paper's cited method identifies Illumina's Multiplexing Sample Prep Oligonucleotide
Kit (ref. 1005709); Illumina publishes that obsolete single-index oligo set.
"""
from __future__ import annotations

from protocol_graph import DetailView, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import closed_circle, role
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry
import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene

INDEX_NT = 6


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


def digested_fragment_scene() -> Scene:
    """Representative short DNase-I-released genomic fragment."""
    return Scene.duplex([seg("DNase-accessible genomic fragment", "X" * 36,
                             placeholder=True)], label="released DNA")


FRAGMENT = seg("end-repaired fragment", "X" * 36, placeholder=True)


def a_tailed_fragment_scene(core=None) -> Scene:
    """End-repaired fragment with one unpaired 3'-A at each end."""
    if core is None:
        core = Construct([FRAGMENT])
    return dA_tailed_scene(EndPreparedDuplex(core,five_prime_phosphate=True,three_prime_overhang="A",overhang_inferred=True), label="fragment")


def adapter_bottom() -> list[Segment]:
    return [
        seg("Read 1 arm", il.TRUSEQ_READ1[:-(len(il.STEM_COMPLEMENT) + 1)], "r1"),
        seg("stem complement", il.STEM_COMPLEMENT, "r1"),
        seg("3' T", "T", "r1"),
    ]


def adapter_top() -> list[Segment]:
    return [
        seg("stem", il.STEM, "r2"),
        seg("unpaired Read 2 arm", il.INDEX1_PRIMER[len(il.STEM):20], "r2"),
    ]


def adapter_scene() -> Scene:
    """Historical Multiplexing-kit fork; Scene enforces the 12-bp stem."""
    sc = Scene()
    sc.strand("bottom", adapter_bottom(), label="3'-T strand")
    sc.anneal("top", adapter_top(), to="bottom", pair=("stem", "stem complement"),
              label="5'-phosphorylated strand", mod5="p",
              unpaired=("unpaired Read 2 arm",))
    sc.overhang("bottom", "3' T", polarity="3-prime", text="ligation overhang")
    return sc


def ligated_fragment_scene(tailed: Scene, adapter: Scene) -> Scene:
    """Track both physical insert strands and the historical Y-adapter arms."""
    donor_long = adapter.strands["bottom"].segs
    donor_short = adapter.strands["top"].segs
    top = tailed.strands["top"].segs
    bottom = tailed.strands["bottom"].segs
    scene = Scene()
    scene.strand("top", [*donor_long, *top, *donor_short],
                 label="Adapter-ligated genomic target")
    scene.anneal("bottom", [*donor_long, *bottom, *donor_short], to="top",
                 pair=(bottom[0].name, top[0].name), label="",
                 unpaired=("Read 1 arm", "unpaired Read 2 arm"))
    for name, insert in (("top", top), ("bottom", bottom)):
        scene.junction(name, donor_long[-1].name, insert[0].name, "ligation")
        scene.junction(name, insert[-1].name, donor_short[0].name, "ligation")
    return scene


def p5_primer() -> list[Segment]:
    return [seg("P5", il.P5, "p5"),
            seg("Read 1 continuation", il.TRUSEQ_READ1[4:], "r1")]


def indexed_p7_primer() -> list[Segment]:
    return [seg("P7", il.P7, "p7"),
            seg("i7", "N" * INDEX_NT, "cbc", placeholder=True,
                feature=feature("cell_i7","cell_barcode","whitelist",whitelist="published indexed primer set")),
            seg("indexed primer 3-prime end", il.TRUSEQ_READ2[:13], "r2")]


def p7_preindex_primer() -> list[Segment]:
    return [Segment("Multiplexing PCR Primer InPE 2.0", il.TRUSEQ_READ2, "r2", inferred=True)]


def native_primer_contact(ligated: Scene) -> PrimerExtension:
    """One sequence-compatible footprint on a genomic strand before copying."""
    strand = Construct(ligated.strands['top'].segs, name='Denatured adapter-ligated genomic strand')
    primer = Construct(p5_primer(), name='Vendor Multiplexing PCR Primer 1.0')
    return PrimerExtension(
        strand, primer, len(il.STEM) + 1,
        'The primer 3′ end matches the ligated dA and adjacent 12-base stem. '
        'The projection checks only possible local pairing. Primer occupancy and '
        'first-cycle extension at either end remain unverified.')


def final_round_reference(template: Construct) -> PCRGeometry:
    return PCRGeometry.exact(
        template, PCRPrimer('P5', il.P5, len(il.P5), inferred=True),
        PCRPrimer('P7', il.P7, len(il.P7), inferred=True),
        statement='INFERRED — the Methods name P5 and P7 primers for the second PCR. The '
                  'standard Illumina P5 and P7 sequences face inward on the selected '
                  'first-round duplex; the study does not print the oligo lengths it ordered.')


SEQ_PRIMERS = (
    sp.custom("Read 1", "Multiplexing-kit Read 1", il.TRUSEQ_READ1,
              'Illumina "Multiplexing Sample Preparation Oligonucleotide Kit" ref. 1005709'),
    sp.custom("Index 1 (i7)", "Multiplexing-kit index primer", il.INDEX1_PRIMER,
              'Illumina "Multiplexing Sample Preparation Oligonucleotide Kit" ref. 1005709'),
    sp.custom("Read 2", "Multiplexing-kit Read 2", il.TRUSEQ_READ2,
              'Illumina "Multiplexing Sample Preparation Oligonucleotide Kit" ref. 1005709'),
)


def final_library(insert_nt: int = 36) -> Construct:
    """PCR-completed single-index library; required primer sites are validated here."""
    lib = Construct([
        seg("P5", il.P5, "p5"),
        seg("Read 1 arm", il.TRUSEQ_READ1[4:], "r1"),
        seg("DNase-accessible genomic insert", "X" * insert_nt, placeholder=True),
        seg("dA junction", "A",inferred=True),
        seg("Index 1 / Read 2 arm", il.INDEX1_PRIMER, "r2"),
        seg("i7 reverse complement", "N" * INDEX_NT, "cbc", placeholder=True,
            feature=feature("cell_i7", "cell_barcode", "whitelist", whitelist="published indexed primer set")),
        seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="scDNase-seq library")
    problems = sp.verify(lib, SEQ_PRIMERS,
                         required_roles=("Read 1", "Index 1 (i7)", "Read 2"))
    if problems:
        raise ValueError("invalid scDNase-seq library: " + "; ".join(problems))
    return lib


def primer_landings():
    lib = final_library()
    return [(primer, sp.locate(lib, primer)) for primer in SEQ_PRIMERS]


def carrier_mixture_scene(target_label, carrier_label):
    """Independent target fragments and carrier/background, never one strand."""
    scene = Scene()
    scene.strand("target", [role(target_label)], label=target_label)
    scene.strand("carrier", [role(carrier_label)],
                 label="independent carrier/background")
    scene.note("carrier", "Added carrier is circular; its later background products remain unresolved.")
    scene.labels("target")
    scene.labels("carrier")
    return scene


def protocol_graph():
    source="Jin et al. 2015, doi:10.1038/nature15740, Methods DNase I digestion/Pico-Seq; kit oligos from Illumina Multiplexing reference1005709"
    g=ProtocolGraph("scDNase-seq",authority=source)
    cell=g.input("cell","one cell lysed in Triton/MgCl2 buffer",MaterialKind.BIOLOGICAL,primary=True)
    enzyme=g.input("nuclease","DNase I Roche04716728001,0.2–1U,37°C5min",MaterialKind.CATALYST)
    digested=g.product("digested_fragments","DNase-I-released genomic fragments",MaterialKind.MOLECULAR,state=digested_fragment_scene())
    g.react("digest","Release DNA fragments from accessible sites",StepKind.DIGESTION,
        ((cell,InputRole.TEMPLATE),(enzyme,InputRole.CATALYST)),(digested,))
    carrier=g.input("carrier","30 ng circular plasmid carrier (identity unassigned)",MaterialKind.MOLECULAR,
        state=closed_circle("circular carrier DNA",(role("plasmid sequence unassigned"),),closure_label="covalently closed carrier"))
    pk=g.input("proteinase_k","1µl20mg/ml proteinase K",MaterialKind.CATALYST)
    stop=g.input("stop_buffer","80µl Stop Buffer,0.15%SDS/10mM EDTA;55°C1h",MaterialKind.CONDITION)
    stopped=g.product("stopped_dna","stopped digest with carrier DNA",MaterialKind.MOLECULAR,
        state=carrier_mixture_scene("DNase-released genomic fragments", "circular plasmid carrier"))
    g.react("stop_digest","Stop DNase and digest protein; add circular carrier",StepKind.DEPROTEINIZATION,
        ((digested,InputRole.TEMPLATE),(carrier,InputRole.STRUCTURAL),(pk,InputRole.CATALYST),
         (stop,InputRole.CONDITION)),(stopped,))
    extraction = g.input("dna_extraction", "Phenol–chloroform extraction", MaterialKind.CONDITION)
    aqueous = g.product("aqueous_dna", "Extracted aqueous genomic/carrier DNA mixture",
                        MaterialKind.MOLECULAR, state=stopped.state)
    separated = g.product("extraction_reject", "Fractions excluded from aqueous DNA recovery",
                          MaterialKind.WASTE)
    g.react("extract_dna", "Extract the stopped digest with phenol–chloroform", StepKind.EXTRACTION,
            ((stopped, InputRole.TEMPLATE), (extraction, InputRole.CONDITION)),
            (aqueous, separated), changes_molecule=False)
    g.discard(separated, "Excluded from the aqueous fraction sent to precipitation.")
    precipitant = g.input("dna_precipitant", "Ethanol and 20 µg glycogen", MaterialKind.SELECTION)
    recovered = g.product("recovered_dna", "Precipitated genomic/carrier DNA mixture",
                          MaterialKind.MOLECULAR, state=aqueous.state)
    unretained = g.product("precipitation_unretained", "Unretained precipitation fraction",
                           MaterialKind.WASTE)
    g.react("recover_dna", "Precipitate extracted DNA with ethanol and glycogen", StepKind.CLEANUP,
            ((aqueous, InputRole.TEMPLATE), (precipitant, InputRole.SELECTION)),
            (recovered, unretained), changes_molecule=False)
    g.discard(unretained, "Excluded from precipitated DNA; constituent-specific recovery is unspecified.")
    repair=g.input("end_repair_mix","cited Illumina library end-preparation enzymes",MaterialKind.CATALYST)
    reference = source + "; historical Illumina adapter-bound end-preparation reference"
    core = Construct(digested.state.strands["top"].segs, name="Selected recovered genomic fragment")
    repaired = g.product("end_repaired_fragments", "Representative blunt-ended genomic DNA",
                         MaterialKind.MOLECULAR, state=blunt_duplex_scene(core), inferred=True)
    g.react("end_prepare", "INFERRED — the genomic duplex becomes blunt", StepKind.END_REPAIR,
            ((recovered, InputRole.TEMPLATE), (repair, InputRole.CATALYST)), (repaired,), source=reference)
    tailing = g.input("reference_tailing", "Conditional dA-tailing reaction from adapter end compatibility",
                      MaterialKind.CATALYST, inferred=True, source=reference)
    retained_core = Construct(repaired.state.strands["top"].segs)
    tailed = g.product("a_tailed_fragments", "Representative dA-tailed genomic fragments",
                       MaterialKind.MOLECULAR, state=a_tailed_fragment_scene(retained_core),
                       inferred=True, source=reference)
    g.react("tail_repaired_dna", "INFERRED — each strand gains a 3′ dA",
            StepKind.TAILING, ((repaired, InputRole.TEMPLATE), (tailing, InputRole.CATALYST)),
            (tailed,), source=reference)
    g.declare_reviewed_scope((tailing.id, "tail_repaired_dna"), reference)
    adapters=g.input("adapters","obsolete Multiplexing kit adapter strands",MaterialKind.ADAPTER,state=adapter_scene())
    ligase=g.input("ligase","cited Illumina library DNA ligase",MaterialKind.CATALYST)
    ligated=g.product("ligated_fragments","adapter-ligated target fragments; carrier background unresolved",MaterialKind.MOLECULAR,
        state=ligated_fragment_scene(tailed.state, adapters.state), inferred=True,
        source=source+"; inferred representative target only; carrier products unresolved")
    g.react("adapter_ligation","Multiplexing adapters join both ends",StepKind.LIGATION,
        ((tailed,InputRole.TEMPLATE),(adapters,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),
        (ligated,),geometry=AdapterLigationGeometry.known("cohesive", tailed.state, adapters.state,
            contact_pairs=tuple((adapters.state.overhangs[0], end) for end in tailed.state.overhangs),
            statement="Vendor obsolete Multiplexing oligos have a3′T strand for the source-qualified end-preparation reference."))
    kit_pcr_source = ("Illumina Multiplexing Sample Preparation Guide (kit 1005709): PCR Primer InPE 1.0, "
                      "InPE 2.0 and PCR Primer Index in one reaction; sequences from Illumina Adapter "
                      "Sequences 1000000002694 v22 pp. 100-101")
    p5=g.input("p5_primer","Multiplexing PCR Primer InPE 1.0",MaterialKind.OLIGO,state=Construct(p5_primer()))
    pre=g.input("pre_index_primer","Multiplexing PCR Primer InPE 2.0 (inferred kit component)",
                MaterialKind.OLIGO,state=Construct(p7_preindex_primer()),inferred=True,source=kit_pcr_source)
    p7=g.input("indexed_p7_primer","Multiplexing PCR Primer Index (six-base i7; per-cell index not printed)",MaterialKind.OLIGO,state=tuple(indexed_p7_primer()))
    polymerase=g.input("pcr_polymerase","library PCR polymerase (not named in the Methods)",MaterialKind.CATALYST)
    g.declare_reviewed_scope((pre.id,), kit_pcr_source)
    amplified=g.product("indexed_amplicons","indexed target amplicons with unresolved carrier-derived background",MaterialKind.MOLECULAR,state=final_library())
    contact = native_primer_contact(ligated.state)
    pre_anneal = 1 + sum(len(part) for part in adapter_top())
    pre_construct = Construct(p7_preindex_primer())
    first_pcr = StrandPCRGeometry(
        ligated.state,
        tuple(PCRStrandContact(strand, pre.id, pre_construct, pre_anneal) for strand in ("top", "bottom")),
        'INFERRED — kit chemistry: InPE 2.0 pairs over the 3′ dA and the whole '
        '5′-phosphorylated adapter arm at the 3′ end of each ligated strand. InPE 1.0 then '
        'binds the Read 1 complement on that copy, and the index primer binds through its '
        '13-base GTGACTGGAGTTC end on the InPE 2.0 extension, adding P7 and the six-base i7.')
    g.react("indexed_pcr","The first PCR adds the cell index",StepKind.PCR,
        ((ligated,InputRole.TEMPLATE),(p5,InputRole.STRUCTURAL),(pre,InputRole.STRUCTURAL),
         (p7,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),(amplified,),
        geometry=first_pcr)
    g.annotate(DetailView('indexed_pcr', 'Possible InPE 1.0 stem contact on the ligated strand',
                          contact.statement + ' This 13-base match is shared with InPE 2.0 and '
                          'is not the kit-intended first contact.', state=contact))
    preindex, _ = first_pcr.bindings()
    founder = preindex.product("Representative first copy initiated by Multiplexing PCR Primer InPE 2.0")
    founder_view = Scene()
    founder_view.strand("founder strand", list(founder), label=founder.name)
    g.annotate(DetailView(amplified.id, "INFERRED — one first copy from the ligated genomic strand",
                          "The primer body is incorporated into this daughter. The copied "
                          "opposite segment follows the retained ligation precursor; this one "
                          "copy does not establish a completed indexed duplex.",
                          state=founder_view))
    selector=g.input("size_selection","2%E-gel,160–300bp",MaterialKind.SELECTION)
    selected=g.product("selected_amplicons","160–300bp first-PCR fraction",MaterialKind.MOLECULAR,state=amplified.state)
    rejected=g.product("rejected_sizes","first E-gel off-size DNA",MaterialKind.WASTE)
    g.react("size_select","The first gel retains 160–300 bp fragments",StepKind.SELECTION,
        ((amplified,InputRole.TEMPLATE),(selector,InputRole.SELECTION)),(selected,rejected))
    g.discard(rejected,"E-gel fraction outside the160–300bp selected window is not recovered")
    final_p5=g.input("final_p5_primer","Illumina P5 primer (inferred standard flow-cell sequence)",MaterialKind.OLIGO,
                     state=Construct([seg("P5", il.P5, "p5", inferred=True)]),inferred=True)
    final_p7=g.input("final_p7_primer","Illumina P7 primer (inferred standard flow-cell sequence)",MaterialKind.OLIGO,
                     state=Construct([seg("P7", il.P7, "p7", inferred=True)]),inferred=True)
    second_pcr_source = "Jin et al., Nature Methods, DNase I digestion and Pico-Seq library preparation, PMC4697938"
    final_polymerase = g.input("final_pcr_polymerase", "Polymerase for the separate second PCR",
                               MaterialKind.CATALYST, source=second_pcr_source)
    final_program = g.input("final_pcr_program", "98 °C 10 s, 68 °C 30 s, 72 °C 30 s; 22 cycles",
                             MaterialKind.CONDITION, source=second_pcr_source)
    g.declare_reviewed_scope((final_polymerase.id, final_program.id), second_pcr_source)
    copied_duplex = Construct(selected.state.segments, name="Representative selected second-round copy")
    final_product=g.product("final_amplicons","second-PCR amplified fragments",
                            MaterialKind.MOLECULAR,state=copied_duplex)
    g.react("final_pcr","P5/P7 primers amplify the selected DNA",StepKind.PCR,
        ((selected,InputRole.TEMPLATE),(final_p5,InputRole.STRUCTURAL),(final_p7,InputRole.STRUCTURAL),
         (final_polymerase,InputRole.CATALYST),(final_program,InputRole.CONDITION)),
         (final_product,),source=second_pcr_source,geometry=final_round_reference(selected.state))
    original_view = Scene.duplex(selected.state.segments,
                                 label='INFERRED — selected E-gel precursor in the PCR mixture')
    original_view.note('top', 'The first-round indexed molecule supplies the repeat-copy template.')
    g.annotate(DetailView(final_product.id, 'INFERRED — first-round parent of the second PCR',
                          'The original can accompany the PCR products. Its later recovery is unassigned.',
                          state=original_view))
    final_selector=g.input("final_size_selection","second160–300bp E-gel selection",MaterialKind.SELECTION)
    library=g.product("library","twice E-gel-selected scDNase library",MaterialKind.LIBRARY,state=final_product.state)
    final_reject=g.product("final_rejected_sizes","second E-gel off-size DNA",MaterialKind.WASTE)
    g.react("final_size_select","The second gel retains 160–300 bp fragments",StepKind.SELECTION,
        ((final_product,InputRole.TEMPLATE),(final_selector,InputRole.SELECTION)),(library,final_reject))
    g.discard(final_reject,"second E-gel off-size fractions are not recovered")
    g.sequence(library, SequencingPlan(library=library.state, primers=SEQ_PRIMERS,
        acquired_roles=("Read 1",), unassigned_roles=("Index 1 (i7)",),
        limitation="For the selected single mouse ES cell GSM1697057, the archive "
                   "identifies SRR2057611 as single-end HiSeq 2000. The general Methods "
                   "specify HiSeq 2500. The study does not report cycle counts or index acquisition."))
    g.declare_reviewed_scope(("cell","nuclease","digest","carrier","proteinase_k","stop_buffer","stop_digest",
        "dna_extraction","extract_dna","dna_precipitant","recover_dna","end_repair_mix","end_prepare","adapters","ligase","adapter_ligation",
        "p5_primer","indexed_p7_primer","pcr_polymerase","indexed_pcr",
        "size_selection","size_select","final_p5_primer","final_p7_primer","final_pcr","final_size_selection","final_size_select","library"),source)
    return g.require_publishable()
