"""Protocol-owned source, oligos, workflow and reaction graph."""
import illumina as il
import nextera as nx
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp
from circular import CircularizationGeometry
from endprep import ThreePrimeOverhangAdapter, dA_tailed_scene, ligation_product_scene, react_dA_tail_then_ligate, repair_and_dA_tail
from protocol_model import closed_circle, molecule, role
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal

PCR_PRIMER_EXCEPTIONS = {
    "wgs_pcr": "PNAS SI Appendix, Whole-genome sequencing, names the TruSeq PCR Primer "
               "Cocktail for the matched-WGS aliquot. Illumina does not print the component "
               "oligo sequences of that cocktail; the BotSeqS TS-PCR primers are specified "
               "only for the bottlenecked library PCR.",
}

BOTSEQS_TYPICAL_DILUTION_FOLD = 100_000

BOTSEQS_INSERT_BP = 350

BOTSEQS_READ_BP = 100

# PNAS SI Appendix (Hoang et al. 2016), SI Materials and Methods, "Dilution of
# Y-adapter-ligated molecules" and "PCR amplification of diluted Y-adapter-ligated
# molecules" (sapp.pdf.txt lines 4-28). The same primers and program appear in US
# 12,359,250 B2 Example 1, read earlier as a lead. '*' = one 3' phosphorothioate bond.
SI_PCR = ("Hoang et al. PNAS (2016) SI Appendix, SI Materials and Methods: 'PCR amplification "
          "of diluted Y-adapter-ligated molecules'; cycles per library from Dataset S1 Table S1")
TS_PCR_OLIGO1_WRITTEN = "AATGATACGGCGACCACCGAG*A"
TS_PCR_OLIGO2_WRITTEN = "CAAGCAGAAGACGGCATACGA*G"
TS_PCR_OLIGO1 = TS_PCR_OLIGO1_WRITTEN.replace("*", "")
TS_PCR_OLIGO2 = TS_PCR_OLIGO2_WRITTEN.replace("*", "")
# Dataset S1 Table S1: 36 of 44 libraries 10^5-fold/18 cycles, six 10^7-fold/20 cycles,
# two low-input PMS2-/- libraries 10-fold/20 cycles.
PCR_CYCLES = (18, 20)

TRUSEQ_Y_END = ThreePrimeOverhangAdapter(
    "TruSeq Y adapter", il.STEM + "T", il.STEM_COMPLEMENT)

def inferred_y_ligation(tailed: Scene, adapter: Scene):
    """The TruSeq universal adapter's 3′ dT pairs with each fragment 3′ dA."""
    return AdapterLigationGeometry.known(
        "cohesive", tailed, adapter,
        statement="The PNAS Methods name the TruSeq DNA PCR-Free kit. Its standard "
                  "single-index Y adapter (Illumina adapter sequences) carries a 3′ dT that "
                  "pairs with each fragment's 3′ dA. The paper does not report the index "
                  "member carried by each library.",
    )


def _botseqs_workflow(library: Construct) -> Workflow:
    dna = molecule("sheared genomic DNA", (role("genomic fragments with native endpoints"),))
    repaired = Construct([role("genomic insert")], name="end-repaired genomic insert")
    prepared = repair_and_dA_tail(repaired)
    ligated = ligation_product_scene(library, "genomic insert",
                                     label="TruSeq PCR-free molecules",
                                     adapter_group="Illumina Y adapter")
    ligated_plain = ligation_product_scene(
        library, "genomic insert", label="bottlenecked adapter-ligated library",
        adapter_group="Illumina Y adapter", highlight_components=False)
    families = molecule("amplified bottlenecked library", tuple(library))
    w = Workflow(MolecularState("Sheared genomic DNA", tuple(dna.rows())))
    w.react("End-repair the sheared fragments",
            Scene.duplex(list(repaired), unpaired=("genomic insert'",)).rows(),
            name="end-repaired DNA")
    react_dA_tail_then_ligate(
        w, prepared, TRUSEQ_Y_END, ligated,
        dA_action="Add one 3-prime dA to each end",
        ligation_action="INFERRED — canonical TruSeq adapter compatibility",
        ligation_note="Adapter orientation distinguishes Watson and Crick descendants.")
    w.react("Dilute to about one haploid-genome equivalent", ligated_plain.rows(),
            name="bottlenecked adapter-ligated library",
            note="For 500 ng input the typical dilution was 100,000-fold; it is imposed before PCR.")
    w.react("PCR-amplify and paired-end sequence redundantly", families.rows(),
            name="amplified BotSeqS DNA (families are computational groups)",
            note="The two genomic endpoints are the endogenous family key; no synthetic UMI is used. "
                 "P5/P7-terminal TS-PCR primers, Q5 Hot Start, 18 or 20 cycles and a 1.0x AMPure "
                 "cleanup (SI Appendix).")
    return w


def _botseqs_final_rows(library: Construct):
    """Draw the actual adapter-ligation boundaries on the canonical TruSeq molecule."""
    sc = ligation_product_scene(library, "genomic insert", label=library.name,
                                adapter_group="Illumina Y adapter",
                                highlight_components=False)
    sc.labels("top")
    return sc.rows()


# Standard TruSeq single-index adapter strands (Illumina Adapter Sequences, TruSeq
# Universal Adapter and TruSeq Adapter, Index N), drawn as inferred vendor chemistry for
# the source-named TruSeq DNA PCR-Free kit (2026-12-20 rule: no exact kit revision is
# needed for standard TruSeq parts). The PNAS paper names the kit but not its index set,
# so only the i7 index bases stay open. No synthetic UMI is installed; native endpoint
# coordinates are the analysis key. The SI TS-PCR primers are 22-base prefixes of the
# P5 and P7 termini these strands carry.
TRUSEQ_ADAPTER_SOURCE = ("Illumina Adapter Sequences (document 1000000002694), TruSeq "
                         "Universal Adapter and TruSeq single-index adapter; standard vendor "
                         "chemistry for the TruSeq DNA PCR-Free kit named in the PNAS Methods")
SAMPLE_INDEX = feature("sample_index_i7", "sample_index", "whitelist",
                       whitelist="TruSeq DNA PCR-Free single-index adapters; the paper "
                                 "does not report which index each library carried")


def truseq_adapter_parts():
    """Universal (P5/Read 1) and single-index (Read 2/i7/P7) adapter strands, 5'->3'."""
    universal = (
        Segment("P5 terminal TS-PCR1 region", TS_PCR_OLIGO1, "p5", inferred=True),
        Segment("remaining P5/Read 1 arm", il.TRUSEQ_P5_FULL[len(TS_PCR_OLIGO1):-13], "r1",
                inferred=True),
        Segment("universal paired core", il.TRUSEQ_P5_FULL[-13:-1], inferred=True),
        Segment("adapter 3′ dT", il.TRUSEQ_P5_FULL[-1], inferred=True),
    )
    indexed = (
        Segment("indexed paired core", il.INDEX1_PRIMER[:12], inferred=True),
        Segment("Read 2 adapter arm", il.INDEX1_PRIMER[12:], "r2", inferred=True),
        Segment("i7 index (member not reported)", "N" * 6, "i7", placeholder=True,
                inferred=True, feature=SAMPLE_INDEX),
        Segment("P7 internal region", il.P7_RC[:-len(TS_PCR_OLIGO2)], "p7", inferred=True),
        Segment("terminal TS-PCR2 complement", revcomp(TS_PCR_OLIGO2), "p7", inferred=True),
    )
    if universal[2].top != revcomp(indexed[0].top):
        raise ValueError("TruSeq adapter cores must pair")
    return universal, indexed


def truseq_adapter_scene():
    universal, indexed = truseq_adapter_parts()
    adapter = Scene()
    adapter.strand("universal", universal, label="INFERRED TruSeq universal adapter")
    adapter.anneal("indexed", indexed, to="universal",
                   pair=(indexed[0].name, universal[2].name), mod5="p",
                   unpaired=tuple(part.name for part in indexed[1:]),
                   label="INFERRED TruSeq single-index adapter")
    adapter.overhang("universal", universal[-1].name, polarity="3-prime", owner="adapter",
                     text="3′ dT")
    return adapter


def final_library():
    universal, indexed = truseq_adapter_parts()
    con = Construct([*universal, role("genomic insert"),
                     Segment("dA junction", "A", inferred=True), *indexed],
                    name="BotSeqS TruSeq PCR-Free library (inferred vendor adapters)")
    primers=(sp.TRUSEQ["R1"],sp.TRUSEQ["I1"],sp.TRUSEQ["R2"])
    problems=sp.verify(con,primers,required_roles=tuple(p.role for p in primers))
    if problems:raise ValueError("BotSeqS candidate readout: "+"; ".join(problems))
    return con,primers

FINAL_LIBRARY, SEQ_PRIMERS = final_library()
TITLE = 'BotSeqS — bottleneck sequencing system'
NOTES = '01_botseqs.html'
SOURCE = '<a href="https://doi.org/10.1073/pnas.1607794113">Hoang et al., <i>PNAS</i> (2016)</a>.'
SUMMARY = ('The two reads locate the genomic endpoints used to group Watson and Crick read families. '
           'The opening pool already carries Y adapters from ligation to end-prepared fragments. '
           'BotSeqS dilutes this pool before PCR, and the optional matched WGS aliquot is kept separately.')
CAVEAT = ('INFERRED — the adapter strands are the standard TruSeq universal and single-index adapters of the TruSeq DNA PCR-Free kit named in the Methods (Illumina adapter sequences); the paper does not report the index set or member, so the six i7 bases are drawn as N. A dual-index HT adapter would add an i5 index without changing either terminus. The post-dilution PCR primers (TS-PCR Oligo1/Oligo2, one 3-prime phosphorothioate), '
          'Q5 Hot Start polymerase, cycling, 1.0x AMPure cleanup and the pBlueScript-carrier serial '
          'dilution are from the PNAS SI Appendix; per-library dilution (10-, 10^5- or 10^7-fold) '
          'and cycle number (18 or 20) are from Dataset S1 Table S1. The TruSeq PCR-Free adapter '
          'index set and whether an index read was acquired are not stated. '
          'INFERRED: the 350-bp size selection is placed after end repair following the 2017 '
          'TruSeq DNA PCR-Free guide; the 2016 kit revision used was not inspected.')
READ_LENGTHS = {'Read 1': 100, 'Read 2': 100}
FINAL_CAPTION = 'INFERRED — standard TruSeq single-index adapters of the named PCR-Free kit; error correction comes from the post-ligation bottleneck and shared genomic endpoints, not an added barcode.'
SEQUENCING_INTRO = (
    "Read 1 and Read 2 identify both mapped fragment endpoints. Their coordinate pair is the "
    "endogenous family identifier. Opposite read-to-end assignments separate Watson and Crick "
    "subfamilies from the same coordinates. The downstream change and template-molecule tables "
    "summarize these families after alignment."
)
def oligos():
    return [f"TS-PCR Oligo1 (SI Appendix): 5′-{TS_PCR_OLIGO1_WRITTEN}-3′",
            f"TS-PCR Oligo2 (SI Appendix): 5′-{TS_PCR_OLIGO2_WRITTEN}-3′"]
def final_rows():
    return _botseqs_final_rows(FINAL_LIBRARY)
def workflow():
    return _botseqs_workflow(FINAL_LIBRARY)

def adapter_ligated_precursor(tailed: Scene) -> Scene:
    """Both strands of the Y-adapter product carry P5 at one end and P7 at the other."""
    universal, indexed = truseq_adapter_parts()
    insert, top_a = tailed.strands["top"].segs
    opposite, bottom_a = tailed.strands["bottom"].segs
    wings = tuple(part.name for part in indexed[1:])
    joined = Scene()
    joined.strand("ligated top", (*universal, insert, top_a, *indexed),
                  label="INFERRED TruSeq adapter-ligated strand")
    joined.anneal("ligated bottom", (*universal, opposite, bottom_a, *indexed), to="ligated top",
                  pair=(indexed[0].name, universal[2].name),
                  unpaired=(universal[0].name, universal[1].name, opposite.name, *wings),
                  label="INFERRED opposite adapter-ligated strand")
    joined.junction("ligated top", universal[-1].name, insert.name, "adapter-to-insert bond")
    joined.junction("ligated top", top_a.name, indexed[0].name, "insert-to-adapter bond")
    return joined


def protocol_graph():
    library = FINAL_LIBRARY
    primers = SEQ_PRIMERS
    source = "Hoang et al., PNAS (2016); doi:10.1073/pnas.1607794113"
    graph = ProtocolGraph("BotSeqS", authority=source)
    genomic = graph.input(
        "genomic_dna", "Qiagen AllPrep tissue genomic DNA, 34 ng–1 µg in 55 µL TE",
        MaterialKind.BIOLOGICAL,
        state=molecule("genomic DNA", (role("genomic DNA"),)), primary=True)
    shearing = graph.input("shearing_condition",
                           "BioRuptor, high intensity, 15 s on / 90 s off, seven cycles at 3 °C",
                           MaterialKind.CONDITION)
    fragments = graph.product(
        "sheared_fragments", "sheared genomic DNA with native endpoints",
        MaterialKind.MOLECULAR,
        state=molecule("sheared genomic DNA", (role("genomic fragments with native endpoints"),)))
    graph.react("shear", "Shear genomic DNA", StepKind.FRAGMENTATION,
                ((genomic, InputRole.TEMPLATE), (shearing, InputRole.CONDITION)),
                (fragments,))
    repair = graph.input("end_repair_mix",
                         "TruSeq DNA PCR-Free end-repair reagents (standard low-input protocol)",
                         MaterialKind.CATALYST)
    repaired_state = Construct([role("genomic insert")], name="end-repaired genomic insert")
    repaired = graph.product("repaired_fragments", "end-repaired genomic fragments",
                             MaterialKind.MOLECULAR, state=repaired_state)
    graph.react("end_repair", "End-repair the sheared fragments", StepKind.END_REPAIR,
                ((fragments, InputRole.TEMPLATE), (repair, InputRole.CATALYST)),
                (repaired,))
    size_beads = graph.input(
        "size_selection", "TruSeq DNA PCR-Free bead selection for 350-bp inserts",
        MaterialKind.SELECTION, inferred=True,
        source=source + "; Methods: 'selection for 350-bp insert sizes'. Placement after end "
               "repair follows the October 2017 TruSeq DNA PCR-Free guide (1000000039279 v00), "
               "not the uninspected 2016 kit revision")
    selected = graph.product("size_selected", "350-bp-insert-selected end-repaired fragments",
                             MaterialKind.MOLECULAR, state=repaired_state, inferred=True)
    off_size = graph.product("off_size_fragments", "fragments outside the selected size window",
                             MaterialKind.WASTE, inferred=True)
    graph.react("select_size", "Select the 350-bp insert size", StepKind.SELECTION,
                ((repaired, InputRole.TEMPLATE), (size_beads, InputRole.SELECTION)),
                (selected, off_size), changes_molecule=False)
    graph.discard(off_size, "bead supernatants discarded during size selection")
    tailing = graph.input("a_tailing_enzyme", "TruSeq DNA PCR-Free A-tailing mix",
                          MaterialKind.CATALYST)
    tailed_state = repair_and_dA_tail(repaired_state)
    tailed = graph.product("tailed_fragments", "dA-tailed genomic fragments",
                           MaterialKind.MOLECULAR, state=dA_tailed_scene(tailed_state),
                           chemical_state=tailed_state)
    graph.react("a_tail", "Add one 3-prime dA to each end", StepKind.TAILING,
                ((selected, InputRole.TEMPLATE), (tailing, InputRole.CATALYST)),
                (tailed,))
    adapter_state = truseq_adapter_scene()
    adapters = graph.input("truseq_y_adapters",
                           "INFERRED TruSeq DNA PCR-Free single-index Y adapter",
                           MaterialKind.ADAPTER, state=adapter_state, inferred=True,
                           source=TRUSEQ_ADAPTER_SOURCE)
    ligase = graph.input("adapter_ligase", "TruSeq DNA PCR-Free ligation reagents",
                         MaterialKind.CATALYST)
    adapted = graph.product("adapted_pool", "INFERRED TruSeq adapter-ligated fragments",
                            MaterialKind.MOLECULAR, state=adapter_ligated_precursor(tailed.state),
                            inferred=True, source=source+"; adapter strands: "+TRUSEQ_ADAPTER_SOURCE)
    graph.react("adapter_ligation", "INFERRED — ligate TruSeq Y adapters to both dA-tailed ends", StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (adapted,),
                geometry=inferred_y_ligation(tailed.state, adapter_state))

    split_condition=graph.input("reference_split_condition",
        "SI WGS route:10 µL of the20 µL adapter pool for matched WGS when prepared from this pool; "
        "the remaining source material supplies the bottleneck", MaterialKind.CONDITION, source=SI_PCR)
    bot_aliquot=graph.product("botseqs_aliquot","adapter-ligated material assigned to BotSeqS",MaterialKind.MOLECULAR,state=adapted.state)
    reference=graph.product("reference_aliquot","optional matched-WGS aliquot (source subset)",MaterialKind.MOLECULAR,state=adapted.state)
    graph.react("reference_split","Retain an optional matched-WGS aliquot before bottleneck dilution",StepKind.SPLIT,
        ((adapted,InputRole.TEMPLATE),(split_condition,InputRole.CONDITION)),(bot_aliquot,reference),changes_molecule=False,
        source="PNAS SI Whole-genome sequencing; main article describes same DNA or same library references")
    wgs_primer_source = "Published BotSeqS SI, Whole-genome sequencing"
    wgs_primers = graph.input("wgs_primer_cocktail", "TruSeq PCR Primer Cocktail",
                              MaterialKind.MOLECULAR, source=wgs_primer_source)
    wgs_forward=graph.product("wgs_forward","Forward component of the TruSeq cocktail",MaterialKind.OLIGO)
    wgs_reverse=graph.product("wgs_reverse","Reverse component of the same TruSeq cocktail",MaterialKind.OLIGO)
    graph.react("wgs_primer_inventory", "Identify the two primer roles in the supplied TruSeq cocktail",
                StepKind.GENERIC, ((wgs_primers, InputRole.TEMPLATE),),
                (wgs_forward, wgs_reverse), changes_molecule=False, source=wgs_primer_source)
    graph.declare_reviewed_scope((wgs_primers.id, "wgs_primer_inventory"), wgs_primer_source)
    wgs_mix=graph.input("wgs_polymerase","TruSeq PCR Master Mix per manufacturer instructions",MaterialKind.CATALYST)
    wgs_amp=graph.product("wgs_amplified","matched-WGS PCR product",MaterialKind.MOLECULAR,state=library)
    graph.react("wgs_pcr","Amplify the retained matched-WGS aliquot",StepKind.PCR,
        ((reference,InputRole.TEMPLATE),(wgs_forward,InputRole.STRUCTURAL),(wgs_reverse,InputRole.STRUCTURAL),
         (wgs_mix,InputRole.CATALYST)),(wgs_amp,),geometry=PCRGeometry.unavailable(reference.state,
            reason="This aliquot is taken from the adapter-ligated stock before dilution. "
                   "Illumina does not print the component sequences of the TruSeq PCR "
                   "Primer Cocktail, so its two contacts on the P5 and P7 adapter ends "
                   "are not drawn."), source=wgs_primer_source)
    wgs_beads=graph.input("wgs_beads","1.0× AMPure XP for WGS PCR cleanup",MaterialKind.SELECTION)
    wgs_library=graph.product("wgs_library","matched-WGS reference library (where prepared)",MaterialKind.LIBRARY,state=library)
    wgs_waste=graph.product("wgs_waste","WGS cleanup supernatant",MaterialKind.WASTE)
    graph.react("wgs_cleanup","Purify the matched-WGS PCR with1.0× AMPure",StepKind.CLEANUP,
        ((wgs_amp,InputRole.TEMPLATE),(wgs_beads,InputRole.SELECTION)),(wgs_library,wgs_waste),changes_molecule=False)
    graph.discard(wgs_waste,"physically removed AMPure supernatant")
    graph.sequence(wgs_library,SequencingPlan(acquired_roles=("Read 1","Read 2"),
        read_lengths={"Read 1":100,"Read 2":100},
        limitation="The SI specifies paired 100-base reads on HiSeq 2500 for the matched WGS branch. "
        "Thirty-two of 34 individuals had matched WGS, and two used Sanger sequencing. "
        "The SI does not state whether an index read was acquired for this branch."))

    dilution = graph.input(
        "dilution_bottleneck",
        "dilution of Y-adapter-ligated DNA (20 µL): serial 2 µL into 18 µL transfers in TE with "
        "1 ng/µL pBlueScript carrier, 2 µL used as PCR template; typically 10^5-fold for 500 ng "
        "input, chosen from 10^3–10^7 dilutions test-sequenced 2x50 on MiSeq (SI Fig. S1); "
        "Dataset S1 lists 10-, 10^5- and 10^7-fold final dilutions",
        MaterialKind.CONDITION,
        source="Hoang et al. PNAS (2016) SI Appendix 'Dilution of Y-adapter-ligated molecules', "
               "'MiSeq run and analysis', Fig. S1; Dataset S1 Table S1")
    bottleneck = graph.product("bottleneck", "bottlenecked adapter-ligated molecules",
                               MaterialKind.MOLECULAR, state=bot_aliquot.state)
    excluded = graph.product("excluded_molecules", "unsampled adapter stock and serial-dilution material",
                             MaterialKind.MOLECULAR)
    graph.react("bottleneck_sampling", "Dilute to about one haploid-genome equivalent",
                StepKind.SAMPLING,
                ((bot_aliquot, InputRole.TEMPLATE), (dilution, InputRole.CONDITION)),
                (bottleneck, excluded), changes_molecule=False)
    graph.mark_terminal(Terminal(excluded.id,Disposition.UNRESOLVED,
        "These molecules do not enter the sampled PCR aliquot. Remaining source/serial stock "
        "is not thereby a physical discard; matched WGS retention is a separate source branch."))

    forward = graph.input("pcr_forward",
                          f"TS-PCR Oligo1 5′-{TS_PCR_OLIGO1_WRITTEN}-3′, HPLC-purified, 0.5 µM",
                          MaterialKind.OLIGO, state=Construct([Segment("primer",TS_PCR_OLIGO1,note="one terminal 3′ phosphorothioate")],name="TS-PCR Oligo1"), source=SI_PCR)
    reverse = graph.input("pcr_reverse",
                          f"TS-PCR Oligo2 5′-{TS_PCR_OLIGO2_WRITTEN}-3′, HPLC-purified, 0.5 µM",
                          MaterialKind.OLIGO, state=Construct([Segment("primer",TS_PCR_OLIGO2,note="one terminal 3′ phosphorothioate")],name="TS-PCR Oligo2"), source=SI_PCR)
    mix = graph.input("pcr_master_mix", "NEB Q5 Hot Start High-Fidelity 2× Master Mix, "
                      "1× final in the 50 µL PCR", MaterialKind.MOLECULAR, source=SI_PCR)
    polymerase = graph.product("pcr_polymerase", "Polymerase from that master mix", MaterialKind.CATALYST)
    mix_components = graph.product("pcr_mix_components", "Other molecular components of that master mix",
                                   MaterialKind.MOLECULAR)
    graph.react("pcr_mix_inventory", "Identify co-present master mix contributions",
                StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (polymerase, mix_components),
                changes_molecule=False, source=SI_PCR)
    program = graph.input("pcr_program", "98 °C for 30 s, then 18 or 20 cycles of 98 °C for 10 s, "
                          "69 °C for 30 s and 72 °C for 30 s, then 72 °C for 2 min",
                          MaterialKind.CONDITION, source=SI_PCR)
    amplified = graph.product("amplified_library", "redundantly amplified BotSeqS PCR product",
                              MaterialKind.MOLECULAR, state=library)
    graph.react("library_pcr", "PCR-amplify the bottlenecked library", StepKind.PCR,
                ((bottleneck, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (mix_components, InputRole.STRUCTURAL), (program, InputRole.CONDITION)),
                (amplified,), source=SI_PCR, geometry=StrandPCRGeometry(
                    bottleneck.state,
                    tuple(PCRStrandContact(strand, reverse.id, reverse.state, len(TS_PCR_OLIGO2))
                          for strand in ("ligated top", "ligated bottom")),
                    "The SI primers are 22-base prefixes of P5 and P7. On the ligated Y-adapter "
                    "strands only TS-PCR Oligo2 has a site, at each strand's 3′ P7 end; "
                    "Oligo1 anneals to the complement of P5 on the resulting copies. The "
                    "adapter strands are the inferred standard TruSeq adapters."))
    beads = graph.input("ampure", "AMPure XP beads, 1.0x bead-to-sample ratio",
                        MaterialKind.CONDITION, source=SI_PCR)
    final = graph.product("sequencing_library", "purified BotSeqS library",
                          MaterialKind.LIBRARY, state=amplified.state)
    pcr_waste = graph.product("pcr_cleanup_waste", "1.0x AMPure supernatant (primers, short products)",
                              MaterialKind.WASTE)
    graph.react("pcr_cleanup", "Purify the PCR product with 1.0x AMPure XP", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (beads, InputRole.CONDITION)),
                (final, pcr_waste), source=SI_PCR, changes_molecule=False)
    graph.discard(pcr_waste, "AMPure supernatant removed")
    acquisition_source = ('Hoang et al. published BotSeqS Supplementary Information, sequenced '
                          'BotSeqS library and Figure S1; EGA study EGAS00001001838')
    instrument = graph.input("botseqs_hiseq_2500", "Illumina HiSeq 2500 rapid mode",
                             MaterialKind.CONDITION, source=acquisition_source)
    submitted = graph.product("botseqs_submitted", "Cleaned BotSeqS library submitted for paired acquisition",
                              MaterialKind.LIBRARY, state=final.state)
    graph.react("submit_botseqs", "Submit the retained BotSeqS library for paired-end sequencing",
                StepKind.GENERIC, ((final, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((instrument.id, "submit_botseqs", submitted.id), acquisition_source)
    graph.sequence(submitted, SequencingPlan(
        submitted.state, tuple(primers), ("Read 1", "Read 2"),
        {"Read 1": BOTSEQS_READ_BP, "Read 2": BOTSEQS_READ_BP},
        read_uses={"Read 1": "include", "Read 2": "include"},
        unassigned_roles=("Index 1 (i7)",),
        limitation="HiSeq 2500 rapid mode acquired 100 bases per mate. The 88-base span applies "
                   "to the downstream prevalence calculation after excluding seven leading and five trailing bases. "
                   "Template-molecule identifiers come from the aligned paired endpoints. "
                   "The study-level EGA archive lists both HiSeq 2000 and 2500. That aggregate inventory "
                   "does not assign a different instrument or fixed deposited read layout to this library. "
                   "The paper does not state whether the adapter's i7 index was read."))
    graph.declare_reviewed_scope((
        "genomic_dna", "shearing_condition", "shear", "end_repair_mix", "end_repair",
        "size_selection", "select_size", "a_tailing_enzyme", "a_tail", "truseq_y_adapters", "adapter_ligase",
        "adapter_ligation", "reference_split_condition", "reference_split", "wgs_forward", "wgs_reverse", "wgs_polymerase", "wgs_pcr", "wgs_beads", "wgs_cleanup", "wgs_library", "dilution_bottleneck", "bottleneck_sampling",
        "pcr_forward", "pcr_reverse", "pcr_master_mix", "pcr_mix_inventory", "pcr_polymerase",
        "pcr_program", "library_pcr", "amplified_library",
        "ampure", "pcr_cleanup", "pcr_cleanup_waste", "sequencing_library",
    ), source)
    return graph.require_publishable()
