"""Original m6A-seq / MeRIP-seq molecular model (Dominissini et al. 2012).

Source passages (author-hosted PDF of the published Nature article, text twin
Dominissini_Nature_2012.pdf.txt): Methods "RNA preparation" and "m6A-seq"
(lines 957-980) and "Calculation of coverage" (lines 1031-1040).
"""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import Construct, Scene, Segment, revcomp
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from adapter_ligation import AdapterLigationGeometry
from illumina import PE_PCR_PRIMER_2, TRUSEQ_P5_FULL, TRUSEQ_READ1
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
import seqprimers as sp
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)
from protocol_model import molecule,role

TITLE="m6A-seq / MeRIP-seq — antibody enrichment of methylated RNA"
NOTES="01_m6a-seq.html"
SOURCE='Defining source: <a href="https://doi.org/10.1038/nature11112">Dominissini et al., <i>Nature</i> (2012)</a>.'
HEPG2_SOURCE = (
    "2012 HepG2 GEO sample records GSM908337 (IP1) and GSM908341 (Input1), "
    "Extraction protocol. Both identify mRNA-seq box part 1004814."
)
CAVEAT = ("The GenElute selection view shows a short A/T pairing window. Total tract "
          "lengths remain open. The HepG2 study records identify Illumina mRNA-seq "
          "box 1004814. Both library arms come from the corresponding historical "
          "kit guide and oligo table. The precise 2012 stock revision remains open.")
SEQUENCING_ENDING = (
    "The 2012 study reports a 36-nt GAIIx read. Coverage analysis extends alignments "
    "to 100 nt in software. The read orientation relative to the starting RNA and "
    "any sample-index acquisition are unspecified."
)
READ1 = sp.custom("Read 1", "Legacy PE Read 1 Sequencing Primer", TRUSEQ_READ1,
                  "Illumina Adapter Sequences (2007–2012), p. 10; inferred kit assignment.")


def gen_elute_pairing():
 scene = Scene()
 tail = Segment("window into RNA poly(A)", "AAAAAA")
 oligo = Segment("window into bead oligo(dT)", "TTTTTT")
 scene.strand("rna", [role("transcript body"), tail], label="Polyadenylated RNA")
 scene.anneal("bead", [oligo], to="rna", pair=(oligo.name, tail.name),
              label="GenElute polystyrene bead–bound oligo(dT)")
 scene.note("rna", "The A/T window shows the binding interaction; neither full tract length is assigned.")
 return scene


KIT_CDNA_SOURCE = (
    HEPG2_SOURCE + " Dominissini et al., Nature Protocols 2013, steps 26–27 and Reagents; "
    "Illumina 1004898 Rev. D, First and Second Strand cDNA, End Repair and "
    "Adenylate 3′ Ends. Conditional reconstruction of the kit family."
)


def prepare_kit_cdna(graph, prefix, template):
    """Trace the period kit’s cDNA chemistry, with the original kit revision open."""
    fragment = Segment("Transcript-derived sequence", "X" * 40, placeholder=True)
    cds = Construct([fragment])
    hybrid = Scene()
    hybrid.strand("rna", [fragment], label="RNA fragment in a selected hybrid")
    copied = Segment("First cDNA strand", "x" * 40, placeholder=True)
    hybrid.anneal("first cDNA strand", [copied], to="rna",
                  pair=(copied.name, fragment.name), label="First-strand cDNA")
    duplex = Scene.duplex(list(cds), label="Double-stranded cDNA, regional view")
    repaired = blunt_duplex_scene(cds, label="Blunt phosphorylated cDNA in the reference kit",
                                  five_prime_phosphates=(True, True))

    primer = graph.input(prefix + "_random_primers", "Kit-family random DNA primers",
                         MaterialKind.OLIGO, inferred=True, source=KIT_CDNA_SOURCE)
    rt = graph.input(prefix + "_rt_enzyme", "SuperScript II reverse transcriptase",
                     MaterialKind.CATALYST, inferred=True, source=KIT_CDNA_SOURCE)
    second_mix = graph.input(prefix + "_second_strand_mix", "RNase H and DNA polymerase I",
                             MaterialKind.CATALYST, inferred=True, source=KIT_CDNA_SOURCE)
    repair = graph.input(prefix + "_end_repair_mix", "T4 DNA polymerase, Klenow and T4 PNK",
                         MaterialKind.CATALYST, inferred=True, source=KIT_CDNA_SOURCE)
    tail = graph.input(prefix + "_tailing_mix", "Klenow exo-minus",
                       MaterialKind.CATALYST, inferred=True, source=KIT_CDNA_SOURCE)
    datp = graph.input(prefix + "_datp", "Reference kit dATP", MaterialKind.MOLECULAR,
                       inferred=True, source=KIT_CDNA_SOURCE)
    graph.declare_reviewed_scope(
        (primer.id, rt.id, second_mix.id, repair.id, tail.id, datp.id), KIT_CDNA_SOURCE)
    for step, caption, kind, reagents, state in (
        ("first_strand", "Reverse-transcribe the fragmented RNA with random primers",
         StepKind.REVERSE_TRANSCRIPTION,
         ((primer, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)), hybrid),
        ("second_strand", "Synthesize second-strand cDNA",
         StepKind.EXTENSION, ((second_mix, InputRole.CATALYST),), duplex),
        ("end_repair", "Repair the cDNA to blunt, phosphorylated ends",
         StepKind.END_REPAIR, ((repair, InputRole.CATALYST),),
         repaired),
        ("da_tail", "Add one 3′ dA to each end of the cDNA duplex",
         StepKind.TAILING, ((tail, InputRole.CATALYST), (datp, InputRole.STRUCTURAL)), None),
    ):
        step_id = prefix + "_" + step
        if kind is StepKind.TAILING:
            retained_insert = Construct(template.state.strands["top"].segs)
            state = dA_tailed_scene(EndPreparedDuplex(retained_insert, True, "A", overhang_inferred=True),
                                    label="Blunted and dA-tailed cDNA in the reference kit")
        product = graph.product(step_id + "_product", caption, MaterialKind.MOLECULAR,
                                state=state, inferred=True, source=KIT_CDNA_SOURCE)
        graph.react(step_id, "INFERRED — " + caption, kind,
                    ((template, InputRole.TEMPLATE), *reagents), (product,), source=KIT_CDNA_SOURCE)
        graph.declare_reviewed_scope((step_id,), KIT_CDNA_SOURCE)
        template = product
    return template


KIT_FINISH_SOURCE = (
    HEPG2_SOURCE + " Illumina Guide 1004898 Rev. D, pp. 18–22; "
    "and Illumina Adapter Sequences (2007–2012), p. 10, Paired End DNA; "
    "reference oligo assignment for the documented kit box."
)


def finish_kit_cdna(graph, prefix, template):
    """Trace kit-family ligation, size selection, and amplification."""
    def inp(key, label, kind, state=None):
        material = graph.input(prefix + "_" + key, label, kind, state=state,
                               inferred=True, source=KIT_FINISH_SOURCE)
        graph.declare_reviewed_scope((material.id,), KIT_FINISH_SOURCE)
        return material

    def recover(key, label, source_material, method, *, size_select=False,
                kind=MaterialKind.MOLECULAR, output_id=None):
        step_id = prefix + "_" + key
        reagent = inp(key + "_supply", method, MaterialKind.SELECTION)
        kept = graph.product(output_id or step_id + "_kept", label, kind, state=source_material.state,
                             inferred=True, source=KIT_FINISH_SOURCE)
        waste = graph.product(step_id + "_waste", "Excluded workup fractions", MaterialKind.WASTE)
        graph.react(step_id, "INFERRED — " + label,
                    StepKind.SELECTION if size_select else StepKind.CLEANUP,
                    ((source_material, InputRole.TEMPLATE),(reagent, InputRole.SELECTION)),
                    (kept, waste), source=KIT_FINISH_SOURCE)
        graph.discard(waste, "Outside the retained reference preparation.")
        graph.declare_reviewed_scope((step_id,), KIT_FINISH_SOURCE)
        return kept

    # The period adapter table prints both strands. Retain the single
    # complementary stem and opposite unpaired tail in this kit comparison.
    acceptor_site = revcomp(PE_PCR_PRIMER_2[-33:])
    paired_nt = 13
    paired_arm = Segment("Adapter phosphorylated stem", acceptor_site[1:1 + paired_nt],
                         inferred=True)
    short_tail = Segment("Short unpaired PE arm", acceptor_site[1 + paired_nt:],
                         inferred=True)
    long_tail = Segment("Long unpaired PE arm", TRUSEQ_READ1[:-paired_nt - 1],
                        inferred=True)
    long_stem = Segment("Adapter complementary stem", revcomp(paired_arm.top), inferred=True)
    terminal = Segment("Adapter 3′ dT", TRUSEQ_READ1[-1], inferred=True)
    adapter = Scene()
    adapter.strand("adapter", (long_tail, long_stem, terminal), mod3="OH")
    adapter.anneal("opposite strand", (paired_arm, short_tail), to="adapter",
                   pair=(paired_arm.name, long_stem.name), mod5="P",
                   unpaired=(short_tail.name,))
    adapter.ligation_end("adapter", terminal.name, kind="cohesive", polarity="3-prime", owner="adapter")
    pool = inp("pe_adapter_mix", "Reference PE Adapter Oligo Mix, part 1001782",
               MaterialKind.ADAPTER, adapter)
    ligase = inp("adapter_ligase", "Reference T4 DNA ligase", MaterialKind.CATALYST)
    body, overhang = template.state.strands["top"].segs
    opposite, opposite_overhang = template.state.strands["bottom"].segs
    joined = Scene()
    joined.strand("ligated reference strand",
                  (long_tail, long_stem, terminal, body, overhang, paired_arm, short_tail),
                  label="Inferred ligated PE adapter and cDNA")
    joined.anneal("ligated reference partner",
                  (long_tail, long_stem, terminal, opposite, opposite_overhang, paired_arm, short_tail),
                  to="ligated reference strand", pair=(opposite.name, body.name),
                  unpaired=(long_tail.name, short_tail.name), label="Opposite cDNA strand")
    for strand, insert, tail in (("ligated reference strand", body, overhang),
                                 ("ligated reference partner", opposite, opposite_overhang)):
        joined.junction(strand, terminal.name, insert.name, "Adapter-to-cDNA ligation")
        joined.junction(strand, tail.name, paired_arm.name, "cDNA-to-adapter ligation")
    adapted = graph.product(prefix + "_adapted_cdna", "Reference adapter-ligated cDNA",
                            MaterialKind.MOLECULAR, state=joined, inferred=True,
                            source=KIT_FINISH_SOURCE)
    graph.react(prefix + "_attach_adapters", "INFERRED — ligate compatible adapters to the dA-tailed cDNA",
                StepKind.LIGATION,
                ((template, InputRole.TEMPLATE),(pool, InputRole.STRUCTURAL),(ligase, InputRole.CATALYST)),
                (adapted,), geometry=AdapterLigationGeometry.known(
                    "cohesive", template.state, adapter,
                    statement="The reference guide specifies the complementary 3′ dA/dT ends. "
                              "Both ends are drawn for the historical kit reference."),
                source=KIT_FINISH_SOURCE)
    graph.declare_reviewed_scope((prefix + "_attach_adapters",), KIT_FINISH_SOURCE)
    cleaned = recover("ligation_cleanup", "Recover adapter-ligated cDNA",
                      adapted, "MinElute column")
    selected = recover("gel_selection", "Recover the adapter-ligated cDNA band from a 2% gel",
                       cleaned, "Agarose gel excision and QIAquick gel recovery", size_select=True)
    pe1 = Construct([Segment("PE PCR Primer 1.0", TRUSEQ_P5_FULL, inferred=True)],
                    name="Reference PE PCR primer 1.0")
    pe2 = Construct([Segment("PE PCR Primer 2.0", PE_PCR_PRIMER_2, inferred=True)],
                    name="Reference PE PCR primer 2.0")
    forward = inp("pe1_primer", pe1.name, MaterialKind.OLIGO, pe1)
    reverse = inp("pe2_primer", pe2.name, MaterialKind.OLIGO, pe2)
    enzyme = inp("pcr_polymerase", "Reference Phusion DNA polymerase", MaterialKind.CATALYST)
    geometry = StrandPCRGeometry(
        selected.state,
        (PCRStrandContact("ligated reference strand", reverse.id, pe2, len(acceptor_site)),),
        "PE primer 2.0 pairs across insert 3′ dA and the phosphorylated adapter arm "
        "in the historical kit reference.", template_id=selected.id,
    )
    daughter, = geometry.bindings()
    first = daughter.product()
    completed = PrimerExtension(
        first, pe1, len(TRUSEQ_READ1),
        "The first copy carries the complement of the long PE adapter arm.",
    ).product()
    opposing = PrimerExtension(
        completed, pe2, len(acceptor_site),
        "Subsequent PCR copies retain the full PE primer tails at both ends.",
    ).product()
    if revcomp(completed.top().upper()).upper() != opposing.top().upper():
        raise ValueError("Reference PE products must form the completed PCR duplex")
    terminal_segments = [replace(part, inferred=True) for part in completed]
    copied = Scene.duplex(terminal_segments, label="Inferred completed reference PE amplicon")
    amplified = graph.product(prefix + "_amplified_cdna", "Reference PCR-amplified cDNA",
                              MaterialKind.MOLECULAR, state=copied, inferred=True,
                              source=KIT_FINISH_SOURCE)
    graph.react(prefix + "_amplify_library", "INFERRED — amplify the gel-selected cDNA with the PE primer pair for 15 cycles",
                StepKind.PCR,
                ((selected, InputRole.TEMPLATE),(forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL),(enzyme, InputRole.CATALYST)), (amplified,),
                geometry=geometry,
                source=KIT_FINISH_SOURCE)
    graph.declare_reviewed_scope((prefix + "_amplify_library",), KIT_FINISH_SOURCE)
    return recover("library_cleanup", "Purify PCR-amplified cDNA",
                   amplified, "QIAquick PCR purification", kind=MaterialKind.LIBRARY,
                   output_id=prefix + "_library")

def protocol_graph():
 graph=ProtocolGraph(TITLE,authority=SOURCE)
 total_rna = Scene()
 total_rna.strand("poly(A) RNA", (role("polyadenylated transcripts"),))
 total_rna.strand("other RNA", (role("other RNA"),))
 rna=graph.input("rna","DNase-treated total RNA (PerfectPure kits, 5 Prime)",MaterialKind.BIOLOGICAL,state=total_rna,primary=True)
 poly_dt=graph.input("poly_dt","GenElute oligo(dT) polystyrene beads (Sigma-Aldrich)",
                     MaterialKind.SELECTION)
 selected_bound=graph.product("bound_polya","GenElute bead-bound polyadenylated RNA",
                              MaterialKind.MOLECULAR,state=gen_elute_pairing())
 depleted=graph.product("non_poly_a","Unretained RNA and wash fractions",MaterialKind.WASTE)
 graph.react("select_polya","Bind poly(A) RNA to bead oligo(dT) and wash",StepKind.SELECTION,
             ((rna,InputRole.TEMPLATE),(poly_dt,InputRole.SELECTION)),(selected_bound,depleted))
 graph.discard(depleted,"Removed in the GenElute supernatant and filter washes")
 elution=graph.input("poly_a_elution_buffer","GenElute elution solution",MaterialKind.CONDITION)
 released = Scene()
 released.strand("rna", selected_bound.state.strands["rna"].segs,
                 label="Released polyadenylated RNA")
 selected=graph.product("poly_a_rna","Released polyadenylated RNA",
                        MaterialKind.MOLECULAR,state=released)
 spent_beads=graph.product("poly_a_spent_beads","GenElute beads retained by the spin filter",
                          MaterialKind.WASTE)
 graph.react("elute_polya","Elute selected RNA from the GenElute beads",StepKind.EXTRACTION,
             ((selected_bound,InputRole.TEMPLATE),(elution,InputRole.CONDITION)),(selected,spent_beads))
 graph.discard(spent_beads,"Retained on the spin filter after elution")
 fragmentation = graph.input("fragmentation_condition", "Zinc fragmentation buffer", MaterialKind.CONDITION)
 fragments = graph.product("fragments", "Approximately 100-nt poly(A) RNA fragments",
                           MaterialKind.MOLECULAR,
                           state=molecule("RNA fragments", (role("RNA fragment, with or without m6A"),)))
 graph.react("fragment", "Chemically fragment poly(A)-selected RNA", StepKind.FRAGMENTATION,
             ((selected, InputRole.TEMPLATE), (fragmentation, InputRole.CONDITION)), (fragments,))
 stop = graph.input("fragment_stop", "EDTA for stopping fragmentation", MaterialKind.CONDITION)
 stopped = graph.product("stopped_fragments", "Fragmented RNA after stopping the reaction",
                         MaterialKind.MOLECULAR, state=fragments.state)
 graph.react("stop_fragmentation", "Stop fragmentation before recovery", StepKind.QUENCHING,
             ((fragments, InputRole.TEMPLATE), (stop, InputRole.CONDITION)), (stopped,))
 def precipitate_and_resuspend(key, material, label):
  reagent = graph.input(key + "_conditions", "Ethanol precipitation and water resuspension",
                        MaterialKind.SELECTION)
  recovered = graph.product(key + "_recovered", label, MaterialKind.MOLECULAR, state=material.state)
  excluded = graph.product(key + "_excluded", "Excluded precipitation fraction", MaterialKind.WASTE)
  graph.react(key, "Precipitate and resuspend " + label.lower(), StepKind.CLEANUP,
              ((material, InputRole.TEMPLATE), (reagent, InputRole.SELECTION)),
              (recovered, excluded), changes_molecule=False)
  graph.discard(excluded, "Outside the recovered RNA preparation.")
  return recovered
 recovered_fragments = precipitate_and_resuspend("recover_fragments", stopped, "Fragmented RNA")
 ip_input=graph.product("ip_input","RNA aliquot for immunoprecipitation",MaterialKind.MOLECULAR,state=recovered_fragments.state)
 control=graph.product("input_control","matched input-control RNA fragments",MaterialKind.MOLECULAR,state=fragments.state)
 graph.react("split","Reserve matched input and IP aliquots",StepKind.SPLIT,((recovered_fragments,InputRole.TEMPLATE),),(ip_input,control),changes_molecule=False)
 antibody = graph.input("antibody", "Affinity-purified anti-m6A polyclonal antibody",
                        MaterialKind.MOLECULAR)
 ip_buffer = graph.input("ip_buffer", "IPP buffer", MaterialKind.CONDITION)
 complexes = graph.product("rna_antibody", "Incubated RNA and antibody mixture",
                           MaterialKind.MOLECULAR, state=ip_input.state)
 graph.react("bind_antibody", "Incubate RNA with anti-m6A antibody for 2 h at 4 °C",
             StepKind.BINDING, ((ip_input, InputRole.TEMPLATE), (antibody, InputRole.STRUCTURAL),
                                (ip_buffer, InputRole.CONDITION)), (complexes,))
 beads = graph.input("protein_a", "Protein A beads", MaterialKind.SELECTION)
 selected_fragment = role("m6A-containing RNA fragment")
 bound_state = molecule("antibody-bound RNA", (selected_fragment,))
 bound = graph.product("bound", "Bead-bound RNA", MaterialKind.MOLECULAR, state=bound_state)
 unbound = graph.product("unbound", "Unbound RNA after capture", MaterialKind.WASTE)
 graph.react("immunoprecipitate", "Capture RNA–antibody complexes on Protein A beads for 2 h at 4 °C",
             StepKind.AFFINITY_CAPTURE, ((complexes, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
             (bound, unbound))
 graph.discard(unbound, "Excluded from the bead-bound RNA preparation.")
 washed = graph.product("ip_washed", "Washed bead-bound RNA", MaterialKind.MOLECULAR, state=bound_state)
 wash_waste = graph.product("ip_wash_waste", "Separated bead wash fractions", MaterialKind.WASTE)
 graph.react("wash_ip", "Wash captured beads extensively", StepKind.CLEANUP,
             ((bound, InputRole.TEMPLATE),), (washed, wash_waste))
 graph.discard(wash_waste, "Excluded wash fractions.")
 free_m6a = graph.input("free_m6a", "Free N6-methyladenosine competitor",
                         MaterialKind.MOLECULAR)
 elution_buffer = graph.input("ip_elution_buffer", "IPP buffer for competitive elution",
                              MaterialKind.CONDITION)
 eluted = graph.product("enriched", "Competitively eluted m6A-enriched RNA",
                        MaterialKind.MOLECULAR,
                        state=molecule("Released RNA after competition", (selected_fragment,)))
 retained_beads = graph.product("ip_spent_beads", "IP beads outside the eluate", MaterialKind.WASTE)
 graph.react("elute", "Competitively elute enriched RNA with free m6A", StepKind.EXTRACTION,
             ((washed, InputRole.TEMPLATE), (free_m6a, InputRole.STRUCTURAL),
              (elution_buffer, InputRole.CONDITION)), (eluted, retained_beads))
 graph.discard(retained_beads, "Outside the recovered RNA eluate.")
 enriched = precipitate_and_resuspend("recover_ip_eluate", eluted, "Eluted IP RNA")
 reviewed = [
     "rna", "poly_dt", "select_polya", "poly_a_elution_buffer", "elute_polya",
     "fragmentation_condition", "fragment", "fragment_stop", "stop_fragmentation",
     "recover_fragments_conditions", "recover_fragments", "split", "antibody",
     "ip_buffer", "bind_antibody", "protein_a", "immunoprecipitate", "wash_ip", "free_m6a", "ip_elution_buffer", "elute",
     "recover_ip_eluate_conditions", "recover_ip_eluate",
 ]
 for prefix,template in (("ip",enriched),("input",control)):
  prepared_cdna = prepare_kit_cdna(graph, prefix, template)
  library = finish_kit_cdna(graph, prefix, prepared_cdna)
  loading = graph.input(prefix + "_cluster_condition", "10 pM per sample for GAIIx cluster generation",
                        MaterialKind.CONDITION, source=SOURCE)
  loaded = graph.product(prefix + "_loaded_library", "Library allocated to GAIIx cluster generation",
                         MaterialKind.LIBRARY, state=library.state)
  graph.react(prefix + "_load_library", "Allocate the prepared library for GAIIx acquisition",
              StepKind.GENERIC, ((library, InputRole.TEMPLATE), (loading, InputRole.CONDITION)),
              (loaded,), changes_molecule=False, source=SOURCE)
  graph.sequence(loaded, SequencingPlan(
      library=Construct(loaded.state.strands['top'].segs), primers=(READ1,),
      acquired_roles=('Read 1',), read_lengths={'Read 1': 36},
      read_uses={'Read 1': 'include'}, unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
      limitation=SEQUENCING_ENDING,
  ))
  graph.declare_reviewed_scope((loading.id, prefix + "_load_library", loaded.id), SOURCE)
  graph.declare_reviewed_scope((library.id,), KIT_FINISH_SOURCE)
 graph.declare_reviewed_scope(reviewed,SOURCE)
 return graph.require_publishable()
