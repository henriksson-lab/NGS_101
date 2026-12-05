"""Original m6A-seq / MeRIP-seq molecular model (Dominissini et al. 2012).

Source passages (author-hosted PDF of the published Nature article, text twin
Dominissini_Nature_2012.pdf.txt): Methods "RNA preparation" and "m6A-seq"
(lines 957-980) and "Calculation of coverage" (lines 1031-1040).
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import Construct, Row, Scene, Segment
from endprep import EndPreparedDuplex, dA_tailed_scene
import seqprimers as sp
from terminal_rna import immunoprecipitation_rows
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)
from protocol_model import molecule,role

TITLE="m6A-seq / MeRIP-seq — antibody enrichment of methylated RNA"
NOTES="01_m6a-seq.html"
SOURCE='Defining source: <a href="https://doi.org/10.1038/nature11112">Dominissini et al., <i>Nature</i> (2012)</a>.'
SUMMARY="Poly(A)-selected RNA is chemically fragmented to about 100 nt, immunoprecipitated with an anti-m6A antibody, competitively eluted with free N6-methyladenosine, and converted with an Illumina mRNA sequencing kit into a library alongside the matched input fragments."
CAVEAT=("The GenElute selection view shows a short A/T pairing window. Total tract "
        "lengths remain open. The Illumina mRNA sequencing kit member, complete adapters "
        "and primer orders are unassigned. Kit stages are inferred from the authors’ 2013 "
        "companion and Illumina’s historical Rev. D guide.")
# do not assign canonical TruSeq arms or sample-index reads to this library.
FINAL_LIBRARY=Construct([role("Illumina mRNA-seq kit adapter end"),
                         role("IP or input RNA-fragment-derived cDNA"),
                         role("opposite kit adapter end")],name="source-limited m6A-seq library")
SEQ_PRIMERS=()
FINAL_CAPTION="The IP and matched input use the same unreconstructed kit chemistry; enrichment is biological selection, not a retained molecular barcode."
SEQUENCING_ENDING=("Illumina Genome Analyzer GAIIx, 10 pM template per sample for cluster generation, genomic sequencing kit V2 "
                   "(Methods “m6A-seq”). The coverage analysis treats each read as a sequenced 36-nucleotide stretch "
                   "extended in silico to 100 nt in the 5′→3′ direction (Methods “Calculation of coverage”).")
SEQUENCING_UNAVAILABLE="The historical Illumina mRNA sequencing kit adapters and sequencing-primer sites have not been reconstructed."
READ_SPECS=(sp.read_spec("Read 1",36,
    "Methods: 36-nucleotide sequenced stretch of the IP or input RNA-fragment cDNA; a second read is not described "
    "and strand/orientation relative to the RNA is not stated.","include"),)

def sections(): return [
 ("Select polyadenylated RNA and fragment it",[Row(chunks=[("poly(A)+ RNA → ZnCl2, 94 °C 5 min → ~100-nt RNA fragments",None,False)])],"Fragmentation limits immunoprecipitation enrichment to a local interval around a modified residue."),
 ("Immunoprecipitate m6A-containing fragments",immunoprecipitation_rows("m6A"),"Anti-m6A antibody retains methylated fragments while an aliquot is kept as input."),
 ("Competitively elute with free m6A",[Row(chunks=[("antibody-bound RNA + free N6-methyladenosine → released enriched RNA", "w1",False)])],"Methods: bound RNA is eluted with free N6-methyladenosine in IPP buffer."),
 ("Convert IP and input RNA into libraries",[Row(chunks=[("RNA fragment → Illumina mRNA sequencing kit → library",None,False)])],"IP enrichment is quantified relative to the matched input library."),
]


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
    "Dominissini et al., Nature Protocols 2013, steps 26–27 and Reagents; "
    "Illumina 1004898 Rev. D, First and Second Strand cDNA, End Repair and "
    "Adenylate 3′ Ends. Conditional reconstruction of the kit family."
)


def prepare_kit_cdna(graph, prefix, template):
    """Trace the period kit’s cDNA chemistry, with the original kit revision open."""
    fragment = Segment("Transcript-derived sequence", "X" * 24, placeholder=True)
    cds = Construct([fragment])
    hybrid = Scene()
    hybrid.strand("rna", [fragment], label="RNA fragment in a selected hybrid")
    copied = Segment("First cDNA strand", "x" * 24, placeholder=True)
    hybrid.anneal("first cDNA strand", [copied], to="rna",
                  pair=(copied.name, fragment.name), label="First-strand cDNA")
    duplex = Scene.duplex(list(cds), label="Double-stranded cDNA, regional view")
    tailed = dA_tailed_scene(EndPreparedDuplex(cds, True, "A"),
                            label="Blunted and dA-tailed cDNA in the reference kit")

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
         Scene.duplex(list(cds), label="Blunt phosphorylated cDNA in the reference kit")),
        ("da_tail", "Add one 3′ dA to each end of the cDNA duplex",
         StepKind.TAILING, ((tail, InputRole.CATALYST), (datp, InputRole.STRUCTURAL)), tailed),
    ):
        step_id = prefix + "_" + step
        product = graph.product(step_id + "_product", caption, MaterialKind.MOLECULAR,
                                state=state, inferred=True, source=KIT_CDNA_SOURCE)
        graph.react(step_id, "INFERRED — " + caption, kind,
                    ((template, InputRole.TEMPLATE), *reagents), (product,), source=KIT_CDNA_SOURCE)
        graph.declare_reviewed_scope((step_id,), KIT_CDNA_SOURCE)
        template = product
    return template


def protocol_graph():
 graph=ProtocolGraph(TITLE,authority=SOURCE)
 rna=graph.input("rna","DNase-treated total RNA (PerfectPure kits, 5 Prime)",MaterialKind.BIOLOGICAL,state=molecule("cellular RNA",(role("polyadenylated transcripts"),role("other RNA"))),primary=True)
 poly_dt=graph.input("poly_dt","GenElute oligo(dT) polystyrene beads (Sigma-Aldrich)",
                     MaterialKind.SELECTION)
 selected_bound=graph.product("bound_polya","GenElute bead-bound polyadenylated RNA",
                              MaterialKind.MOLECULAR,state=gen_elute_pairing())
 depleted=graph.product("non_poly_a","Unretained RNA and wash fractions",MaterialKind.WASTE)
 graph.react("select_polya","Bind poly(A) RNA to bead oligo(dT) and wash",StepKind.SELECTION,
             ((rna,InputRole.TEMPLATE),(poly_dt,InputRole.SELECTION)),(selected_bound,depleted))
 graph.discard(depleted,"Removed in the GenElute supernatant and filter washes")
 elution=graph.input("poly_a_elution_buffer","GenElute elution solution",MaterialKind.CONDITION)
 selected=graph.product("poly_a_rna","Released polyadenylated RNA",
                        MaterialKind.MOLECULAR,state=molecule("poly(A)+ RNA",(role("polyadenylated transcripts"),)))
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
 bound_state = molecule("antibody-bound RNA", (role("m6A-containing RNA fragment"),))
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
                        MaterialKind.MOLECULAR, state=bound.state)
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
  kit=graph.input(prefix+"_library_kit",prefix+" mRNA sequencing kit reagents (Illumina; catalogue number not given)",MaterialKind.CONDITION)
  library=graph.product(prefix+"_library",prefix+" m6A-seq library",MaterialKind.LIBRARY,state=FINAL_LIBRARY,inferred=True,source=SOURCE+" (role-only endpoint; historical kit geometry unresolved)")
  graph.react(prefix+"_library_kit_processing","Finish the "+prefix+" library with the Illumina mRNA sequencing kit",StepKind.MAGIC,
              ((prepared_cdna,InputRole.TEMPLATE),(kit,InputRole.CONDITION)),(library,),
              reason="The historical candidate describes adapter ligation, size selection and PCR. The actual study adapter and primer assignments and their geometry are unresolved.")
  graph.sequence(library,SequencingPlan(limitation=SEQUENCING_ENDING))
  reviewed.extend((kit.id,prefix+"_library_kit_processing",library.id))
 graph.declare_reviewed_scope(reviewed,SOURCE)
 return graph.require_publishable()
