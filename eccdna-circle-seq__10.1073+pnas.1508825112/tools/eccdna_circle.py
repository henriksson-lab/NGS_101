from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import Construct,Scene,Segment,circle_rows,feature,complement_segments
from restriction import Digest, RestrictionEnzyme
from protocol_graph import DetailView,Disposition,Terminal,InputRole,MaterialKind,ProtocolGraph,SequencingPlan,SourceClaim,SourceDiscrepancy,StepKind
from protocol_model import Drawing,molecule,role
import seqprimers as sp

TITLE="eccDNA Circle-Seq — enrichment of native DNA circles"
NOTES="01_eccdna-circle-seq.html"
SOURCE='Defining source: <a href="https://doi.org/10.1073/pnas.1508825112">Møller et al., <i>PNAS</i> (2015)</a>.'
NOTI_REFERENCE = '<a href="https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0012478_FastDigest_NotI_50uL_UG.pdf">FastDigest NotI product information</a>'
NOTI = RestrictionEnzyme("NotI", "GCGGCCGC", 2, 6)
NOTI_EXAMPLE = Digest(NOTI, "X" * 12, "X" * 12)
SUMMARY = ("The study reports single-end 141-base reads and separately identifies "
           "215-base reads for S2, Z4 and R1. The six-base library barcode is a "
           "physical component; its read role and cycles remain open. The opening "
           "circles pre-exist in the input. The first column enrichment is shown in "
           "the full preparation, and the open view traces the subsequent linear-DNA depletion.")
CAVEAT="The protocol enriches pre-existing eccDNA; it does not circularize genomic DNA during library preparation, and the drawn circle is one strand of a representative native double-stranded circle. Spiked pBR322, pUC19 and pUG72 circles travel with the eccDNA as internal detection standards. The NotI view shows a representative susceptible chromosomal site. Qiagen specifies a protected random-hexamer primer class for REPLI-g; individual priming sites and reagent revision remain open. Møller et al. state only that the Apollo 324 system added adapters and 6-base barcode index labels; adapter bases, joining chemistry, index placement and library PCR remain unassigned in this bounded source scope, so Apollo324 finishing remains an explicit boundary. "
# Native circles pre-exist: no arbitrary DNA sequence or ssDNA closure is supplied.
CIRCLE = Drawing(tuple(circle_rows(Construct([role("native eccDNA unit; sequence unassigned")]), "native circle strand (representative)")))
RCA = molecule("phi29-amplified circular templates", (role("circle-derived repeated DNA; sequence, priming sites and branch/repeat geometry unassigned"),))
FINAL_LIBRARY = Construct([role("Apollo324 library molecule; insert/adapter/index order and end geometry unassigned")], name="eccDNA Circle-Seq Apollo324 endpoint; molecular index position unassigned")
SEQ_PRIMERS = ()
FINAL_CAPTION = "Apollo324 adds adapters and six-base barcode oligos; their molecular placement, joining geometry and library PCR status are unassigned. No generic TruSeq or dA junction is inserted."
SEQUENCING_INTRO = "Source141-nt single-end HiSeq2000 reads are reported; Mapping of Reads also identifies215-nt S2/Z4/R1 reads. Barcode demultiplexing does not establish an acquired index-cycle recipe."
SEQUENCING_ENDING = SEQUENCING_INTRO
SEQUENCING_UNAVAILABLE = "Physical sequencing-primer sequences/sites, index placement and index acquisition cycles remain unassigned."
READ_SPECS = (sp.read_spec("Read 1", "141;215 in S2/Z4/R1", "phi29-amplified circle-derived DNA; source alternative samples", "include"),)


def populations(label, *names):
 scene=Scene()
 for i,name in enumerate(names):
  key="population_"+str(i)
  scene.strand(key,[role(name)],label=label+": "+name)
 return scene



def noti_substrate():
    scene = populations("circle-enriched DNA", "native eccDNA circles",
                        "independent spiked plasmid circles", "other residual linear DNA")
    top = [Segment("left chromosomal flank", NOTI_EXAMPLE.left_flank, placeholder=True),
           Segment("NotI recognition site", NOTI.site),
           Segment("right chromosomal flank", NOTI_EXAMPLE.right_flank, placeholder=True)]
    scene.strand("noti_top", top, label="representative susceptible chromosomal duplex")
    scene.anneal("noti_bottom", complement_segments(top), to="noti_top",
                 pair=("NotI recognition site'", "NotI recognition site"),
                 label="representative susceptible chromosomal duplex")
    return scene


def noti_products():
    scene = populations("NotI-treated mixture", "surviving native eccDNA circles",
                        "surviving spiked plasmid circles", "other free-ended DNA substrates")
    left_body = [Segment("left chromosomal flank", NOTI_EXAMPLE.left_flank, placeholder=True),
                 Segment("left paired site", NOTI.site[:NOTI.top_cut])]
    right_body = [Segment("right paired site", NOTI.site[NOTI.bottom_cut:]),
                  Segment("right chromosomal flank", NOTI_EXAMPLE.right_flank, placeholder=True)]
    overhang = Segment("5′ GGCC overhang", NOTI.overhang)
    scene.strand("left_top", left_body, label="representative NotI left fragment")
    scene.anneal("left_bottom", [overhang, *complement_segments(left_body)], to="left_top",
                 pair=("left paired site'", "left paired site"), label="representative NotI left fragment")
    scene.overhang("left_bottom", overhang.name, polarity="5-prime", owner="substrate",
                   text="new 5′ cohesive end")
    scene.strand("right_top", [overhang, *right_body], label="representative NotI right fragment")
    scene.anneal("right_bottom", complement_segments(right_body), to="right_top",
                 pair=("right paired site'", "right paired site"), label="representative NotI right fragment")
    scene.overhang("right_top", overhang.name, polarity="5-prime", owner="substrate",
                   text="new 5′ cohesive end")
    return scene


def surviving_circle_populations():
 return Drawing(tuple(CIRCLE.rows() + circle_rows(Construct([role("independent spike-in plasmid circle; sequence unassigned")]), "native spike circle strand (representative)")))


def apollo_reagent_inventory():
 scene=Scene()
 scene.strand("adapters",[role("Apollo324 adapter reagents; molecular sequences unassigned")],label="adapter inventory; no end geometry assigned")
 scene.strand("barcodes",[Segment("source six-base barcode oligos", "N"*6, "cbc", placeholder=True,
              feature=feature("sample_index", "sample_index", "unknown"))],label="source-named six-base barcode inventory; placement unassigned")
 return scene


def protocol_graph():
 graph=ProtocolGraph(TITLE,authority=SOURCE)
 dna=graph.input("cellular_dna","cellular DNA containing native eccDNA circles and linear chromosomes",MaterialKind.BIOLOGICAL,state=populations("cellular DNA","native eccDNA circles","linear chromosomes"),primary=True)
 purification=graph.input("circle_purification","Glass-bead disruption (0.5 mm, 10 min vortex) in L1 solution, then Plasmid Mini AX alkaline treatment, protein precipitation and ion-exchange column (A&A Biotechnology); eluted DNA precipitated into TE",MaterialKind.CONDITION)
 spikes=graph.input("plasmid_spike_ins","pBR322, pUC19 and pUG72 plasmid spike-ins at 1:1, 1:50 and 1:2,500 per cell (assuming 8 × 10^9 genomes), added to the lysate before the column",MaterialKind.MOLECULAR,source=SOURCE+" (Methods, Purification and enrichment of eccDNA; Fig. S5)")
 fraction=graph.product("circle_enriched_fraction","circle-enriched cellular DNA fraction with spiked plasmid circles (6–16 µg)",MaterialKind.MOLECULAR,state=noti_substrate())
 graph.react("purify_circles","Lyse 10^10 cells, spike plasmids and purify the circular-DNA-enriched fraction",StepKind.EXTRACTION,((dna,InputRole.TEMPLATE),(spikes,InputRole.SPIKE_IN),(purification,InputRole.CONDITION)),(fraction,))
 noti=graph.input("noti","FastDigest NotI restriction endonuclease",MaterialKind.CATALYST,source=NOTI_REFERENCE)
 cut=graph.product("noti_treated","NotI-treated circle-enriched DNA",MaterialKind.MOLECULAR,state=noti_products())
 graph.react("cut_linear","Cut linear chromosomes with NotI (37 °C, 17 h; 80 °C 5 min)",StepKind.DIGESTION,((fraction,InputRole.TEMPLATE),(noti,InputRole.CATALYST)),(cut,))
 exonuclease=graph.input("plasmid_safe_dnase","Plasmid-Safe ATP-dependent DNase",MaterialKind.CATALYST)
 remnant_rows = populations("Co-carried material", "Possible free-ended DNA and digestion products").rows()
 treated_state = Drawing(tuple([*surviving_circle_populations().rows(), *remnant_rows]))
 circles=graph.product("native_circles","Exonuclease-treated mixture with surviving native and spike circles",
                       MaterialKind.MOLECULAR,state=treated_state)
 graph.react("digest_linear","Digest free-ended DNA with Plasmid-Safe DNase, replenishing ATP and enzyme",
             StepKind.DIGESTION,((cut,InputRole.TEMPLATE),(exonuclease,InputRole.CATALYST)),(circles,))
 heat = graph.input("dnase_heat","70 °C DNase inactivation, 30 min",MaterialKind.CONDITION)
 cooled = graph.product("heated_circle_stock","Heat-treated circle-enriched mixture",
                        MaterialKind.MOLECULAR,state=circles.state)
 graph.react("inactivate_dnase","Heat-inactivate DNase before taking the RCA aliquot",
             StepKind.THERMAL_TREATMENT,((circles,InputRole.TEMPLATE),(heat,InputRole.CONDITION)),
             (cooled,),changes_molecule=False)
 used=graph.product("rca_aliquot","1% (5µl) exonuclease-treated sample for REPLI-g",MaterialKind.MOLECULAR,state=circles.state)
 remainder=graph.product("unused_sample","remaining99% exonuclease-treated sample",MaterialKind.MOLECULAR,state=circles.state)
 graph.react("take_rca_aliquot","Take the aliquot for phi29 amplification",StepKind.SPLIT,
             ((cooled,InputRole.TEMPLATE),),(used,remainder),changes_molecule=False)
 graph.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,"The source uses1% for amplification; subsequent disposition of the remaining sample is unassigned."))
 primers=graph.input("repli_primers","REPLI-g Mini random-hexamer priming class; binding sites and reagent revision unassigned",MaterialKind.OLIGO)
 phi29=graph.input("phi29","phi29 strand-displacing polymerase",MaterialKind.CATALYST)
 amplified=graph.product("rca_product","rolling-circle-amplified eccDNA concatemers",MaterialKind.MOLECULAR,state=RCA)
 graph.react("rolling_circle","Amplify 1% of surviving circles with phi29 (REPLI-g Mini, 30 °C, 16 h)",StepKind.EXTENSION,((used,InputRole.TEMPLATE),(primers,InputRole.STRUCTURAL),(phi29,InputRole.CATALYST)),(amplified,))
 sonication=graph.input("sonication","Covaris LE220 sonication to ~300 nt",MaterialKind.CONDITION)
 fragments=graph.product("fragments","sonicated phi29 concatemer fragments",MaterialKind.MOLECULAR,state=molecule("sonicated phi29 DNA",(role("circle-derived sonication fragment; exact boundaries unassigned"),)))
 graph.react("fragment","Sonicate the rolling-circle products",StepKind.FRAGMENTATION,((amplified,InputRole.TEMPLATE),(sonication,InputRole.CONDITION)),(fragments,))
 library_source = SOURCE + " (Methods, Sequencing)"
 apollo_input = graph.product("apollo_input_dna", "Concentration-adjusted DNA loaded onto Apollo 324",
                              MaterialKind.MOLECULAR,state=fragments.state)
 remainder = graph.product("apollo_source_remainder", "Any sonicated DNA outside the selected input",
                           MaterialKind.MOLECULAR,state=fragments.state)
 adjusted = graph.product("apollo_adjusted", "Sonicated DNA adjusted to 20 ng/µL",
                          MaterialKind.MOLECULAR, state=fragments.state)
 concentration = graph.input("apollo_concentration", "Adjust sonicated DNA to 20 ng/µL; diluent unassigned",
                             MaterialKind.CONDITION)
 graph.react("adjust_apollo_concentration", "Adjust the concentration of the bulk sonicated fragments",
             StepKind.GENERIC, ((fragments,InputRole.TEMPLATE),(concentration,InputRole.CONDITION)),
             (adjusted,), changes_molecule=False, source=library_source)
 graph.react("allocate_apollo_input", "Load 300 ng of adjusted DNA onto Apollo 324",
             StepKind.SPLIT,((adjusted,InputRole.TEMPLATE),),(apollo_input,remainder),
             changes_molecule=False,source=library_source)
 graph.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,
                              "The source does not assign a downstream fate to additional sonicated DNA."))
 graph.declare_reviewed_scope(("adjust_apollo_concentration", "apollo_concentration", "allocate_apollo_input", apollo_input.id),library_source)
 apollo=graph.input("apollo_reagents","Apollo 324 (IntegenX) adapters and 6-base barcode index oligos",MaterialKind.ADAPTER,state=apollo_reagent_inventory(),source=SOURCE+" (Methods, Sequencing: named adapter and six-base barcode inventory; placement unassigned)")
 library_view = Scene()
 loaded_fragment, = apollo_input.state.strands.values()
 library_view.strand("retained insert", loaded_fragment.segs,
                     label="Retained interval of the loaded sonicated DNA")
 for name, stock_strand in apollo.state.strands.items():
  library_view.strand(name, stock_strand.segs,
                      label="Reported addition role; placement remains open")
 library=graph.product("sequencing_library",FINAL_LIBRARY.name,MaterialKind.LIBRARY,
                       state=library_view,inferred=True,source=SOURCE+" (Apollo324 endpoint geometry unassigned)")
 graph.react("apollo_library","Apollo 324 adds adapters and barcode index labels to 300 ng fragmented DNA",
             StepKind.MAGIC, ((apollo_input,InputRole.TEMPLATE),(apollo,InputRole.STRUCTURAL)), (library,),
             reason="The Methods report the loaded fragment and addition of adapters and six-base "
                    "barcode labels. They do not identify the robot program, native end chemistry, "
                    "timing of index incorporation or off-instrument amplification.")
 graph.annotate(DetailView(
     "apollo_library", "Conditional historical Apollo 324 PrepX DNA program",
     "IntegenX Apollo 324 PrepX ILM Guide 500002 Rev B, Chapter 1. This separately documented "
     "program performs end repair, intermediate bead cleanup, dA tailing, a second bead cleanup, "
     "adapter ligation and then double-bead cleanup and size selection. Its output is ready for "
     "downstream amplification. Møller et al. identify the instrument without identifying this program.",
     state=apollo_input.state,
 ))
 graph.annotate(SourceDiscrepancy("sequencing_library","Sequencing depth: 100 Mb versus 40–100 million reads",(SourceClaim("Methods, Sequencing","The 12 samples were sequenced up to 100 Mb as single ends (HiSeq 2000)"),SourceClaim("Results, Circle-Seq method","40–100 million 141-nt single-end reads per population; saturation near 30–45 million reads")),"The model records single-end Read 1 acquisition only and no depth value.","100 Mb of 141-nt reads would be about 0.7 million reads, two orders of magnitude below the read counts in Results and Fig. 2; the Methods unit may mean 100 million reads.","Which figure is a typographical slip is not stated by the authors; depth does not change the molecular construct."))
 graph.sequence(library,SequencingPlan(library=FINAL_LIBRARY,acquired_roles=("Read 1",),limitation=SEQUENCING_INTRO+" "+SEQUENCING_UNAVAILABLE))
 graph.declare_reviewed_scope(("cellular_dna","circle_purification","plasmid_spike_ins","purify_circles","noti","cut_linear","plasmid_safe_dnase","digest_linear","take_rca_aliquot","rca_aliquot","unused_sample","repli_primers","phi29","rolling_circle","sonication","fragment","apollo_reagents","apollo_library","sequencing_library"),SOURCE)
 graph.declare_reviewed_scope((heat.id,"inactivate_dnase"),SOURCE+" (Methods, Digestion of remaining linear DNA)")
 return graph.require_publishable()
