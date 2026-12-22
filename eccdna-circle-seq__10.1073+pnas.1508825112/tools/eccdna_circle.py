from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import Construct,Scene,Segment,circle_rows,feature,complement_segments,revcomp
import illumina as il
from restriction import Digest, RestrictionEnzyme
from protocol_graph import DepositedReadLayout,DetailView,Disposition,Terminal,InputRole,MaterialKind,ProtocolGraph,SequencingPlan,SourceClaim,SourceDiscrepancy,StepKind
from protocol_model import Drawing,molecule,role
from protocol_views import SourceRead
import seqprimers as sp

TITLE="eccDNA Circle-Seq — enrichment of native DNA circles"
NOTES="01_eccdna-circle-seq.html"
SOURCE='Defining source: <a href="https://doi.org/10.1073/pnas.1508825112">Møller et al., <i>PNAS</i> (2015)</a>.'
NOTI_REFERENCE = '<a href="https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0012478_FastDigest_NotI_50uL_UG.pdf">FastDigest NotI product information</a>'
NOTI = RestrictionEnzyme("NotI", "GCGGCCGC", 2, 6)
NOTI_EXAMPLE = Digest(NOTI, "X" * 12, "X" * 12)
APOLLO_REFERENCE = (
    "IntegenX Apollo 324 PrepX ILM Guide P037482 Rev. A, January 2013, "
    "Workflow, Reagent Kit, Using Indexing Adapters and PCR Enrichment Recommendations"
)
# The circle is a pre-existing substrate, represented by one strand.
CIRCLE = Drawing(tuple(circle_rows(Construct([role("native eccDNA unit; sequence unassigned")]), "native circle strand (representative)")))
RCA = molecule("phi29-amplified circular templates", (role("circle-derived repeated DNA; sequence, priming sites and branch/repeat geometry unassigned"),))
FRAGMENT = role("Circle-derived insert with sonication-defined boundaries")
OBSERVED_INDEX = "ACTGAT"
RUN_ACCESSION = "ERR525438"
EXPERIMENT_ACCESSION = "ERX490673"
RUN_XML_URL = "https://www.ebi.ac.uk/ena/browser/api/xml/" + RUN_ACCESSION
EXPERIMENT_XML_URL = "https://www.ebi.ac.uk/ena/browser/api/xml/" + EXPERIMENT_ACCESSION
NCBI_EXPERIMENT_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=1500470&rettype=full&retmode=xml"
)
ARCHIVE_LIBRARY = "Z4#03"
ARCHIVE_FILE = "Galaxy3-[Z4_Lane2].fastqsanger.gz"
ARCHIVE_BASES_PER_SPOT = 225
OBSERVED_SOURCE = f"ENA {ARCHIVE_LIBRARY}, {EXPERIMENT_ACCESSION}/{RUN_ACCESSION}; HiSeq 2000 Read 1 read-through"
P5_ARM_BASIS = (
    "IntegenX Apollo 324 PrepX ILM Guide P037482 Rev. A (TruSeq or customer-supplied Illumina adapters); "
    "Illumina document 1000000002694 v22, TruSeq universal adapter; observed Z4 TruSeq Read 2-side read-through")
FINAL_LIBRARY = Construct([
    Segment("INFERRED P5/Read 1 universal arm", il.TRUSEQ_P5_FULL, "r1", inferred=True,
            note="Shared by the TruSeq universal adapter and Illumina-compatible PCR-indexing designs"),
    FRAGMENT,
    Segment("Observed TruSeq-compatible inner Read 2-side arm", revcomp(il.TRUSEQ_READ2), "r2",
            inferred=True),
    Segment("Six-base Z4 sample index", OBSERVED_INDEX, "cbc", inferred=True,
            feature=feature("sample_index", "sample_index", "fixed")),
    Segment("Observed P7-side terminal sequence", il.P7_RC, "p7", inferred=True),
], name="Z4 indexed yeast Circle-Seq library with a verified P7-side interval")
FINAL_CAPTION = ("Archived Z4 read-through establishes the six-base sample index and its adjacent P7-side "
                 "interval. INFERRED — the P5/Read 1 universal arm at the opposite end.")
SEQ_PRIMERS = (sp.TRUSEQ["R1"],)
SEQUENCING_UNAVAILABLE = (
    "The observed Z4 P7-side interval carries ACTGAT directly into the complete P7 complement. "
    "The study reports barcode filtering. The Read 1 site is computed on the inferred universal "
    "arm. The paper does not report how the index was acquired or print the Read 1-side adapter. "
    "The read lengths do not assign instrument cycles."
)
READ_SPEC = SourceRead(
    "Read 1", "Unassigned",
    "Single-end HiSeq 2000 reads cover sonicated circle-derived DNA. Short inserts in the deposited Z4 "
    "reads can be followed by the opposite adapter and sample index.", "include",
)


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
                        "surviving spiked plasmid circles",
                        "other free-ended DNA, including any susceptible circles opened by NotI")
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


def sonicated_fragment():
    return Scene.duplex(
        [FRAGMENT], label="Linear sonicated fragment", unpaired=(FRAGMENT.name + "'",),
    )


def apollo_reagent_inventory():
 scene=Scene()
 scene.strand("adapters",[role("Apollo 324 adapter reagents; sequences and ends not printed in the paper")],label="adapter inventory (not printed)")
 scene.strand("barcodes",[Segment("source six-base barcode oligos", "N"*6, "cbc", placeholder=True,
              feature=feature("sample_index", "sample_index", "unknown"))],label="six-base barcode oligos; bases per sample not printed")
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
 graph.react("cut_linear","NotI generates free DNA ends for exonuclease digestion (37 °C, 17 h)",StepKind.DIGESTION,((fraction,InputRole.TEMPLATE),(noti,InputRole.CATALYST)),(cut,))
 noti_heat = graph.input("noti_heat", "Post-NotI heat treatment (80 °C, 5 min)", MaterialKind.CONDITION)
 heated_cut = graph.product("heated_noti_digest", "Heat-treated NotI digest for exonuclease digestion",
                            MaterialKind.MOLECULAR, state=cut.state)
 digest_source = SOURCE + " (Methods, Digestion of remaining linear DNA)"
 graph.react("heat_treat_noti_digest", "Heat-treat the NotI digest before exonuclease digestion",
             StepKind.THERMAL_TREATMENT, ((cut, InputRole.TEMPLATE), (noti_heat, InputRole.CONDITION)),
             (heated_cut,), changes_molecule=False, source=digest_source)
 exonuclease=graph.input("plasmid_safe_dnase","Plasmid-Safe ATP-dependent DNase",MaterialKind.CATALYST)
 remnant_rows = populations("Co-carried material", "Possible free-ended DNA and digestion products").rows()
 treated_state = Drawing(tuple([*surviving_circle_populations().rows(), *remnant_rows]))
 circles=graph.product("native_circles","Exonuclease-treated mixture with surviving native and spike circles",
                       MaterialKind.MOLECULAR,state=treated_state)
 graph.react("digest_linear","Digest free-ended DNA with Plasmid-Safe DNase, replenishing ATP and enzyme",
             StepKind.DIGESTION,((heated_cut,InputRole.TEMPLATE),(exonuclease,InputRole.CATALYST)),(circles,))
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
 fragments=graph.product("fragments","sonicated phi29 concatemer fragments",MaterialKind.MOLECULAR,state=sonicated_fragment())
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
 library_view = Scene.duplex(
     list(FINAL_LIBRARY), label="Z4 library with the archive-supported distal read-through interval",
     unpaired=tuple(part.name + "'" for part in FINAL_LIBRARY if part.is_role_token()),
 )
 library=graph.product("sequencing_library",FINAL_LIBRARY.name,MaterialKind.LIBRARY,
                       state=library_view,inferred=True,source=OBSERVED_SOURCE)
 graph.react("apollo_library","Apollo 324 adds adapters and barcode index labels to 300 ng fragmented DNA",
             StepKind.MAGIC, ((apollo_input,InputRole.TEMPLATE),(apollo,InputRole.STRUCTURAL)), (library,),
             source=OBSERVED_SOURCE,
     reason="The Methods report the addition of adapters and six-base barcode labels. The Z4 "
            "reads identify the distal sequence produced by this preparation. The P5/Read 1 "
            "universal arm is inferred: the Apollo PrepX ILM program supports TruSeq or "
            "customer-supplied Illumina adapters, and every such design that pairs with the "
            "observed TruSeq Read 2-side arm carries it. The observed ACTGAT sits directly "
            "against P7, without the two spacer bases of the TruSeq LT member with that index, "
            "so a full indexed adapter and a PCR-added index both remain possible. The robot "
            "program, native join chemistry and use of downstream PCR remain open.")
 graph.annotate(DetailView(
     "apollo_library", "Conditional historical Apollo 324 PrepX DNA program",
     APOLLO_REFERENCE + ". The program's 15 µL input at 20 ng/µL matches the study's "
     "300 ng load. The guide places end repair and dA tailing before adapter ligation, "
     "with cleanups and size selection. It supports both indexed TruSeq v1/v2/LT adapters "
     "and customer-supplied adapters. Its output can undergo off-instrument enrichment with "
     "adapter-matched primers. The guide lists catalog 400044 on p. 1 and 400040 on p. 3. "
     "The paper leaves the adapter choice, program revision and use of downstream PCR open.",
     state=apollo_input.state,
 ))
 graph.annotate(SourceDiscrepancy("sequencing_library","Sequencing depth: 100 Mb versus 40–100 million reads",(SourceClaim("Methods, Sequencing","The 12 samples were sequenced up to 100 Mb as single ends (HiSeq 2000)"),SourceClaim("Results, Circle-Seq method","40–100 million 141-nt single-end reads per population; saturation near 30–45 million reads")),"The model records single-end Read 1 acquisition only and no depth value.","100 Mb of 141-nt reads would be about 0.7 million reads, two orders of magnitude below the read counts in Results and Fig. 2; the Methods unit may mean 100 million reads.","Which figure is a typographical slip is not stated by the authors; depth does not change the molecular construct."))
 platform = graph.input("hiseq_2000", "Illumina HiSeq 2000", MaterialKind.CONDITION,
                        source=OBSERVED_SOURCE)
 loaded = graph.product("submitted_library", "Z4 library at single-end acquisition",
                        MaterialKind.LIBRARY, state=library.state, inferred=True,
                        source=OBSERVED_SOURCE)
 graph.react("submit_library", "Carry the Z4 library to HiSeq 2000", StepKind.GENERIC,
             ((library, InputRole.TEMPLATE), (platform, InputRole.CONDITION)), (loaded,),
             changes_molecule=False, source=OBSERVED_SOURCE,
             reason="The archive identifies the retained library and sequencer. The exact stock, "
                    "intervening amplification, handling and loading chemistry remain open.")
 graph.declare_reviewed_scope((platform.id, "submit_library", loaded.id), OBSERVED_SOURCE)
 graph.sequence(loaded, SequencingPlan(
     library=FINAL_LIBRARY, primers=SEQ_PRIMERS, acquired_roles=("Read 1",),
     deposited_reads=(DepositedReadLayout(RUN_ACCESSION, (("Read 1", ARCHIVE_BASES_PER_SPOT),),
                                          NCBI_EXPERIMENT_URL),),
     limitation=SEQUENCING_UNAVAILABLE,
 ))
 graph.declare_reviewed_scope(("cellular_dna","circle_purification","plasmid_spike_ins","purify_circles","noti","cut_linear","plasmid_safe_dnase","digest_linear","take_rca_aliquot","rca_aliquot","unused_sample","repli_primers","phi29","rolling_circle","sonication","fragment","apollo_reagents","apollo_library","sequencing_library"),SOURCE)
 graph.declare_reviewed_scope((noti_heat.id, "heat_treat_noti_digest", heated_cut.id, heat.id, "inactivate_dnase"),
                              digest_source)
 return graph.require_publishable()
