"""Protocol-owned, source-scoped molecular graph; unresolved coordinates stay explicit."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from chemdraw import Construct, Row, Scene, Segment, complement_segments, MolecularState, Workflow, panel, revcomp, workflow_panel
from seqprimers import read_spec, read_spec_table
from circular import CircularizationGeometry
from pcr import PCRGeometry
from page import head
from protocol_graph import Disposition, InputRole as R, MaterialKind as K, ProtocolGraph, StepKind as S, SequencingPlan, Terminal
from protocol_model import Drawing, closed_circle, role
from protocol_views import WorkflowSection, PlanLimitationSection, assemble_page


def duplex(label, *names):
    # Role tokens identify molecular regions, not bases or measurable lengths.
    parts = tuple(role(name, inferred=True) for name in names)
    bottom = complement_segments(parts)
    sc = Scene()
    sc.strand("top", parts, label=label)
    sc.anneal("bottom", bottom, to="top", pair=(bottom[-1].name, parts[0].name),
        unpaired=tuple(seg.name for seg in bottom))
    return sc


PAGE_FILE = "tla.html"
TITLE = "TLA — targeted locus amplification"
SOURCE = "de Vree et al., Nat Biotechnol32:1019–1025 (2014), doi10.1038/nbt.2959. Published main Online Methods: TLA sample preparation and Bioinformatics; Supplementary Fig1 and generic tissue-culture Supplementary Protocol through TLA PCR. Generic locus only, not a target-specific demonstration."
MAIN = "DeLaat_Key_2014_DeVree_Targeted-sequencing-by-proximity-ligation-for-comprehensive-variant-deletion-and-local-haplotyping.pdf.txt"
SUPPLEMENT = "nbt.2959_41587_2014_BFnbt2959_MOESM1_ESM.pdf.txt"


def restriction_hierarchy():
    primary, secondary = "CATG", "RCATGY"
    if secondary[1:-1] != primary:
        raise ValueError("declared secondary recognition core must retain the primary motif")
    return primary, secondary


def cohesive_ends(*, secondary=False):
    """Show the two products locally at one cut, with sample flanks unknown."""
    core, secondary_site = restriction_hierarchy()
    prefix, suffix = (secondary_site[0], secondary_site[-1]) if secondary else ("", "")
    left = Segment("upstream flank", "XXX" + prefix, placeholder=True)
    right = Segment("downstream flank", suffix + "XXX", placeholder=True)
    top_overhang = Segment("upstream 3′ extension", core)
    bottom_overhang = Segment("downstream 3′ extension", core)
    left_bottom = complement_segments((left,))
    right_bottom = complement_segments((right,))
    sc = Scene()
    sc.strand("upstream", (left, top_overhang), label="Upstream product")
    sc.anneal("upstream_bottom", left_bottom, to="upstream",
              pair=(left_bottom[0].name, left.name))
    sc.note("upstream_bottom", "Separate products from the same cut")
    sc.strand("downstream", (right,), label="Downstream product")
    sc.anneal("downstream_bottom", (*right_bottom, bottom_overhang), to="downstream",
              pair=(right_bottom[0].name, right.name))
    sc.overhang("upstream", top_overhang.name, polarity="3-prime", owner="substrate",
                text="3′ CATG extension")
    sc.overhang("downstream_bottom", bottom_overhang.name, polarity="3-prime",
                owner="substrate", text="3′ CATG extension")
    return sc


def ligated_junction():
    """Show the restored NlaIII junction class without assigning its genomic flanks."""
    parts = (Segment("anchor flank", "XXX", placeholder=True),
             Segment("restored NlaIII junction", restriction_hierarchy()[0]),
             Segment("captured flank", "XXX", placeholder=True))
    bottom = complement_segments(parts)
    sc = Scene()
    sc.strand("joined", parts, label="One sealed primary junction")
    sc.anneal("complement", bottom, to="joined", pair=(bottom[-1].name, parts[0].name))
    return sc


def secondary_circle():
    """Draw the NspI closure on one strand, with captured DNA represented by roles."""
    core, site = restriction_hierarchy()
    return closed_circle("INFERRED chimeric circle order; one reference strand", (
        Segment("NspI pyrimidine flank", site[-1], placeholder=True),
        role("anchor fragment context", inferred=True),
        role("captured fragments", inferred=True),
        Segment("NspI purine flank", site[0], placeholder=True),
        Segment("paired CATG extension", core),
    ), closure_label="sealed NspI junction; specific R and Y bases unassigned")


# Supplementary Table 2, patient-derived CCR row, PSD2 anchor.
PSD2_PRIMERS = ("CTTGGGCTTTGGGATGAT", "TTTCCCACAAGTCTGATTTC")


PCR_COUNT = 8
PCR_ALIQUOT_UL = 25
PCR_PRIMER_EXCEPTIONS = dict.fromkeys(
    (f"pcr{i}_reaction" for i in range(1, PCR_COUNT + 1)),
    "The Supplementary Protocol's generic TLA PCR uses one locus-specific primer set "
    "split across all eight aliquots. Supplementary Table 2 assigns orders to named "
    "experiments. The generic setup shown here does not select one of those experiments.",
)


def _qc(g, key, stock, amount):
    analytical = g.product(key + "_analytical", amount + " source diagnostic aliquot", K.QC, state=stock.state)
    continuing = g.product(key + "_continuing", "Stock after " + amount + " diagnostic allocation", K.MOLECULAR, state=stock.state)
    g.react(key, "Reserve " + amount + " for source diagnostic QC", S.SPLIT, [(stock, R.TEMPLATE)], [analytical, continuing])
    g.mark_terminal(Terminal(analytical.id, Disposition.QC, "Source diagnostic branch; assay reagents and optional failed-control retries are outside the production path."))
    return continuing


def protocol_graph():
    restriction_hierarchy()
    g=ProtocolGraph(TITLE,authority=SOURCE,representation="published_instance")
    cells=g.input("cells","cells; generic locus, no selected study target",K.BIOLOGICAL,
        state=Drawing((Row(chunks=[("Cells containing genomic DNA; no covalent joining between genomic regions is implied",None,False)]),)),primary=True)
    formaldehyde=g.input("formaldehyde","formaldehyde; molecular crosslinking reagent",K.MOLECULAR)
    fixation_conditions=g.input("fixation_conditions","Source fixation: 10minutes at room temperature",K.CONDITION)
    fixed=g.product("fixed","crosslinked genomic material",K.MOLECULAR,
        state=Drawing((Row(chunks=[("Physically proximal genomic DNA held by formaldehyde crosslinks; not a DNA ligation junction",None,False)]),)))
    g.react("crosslink","Crosslink physically proximal genomic regions",S.CROSS_LINKING,[(cells,R.TEMPLATE),(formaldehyde,R.STRUCTURAL),(fixation_conditions,R.CONDITION)],[fixed])
    glycine=g.input("glycine","glycine quench",K.CONDITION)
    quenched=g.product("quenched","quenched fixed cells",K.MOLECULAR,state=fixed.state)
    g.react("quench","Quench crosslinking",S.QUENCHING,[(fixed,R.TEMPLATE),(glycine,R.CONDITION)],[quenched])
    lysis=g.input("lysis_buffer","source detergent lysis buffer; SDS/Triton preparation",K.CONDITION)
    accessible=g.product("accessible","restriction-accessible crosslinked material",K.MOLECULAR,state=fixed.state)
    supernatant=g.product("lysis_supernatant","removed lysis/wash supernatant",K.WASTE)
    g.react("lyse","Lyse and expose chromatin to restriction digestion",S.SOLUBILIZATION,[(quenched,R.TEMPLATE),(lysis,R.CONDITION)],[accessible,supernatant])
    g.discard(supernatant,"Supplementary Protocol fixation/lysis steps9–11 retain the pellet and remove the supernatant. Exact DNA losses are not assigned.")
    accessible=_qc(g,"undigested_qc",accessible,"5µl")
    nla=g.input("nla","NlaIII; primary CATG recognition motif",K.CATALYST)
    fragments=g.product("fragments","crosslinked primary restriction fragments",K.MOLECULAR,
        state=cohesive_ends())
    g.react("digest_primary","Digest crosslinked DNA with NlaIII",S.DIGESTION,[(accessible,R.TEMPLATE),(nla,R.CATALYST)],[fragments])
    fragments=_qc(g,"digested_qc",fragments,"5µl")
    primary_stop_source = "de Vree et al., Supplementary Protocol, steps 20–21"
    primary_stop = g.input("primary_stop", "65 °C for 20 min, then 1 min on ice",
                           K.CONDITION, source=primary_stop_source)
    primary_stopped = g.product("primary_stopped", "NlaIII fragments after heat treatment and cooling",
                                K.MOLECULAR, state=fragments.state, source=primary_stop_source)
    g.react("stop_primary_digest", "Heat-inactivate NlaIII and cool before proximity ligation",
            S.THERMAL_TREATMENT, [(fragments,R.TEMPLATE),(primary_stop,R.CONDITION)],
            [primary_stopped], changes_molecule=False, source=primary_stop_source)
    g.declare_reviewed_scope((primary_stop.id, primary_stopped.id, "stop_primary_digest"),
                             primary_stop_source)
    ligase=g.input("ligase","Actual first Roche ligase addition: 20U, SI step24",K.CATALYST)
    contact_state=ligated_junction()
    contact=g.product("contact","proximity-ligated chimeric DNA",K.MOLECULAR,state=contact_state)
    g.react("proximity","INFERRED molecule order — ligate proximal primary fragments",S.PROXIMITY_LIGATION,
        [(primary_stopped,R.TEMPLATE),(ligase,R.CATALYST)],[contact])
    contact=_qc(g,"ligated_qc",contact,"10µl")
    protease=g.input("protease","Proteinase K and heat; reverse crosslinks",K.CATALYST)
    released=g.product("released","de-crosslinked chimeric DNA",K.MOLECULAR,state=contact_state)
    g.react("de_crosslink","Reverse crosslinks and remove protein",S.DEPROTEINIZATION,[(contact,R.TEMPLATE),(protease,R.CATALYST)],[released])
    rnase=g.input("rnase","RNase A",K.CATALYST)
    digested = g.product("rnase_treated", "Chimeric DNA and RNA digestion products",
                         K.MOLECULAR, state=contact_state)
    g.react("digest_rna", "Digest residual RNA with RNase A", S.DIGESTION,
            [(released, R.TEMPLATE), (rnase, R.CATALYST)], [digested])
    solvent = g.input("extraction_solvent", "Phenol-chloroform", K.CONDITION)
    aqueous = g.product("aqueous_dna", "Recovered DNA-containing aqueous fraction",
                        K.MOLECULAR, state=contact_state)
    extraction_waste = g.product("extraction_waste", "Excluded extraction fraction", K.WASTE)
    g.react("extract_dna", "Extract DNA and transfer the aqueous fraction", S.EXTRACTION,
            [(digested, R.TEMPLATE), (solvent, R.CONDITION)], [aqueous, extraction_waste],
            changes_molecule=False)
    g.discard(extraction_waste, "Excluded during aqueous phase transfer.")
    precipitation = g.input("precipitation_supplies", "DNA precipitation and ethanol wash supplies",
                            K.SELECTION)
    clean = g.product("clean", "Purified chimeric DNA", K.MOLECULAR, state=contact_state)
    precipitation_waste = g.product("precipitation_waste", "Excluded supernatant and wash", K.WASTE)
    g.react("purify", "Precipitate, wash and resuspend extracted DNA", S.CLEANUP,
            [(aqueous, R.TEMPLATE), (precipitation, R.SELECTION)], [clean, precipitation_waste],
            changes_molecule=False)
    g.discard(precipitation_waste, "Excluded during precipitation and washing.")
    nsp=g.input("nsp","NspI; secondary RCATGY recognition motif",K.CATALYST)
    trimmed=g.product("trimmed","secondary restriction-fragment classes",K.MOLECULAR,
        state=cohesive_ends(secondary=True))
    g.react("digest_secondary","INFERRED fragment arrangement — trim at NspI sites",S.DIGESTION,[(clean,R.TEMPLATE),(nsp,R.CATALYST)],[trimmed])
    trimmed=_qc(g,"secondary_digest_qc",trimmed,"5µl")
    secondary_stop_source = "de Vree et al., Supplementary Protocol, step 43"
    secondary_stop = g.input("secondary_stop", "65 °C for 25 min",
                             K.CONDITION, source=secondary_stop_source)
    secondary_stopped = g.product("secondary_stopped", "NspI fragments after heat treatment",
                                  K.MOLECULAR, state=trimmed.state, source=secondary_stop_source)
    g.react("stop_secondary_digest", "Heat-inactivate NspI before the dilute ligation",
            S.THERMAL_TREATMENT, [(trimmed,R.TEMPLATE),(secondary_stop,R.CONDITION)],
            [secondary_stopped], changes_molecule=False, source=secondary_stop_source)
    g.declare_reviewed_scope((secondary_stop.id, secondary_stopped.id, "stop_secondary_digest"),
                             secondary_stop_source)
    secondary_ligase=g.input("secondary_ligase","Actual second Roche ligase addition: 100U, SI step44; not recovered first ligase",K.CATALYST)
    diluted=g.input("dilution","dilute ligation conditions promoting intramolecular closure",K.CONDITION)
    circular=g.product("circular","circular chimeric template classes",K.MOLECULAR,
        state=secondary_circle())
    g.react("circularize","INFERRED circle layout — re-ligate secondary fragments",S.CIRCULARIZATION,
        [(secondary_stopped,R.TEMPLATE),(secondary_ligase,R.CATALYST),(diluted,R.CONDITION)],[circular],
        geometry=CircularizationGeometry.known("double-strand intramolecular ligation",
            statement="Dilution promotes self-ligation of NspI fragments through their 3′ CATG cohesive ends. Segment order and the actual occupied locus remain unspecified."))
    cleanup_source = "de Vree et al., Supplementary Protocol, steps 46–53"
    precipitation = g.input("circle_precipitation_stock", "Acetate, glycogen and ethanol workup",
                            K.SELECTION, source=cleanup_source)
    precipitated = g.product("circle_precipitate", "Redissolved TLA DNA precipitate",
                             K.MOLECULAR, state=circular.state)
    cleanup_waste = g.product("cleanup_waste", "Removed precipitation liquids", K.WASTE)
    g.react("cleanup_circles", "Precipitate, wash and resuspend the circular-template preparation",
            S.CLEANUP, [(circular,R.TEMPLATE),(precipitation,R.SELECTION)],
            [precipitated,cleanup_waste], source=cleanup_source)
    g.discard(cleanup_waste, "The precipitated DNA is retained; topology-specific recovery is unassigned.")
    columns = g.input("circle_columns", "Three QIAquick PCR purification columns", K.SELECTION,
                      source=cleanup_source)
    eluates = [g.product(f"circle_eluate_{index}", "One column eluate",
                         K.MOLECULAR, state=precipitated.state) for index in range(1,4)]
    excluded = g.product("circle_column_wash", "Combined column flow-through and washes", K.WASTE)
    g.react("column_purify_circles", "Purify the DNA across three columns and elute each",
            S.CLEANUP, [(precipitated,R.TEMPLATE),(columns,R.SELECTION)], [*eluates,excluded],
            source=cleanup_source)
    g.discard(excluded, "Only the three eluates feed the pool.")
    purified = g.product("purified", "Pool of three purified TLA-template eluates",
                         K.MOLECULAR, state=precipitated.state)
    g.react("pool_circle_eluates", "Pool the three column eluates", S.POOL,
            [(eluate,R.TEMPLATE) for eluate in eluates], [purified], source=cleanup_source)
    g.declare_reviewed_scope(("circle_precipitation_stock","circle_columns","column_purify_circles",
                              "pool_circle_eluates"), cleanup_source)
    purified=_qc(g,"qubit_qc",purified,"unassigned Qubit volume")
    selected=g.product("pcr_template", "Actual 800ng circular-template contribution to one source PCR setup", K.MOLECULAR,state=purified.state)
    remaining=g.product("template_stock", "Untransferred purified circle stock; amount unassigned",K.MOLECULAR,state=purified.state)
    g.react("select_pcr_template","Take 800ng for the source PCR setup",S.SPLIT,[(purified,R.TEMPLATE)],[selected,remaining])
    g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,"Actual template stock outside the selected PCR contribution."))
    forward=g.input("forward","Forward component of source primer set; Table2 member unselected",K.OLIGO)
    reverse=g.input("reverse","Reverse component of the same source primer set; combined dose only",K.OLIGO)
    polymerase=g.input("polymerase","Actual 4µl source Phire Polymerase contribution",K.CATALYST)
    nucleotides=g.input("pcr_nucleotides","Actual 4µl source 10mM dNTP stock contribution",K.MOLECULAR)
    pcr_buffer=g.input("pcr_buffer","Actual 40µl source 5x PCR buffer contribution",K.CONDITION)
    water = g.input("pcr_water", "Milli-Q water to bring the assembled PCR to 200 µL",
                    K.CONDITION, source="de Vree et al., Supplementary Protocol, TLA PCR protocol")
    g.declare_reviewed_scope(("pcr_water",), "de Vree et al., Supplementary Protocol, TLA PCR protocol")
    mix=g.product("pcr_mix","One actual 200µl source setup: 800ng template, combined 10µl primer set and source Phire/dNTP/buffer contributions",K.MOLECULAR,state=purified.state)
    g.react("make_pcr_mix","Assemble one source PCR setup before dividing it",S.GENERIC,
        [(selected,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),(polymerase,R.CATALYST),(nucleotides,R.STRUCTURAL),(pcr_buffer,R.CONDITION),(water,R.CONDITION)],[mix],changes_molecule=False)
    aliquots=[g.product("pcr"+str(i)+"_aliquot","Actual 25µl reaction aliquot"+str(i)+" from the same 200µl setup",K.MOLECULAR,state=mix.state) for i in range(1,PCR_COUNT+1)]
    g.react("divide_pcr_mix","Divide the source 200µl setup into8x25µl reactions",S.SPLIT,[(mix,R.TEMPLATE)],aliquots)
    pcr_state=duplex("INFERRED linear chimeric amplicon class", "anchor primer boundary A", "captured fragments across the circle", "anchor primer boundary B")
    pcr_program = g.input(
        "tla_pcr_program", "98 °C for 30 s; 34 cycles of 98 °C for 5 s, 55 °C for 5 s and "
        "72 °C for 2 min; 72 °C for 5 min",
        K.CONDITION, source="de Vree et al., Supplementary Protocol, TLA PCR protocol")
    g.declare_reviewed_scope(("tla_pcr_program",), "de Vree et al., Supplementary Protocol, TLA PCR protocol")
    products=[]
    for i,aliquot in enumerate(aliquots,1):
        key="pcr"+str(i)
        # These ports expose copresent components of that same physical aliquot.
        # They are not fresh stocks, separate physical fractions or new doses.
        template=g.product(key+"_template","Copresent template in aliquot"+str(i),K.MOLECULAR,state=aliquot.state)
        f=g.product(key+"_f","Copresent unselected forward primer in that same aliquot",K.OLIGO)
        r=g.product(key+"_r","Copresent unselected reverse primer in that same aliquot",K.OLIGO)
        enzyme=g.product(key+"_enzyme","Copresent Phire component of that same aliquot",K.CATALYST)
        nt=g.product(key+"_nt","Copresent dNTP component of that same aliquot",K.MOLECULAR)
        buffer=g.product(key+"_buffer","Copresent buffer component of that same aliquot",K.CONDITION)
        dilution=g.product(key+"_water","Water already present in the aliquot",K.CONDITION)
        g.react(key+"_components","Inventory view of the same 25µl aliquot; no physical fractionation or fresh additions",S.GENERIC,[(aliquot,R.TEMPLATE)],[template,f,r,enzyme,nt,buffer,dilution],changes_molecule=False)
        product=g.product(key+"_product","INFERRED TLA PCR product class from actual aliquot"+str(i),K.MOLECULAR,state=pcr_state)
        g.react(key+"_reaction","INFERRED amplicon boundaries — actual inverse-PCR aliquot"+str(i),S.PCR,
            [(template,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(enzyme,R.CATALYST),(nt,R.STRUCTURAL),(buffer,R.CONDITION),(dilution,R.CONDITION),(pcr_program,R.CONDITION)],[product],
            geometry=PCRGeometry.unavailable(template.state,reason="Generic source preparation: no study-specific Table2 pair or target map selected. Exact primer sites and amplicon boundaries are unassigned; source primers have no dangling NGS adapters."))
        products.append(product)
    pooled=g.product("amplified","Actual pooled population of the eight source TLA PCR aliquots",K.MOLECULAR,state=pcr_state)
    g.react("pool_pcr","Pool the eight actual source PCR products",S.POOL,[(x,R.TEMPLATE)for x in products],[pooled])
    fragmentation_source = "de Vree et al., Supplementary Figure 1a, NGS Library preparation."
    fragment_conditions = g.input(
        "fragmentation_conditions", "Source random fragmentation; method and reagents unassigned",
        K.CONDITION, source=fragmentation_source)
    fragment_view = Scene.duplex(
        [Segment("internal duplex of a random amplicon fragment", "X" * 24,
                 placeholder=True, inferred=True)],
        label="INFERRED fragment interior; terminal geometry outside this view")
    fragmented = g.product(
        "random_fragments", "Random fragments of the pooled TLA amplicons",
        K.MOLECULAR, state=fragment_view, source=fragmentation_source, inferred=True)
    g.react("fragment_amplicons", "INFERRED fragment class — randomly fragment the pooled amplicons",
            S.FRAGMENTATION, ((pooled, R.TEMPLATE), (fragment_conditions, R.CONDITION)),
            (fragmented,), source=fragmentation_source)
    g.declare_reviewed_scope(("fragmentation_conditions", "fragment_amplicons"),
                             fragmentation_source)
    preparation_source = "de Vree et al., Online Methods: TLA sample preparation and Supplementary Figure 1a"
    fragment_interval, = fragmented.state.strands["top"].segs
    library_parts = [
        role("unassigned library end at one side of the fragment", inferred=True),
        fragment_interval,
        role("unassigned library end at the opposite side", inferred=True),
    ]
    library_view = Scene.duplex(
        library_parts, on=fragment_interval.name,
        label="INFERRED — the actual fragmented TLA interval within the library",
        unpaired=tuple(part.name + "'" for part in library_parts if part.is_role_token()),
    )
    library=g.product("library","Illumina libraries from randomly fragmented TLA amplicons",
                      K.LIBRARY,state=library_view)
    g.react("prepare_library", "INFERRED — prepare retained amplicon fragments for Illumina sequencing",
            S.MAGIC, ((fragmented,R.TEMPLATE),), (library,), source=preparation_source,
            reason="Supplementary Figure 1a distinguishes TLA primers without NGS tails from 4C. "
                   "It shows random fragmentation before delegated library preparation. The "
                   "main Methods name Illumina acquisition platforms without identifying a "
                   "library-preparation kit, reactions, adapter orders or index placement.")
    loading=g.product("loading","Selected sequencing-loading portion; amount unassigned",K.LIBRARY,state=library.state)
    library_stock=g.product("library_stock","Untransferred prepared library stock; amount unassigned",K.LIBRARY,state=library.state)
    g.react("select_loading","Select the source sequencing contribution",S.SPLIT,[(library,R.TEMPLATE)],[loading,library_stock])
    g.mark_terminal(Terminal(library_stock.id,Disposition.UNRESOLVED,"No whole-stock consumption or additional pool is invented."))
    sequencer = g.input("illumina_sequencer", "Illumina instrument for paired-end sequencing",
                        K.CONDITION, source=SOURCE)
    loaded = g.product("loaded_library", "TLA library presented for paired-end Illumina sequencing",
                       K.LIBRARY, state=loading.state)
    g.react("load_library", "Present the selected library for paired-end acquisition", S.GENERIC,
            ((loading, R.TEMPLATE), (sequencer, R.CONDITION)), (loaded,),
            changes_molecule=False, source=SOURCE)
    g.sequence(loaded, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"),
        limitation="Published Methods identifies paired-end Illumina sequencing on MiSeq, HiSeq 2000 "
                   "and HiSeq 2500. The kit, sequencing-primer geometry, indexes and cycle counts "
                   "remain unassigned. The analysis maps each mate independently because the "
                   "amplicon can join reordered genomic intervals."))
    g.declare_reviewed_scope((sequencer.id, "load_library", loaded.id), SOURCE)
    g.declare_reviewed_scope(SOURCE_INVENTORY,SOURCE)
    return g.require_publishable()


# Independently curated source obligations and the source-defined eightfold array.
QC_ITEMS=tuple(key+suffix for key in ("undigested_qc","digested_qc","ligated_qc","secondary_digest_qc","qubit_qc") for suffix in ("","_analytical","_continuing"))
PCR_ITEMS=tuple(key+suffix for key in ("pcr1","pcr2","pcr3","pcr4","pcr5","pcr6","pcr7","pcr8") for suffix in ("_aliquot","_components","_template","_f","_r","_enzyme","_nt","_buffer","_reaction","_product"))
SOURCE_INVENTORY=("cells","formaldehyde","fixation_conditions","crosslink","glycine","quench","lysis_buffer","lyse","nla","digest_primary","ligase","proximity","protease","de_crosslink","rnase","digest_rna","extraction_solvent","extract_dna","precipitation_supplies","purify","nsp","digest_secondary","dilution","circularize","cleanup_circles","forward","reverse","polymerase","pcr_nucleotides","pcr_buffer","pcr_mix","make_pcr_mix","divide_pcr_mix","pool_pcr","pcr_template","template_stock","select_pcr_template","prepare_library","library","secondary_ligase","loading","library_stock","select_loading") + QC_ITEMS + PCR_ITEMS


def psd2_product_reference():
    forward, reverse = PSD2_PRIMERS
    interior = role("PSD2-anchored amplicon interior; sequence and span unresolved", inferred=True)
    return Scene.duplex((
        Segment("Forward primer contribution", forward),
        interior,
        Segment("Complement of reverse primer contribution", revcomp(reverse)),
    ), label="INFERRED — local termini of a product copied from the published PSD2 pair",
        unpaired=(interior.name + "'",))

def walkthrough(g):
    """Source-qualified class trajectory, not an exact target reconstruction."""
    def separate(label):
        sc=Scene()
        for key,name in (('anchor','anchor-containing genomic fragment class'),('neighbor','physically nearby genomic fragment class')):
            parts=[role(name,inferred=True)];bottom=complement_segments(parts)
            sc.strand(key,parts,label=label+' · '+key)
            sc.anneal(key+'_complement',bottom,to=key,pair=(bottom[0].name,parts[0].name),
                      unpaired=(bottom[0].name,))
        return sc
    w=Workflow(MolecularState('0 · Tissue-culture cells containing a locus of interest',tuple(separate('INFERRED — separate DNA contexts').rows())),track_graph=False)
    def add(action,scene,name,note):w.react(action,scene.rows(),name=name,note=note)
    add('1 · Formaldehyde fixation, glycine quench and cell lysis',separate('INFERRED — crosslinked proximity'),
        'INFERRED — genomic contexts remain distinct DNA polymers',
        'The tissue-culture recipe is for 10 million cells: add 56 µl 37% formaldehyde to the 1 ml cell suspension, incubate 10 min at room temperature, then add 400 µl 1 M glycine and put on ice. Wash, lyse and expose chromatin with SDS/Triton. Crosslinks preserve physical proximity; they do not create a DNA ligation junction.')
    add('2 · NlaIII digestion: 400 U, overnight at 37°C',g.materials['fragments'].state,
        'INFERRED — separate primary fragments retained in crosslinked material',
        'NlaIII cleaves to leave 3′ CATG cohesive ends. The two products are shown around one cut. Take separate 5 µl undigested and digested controls and examine digestion; these analytical aliquots do not enter the production stock again. The genomic cut positions, fragment count and off-products are not assigned in this generic class view.')
    add('3 · First ligation joins DNA fragments held in proximity',g.materials['contact'].state,
        'INFERRED — covalent chimeric DNA appears after ligation',
        'After 65°C for 20 min enzyme inactivation, add source ligation buffer/water and 20 U Roche ligase; incubate more than 2 h at room temperature. A 10 µl ligation-control aliquot is removed. One selected chimeric class contains the anchor plus captured primary fragments, whose biological origin, order and count vary. The local sealed junction regenerates CATG.')
    add('4 · Reverse crosslinks and purify the ligated DNA',g.materials['clean'].state,
        'INFERRED — DNA ligation joins remain after protein removal',
        'Proteinase K overnight at 65°C reverses crosslinks; RNase A 10 min at 37°C precedes phenol/chloroform extraction and ethanol precipitation. Retain the purified DNA. Protein crosslinks are removed while the DNA–DNA junctions formed during ligation persist.')
    add('5 · NspI digestion trims the chimeric DNA',g.materials['trimmed'].state,
        'INFERRED — secondary fragments can retain several primary fragments',
        'The source adds 5 µl NspI in a 500 µl digestion, overnight at 37°C. Its RCATGY recognition class contains the NlaIII CATG core and yields the same 3′ CATG cohesive ends, so only a subset of primary sites is cut again. This preserves fragment interiors and multiple captured fragments. Approximate 2 kb products describe the source population, not a fixed molecular length or selected genomic map.')
    add('6 · Dilute and ligate again to form circular PCR templates',g.materials['circular'].state,
        'INFERRED — covalently joined chimeric circle class',
        'Inactivate NspI at 65°C for 25 min. The detailed recipe dilutes to 14 ml and adds a fresh 100 U Roche ligase for overnight ligation at 16°C; the main Methods describe 5 ng/µl DNA to favor intramolecular closure. This is a second ligase addition, not the recovered first stock. Circle ordering is schematic; exact junctions and retained nick states are not established for an occupied molecule.')
    add('6a · Precipitate, purify and pool the three column eluates',g.materials['purified'].state,
        'INFERRED — recovered circular-template preparation',
        'Supplementary steps 46–53 retain the washed precipitate, purify it on three columns '
        'and pool the eluates before taking the analytical Qubit sample. The recovery does not '
        'establish the fraction of closed or nicked molecules.')
    add('7 · Select 800 ng circles; assemble and divide one PCR setup',
        g.materials['pcr_template'].state,
        'Selected circular templates for a single PCR setup',
        'The separate primer strands are the Supplementary Table 2 pair for the PSD2 anchor '
        'in the patient-derived CCR row. The circle is generic and its occupied sites are '
        'unassigned. Source 200 µl setup: 800 ng template, 40 µl 5× PCR buffer, 4 µl 10 mM dNTPs, 10 µl primer set and 4 µl Phire polymerase; water to volume. The source prints 10 mM for the primer set; no unit correction is imposed here. Divide this single setup into eight 25 µl reactions, giving 100 ng template per reaction. Untransferred circle stock remains separate.')
    product = Drawing(tuple(g.materials['amplified'].state.rows()) +
                      (Row(),) + tuple(psd2_product_reference().rows()))
    add('8 · Outward anchor primers amplify across each circle', product,
        'INFERRED — linear anchor-bounded chimeric PCR products',
        'Choose two outward-facing primers within the anchor-containing primary fragment, directed toward its two neighboring primary restriction sites. Unlike the 4C comparison, TLA primers have no dangling NGS adapters. Source programme: 98°C 30 s; 34 cycles of 98°C 5 s / 55°C 5 s / 72°C 2 min; 72°C 5 min final. Pool the eight completed reactions. The separate reference shows the possible primer-derived termini of a product from the published endogenous PSD2 pair. Circle occupancy, internal sequence and the span of that specific product remain unresolved.')
    add('9 · Randomly fragment the pooled TLA amplicons',g.materials['random_fragments'].state,
        'INFERRED — duplex interior of a selected random fragment',
        'Supplementary Figure 1a places random fragmentation after inverse PCR and before the '
        'manufacturer library preparation. The fragment end geometry, length and breakpoints remain open.')
    add('10 · Prepare the fragmented amplicons for sequencing',g.materials['library'].state,
        'INFERRED — library-end chemistry remains an explicit source boundary',
        'Supplementary Fig1 distinguishes this extra TLA library-preparation step from the adapter-tailed 4C endpoint. The main Methods delegate Illumina preparation to manufacturer protocols; no particular TruSeq/Nextera kit, tagmentation enzyme, primer sequence or index is assigned by this generic model.')
    add('11 · Select a loading aliquot and sequence paired ends',g.materials['loaded_library'].state,
        'INFERRED — chimeric library reference reaches the sequencer',
        'The article names MiSeq, HiSeq 2000 and HiSeq 2500 paired-end sequencing, without assigning an exact run recipe here. Reads can cross captured genomic junctions. The source maps mates independently because the sequence is reshuffled and splits some unaligned sequence at NlaIII motifs computationally. This does not physically cut or discard the prepared library.')
    return w


def retained_route(graph, library):
    template = graph.materials['accessible']
    workflow = Workflow(MolecularState('Restriction-accessible crosslinked material',
                                       tuple(template.state.rows())), track_graph=False)
    for endpoint, title, note in (
        ('fragments', 'Cut crosslinked chromatin with NlaIII',
         'The primary cut produces cohesive CATG ends. DNA fragments can remain proximal through crosslinks.'),
        ('contact', 'Join DNA fragments that were held in proximity',
         'After NlaIII heat inactivation and cooling, ligation makes a covalent junction. '
         'The representative join restores the CATG core.'),
        ('trimmed', 'Cut purified chimeric DNA with NspI',
         'After crosslink reversal and DNA purification, NspI re-cuts a subset of the primary sites.'),
        ('circular', 'Close the secondary restriction fragments',
         'After NspI heat inactivation, dilute ligation yields circular templates. The drawn closure '
         'shows the restored RCATGY site class. The exact flanking bases and fragment order remain open.'),
        ('amplified', 'Amplify across the retained circular template',
         'The outward-facing anchor primers copy neighboring captured fragments. '
         'Exact native contacts and product spans remain open.'),
        ('random_fragments', 'Randomly fragment the pooled amplicons',
         'The fragmented duplexes supply the separate Illumina library-preparation step.'),
    ):
        workflow.react(title, graph.materials[endpoint].state.rows(), note=note)
    workflow.react('Prepare the TLA library and present it for paired-end sequencing',
                   library.state.rows(), name=library.label,
                   note='The Illumina adapter boundaries and primer occupancy remain open.')
    workflow.graph_sequencing_endpoint = library.id in graph.sequencing
    return workflow_panel(workflow, cls='long')


def render_page():
    graph = protocol_graph().require_publishable()
    library = graph.materials['loaded_library']
    primers = []
    for number, sequence in enumerate(PSD2_PRIMERS, start=1):
        scene = Scene()
        name = f"PSD2 primer {number}"
        scene.strand(name, [Segment(name, sequence)], label=name)
        primers.append(panel(scene.rows(), caption=f"Published example {name}; exact circle landing unassigned"))
    return assemble_page(graph, (
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>'+TITLE+'</h1>',
        '<p>Read genomic sequence around a native anchor using proximity ligation and inverse PCR. '
        '<a href="https://doi.org/10.1038/nbt.2959">de Vree et al. (2014)</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<details><summary>Full proximity ligation, recovery and library preparation</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Generic source preparation and molecular references</summary>',
        workflow_panel(walkthrough(graph), reference=True),
        '</details>',
        '<h2>Retained molecular route</h2>',
        retained_route(graph, library),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        read_spec_table(
            (read_spec(role, None, "Fragmented TLA amplicon", "include")
             for role in graph.sequencing[library.id].acquired_roles),
            "The mates are mapped independently. Exact cycles and loaded primer placements are unassigned."),
        panel(library.state.rows(), caption='Inferred library interior after random fragmentation. '
              'The two Illumina library ends remain open.'),
        '<p>The study sequences both mates. Analysis maps them independently because '
        'amplified fragments can span junctions between rearranged genomic intervals.</p></section>',
        '<details><summary>Published PSD2 anchor example and source boundaries</summary>',
        *primers,
        panel(psd2_product_reference().rows(), caption='Inferred primer-derived termini of a '
              'representative product. Exact internal product span remains open.'),
        PlanLimitationSection(library.id),
        '</details>',
        f'<p class="research-notes"><a href="01_tla.html">Research notes</a></p></main>',
    ), collapse_detail_views=True)


def selftest():
    import re
    from checks import Check, Source, have
    from storage import sources_root
    from chemistry_validation import Status, check_graph
    check=Check()
    graph = protocol_graph()
    check("no contradictory molecular claims",[c for c in check_graph(graph) if c.status is Status.CONTRADICTORY],[])
    check("each ligation receives the corresponding heat-treated digest",
          tuple(graph.steps[step].inputs[0].material for step in ("proximity", "circularize")),
          ("primary_stopped", "secondary_stopped"))
    circle_row = graph.materials["circular"].state.rows()[0]
    circle_chunks = tuple(chunk[0] for chunk in circle_row.chunks)
    check("the circle diagram places the NspI class across its covalent return bond",
          "".join((*circle_chunks[-2:], circle_chunks[0])), restriction_hierarchy()[1])
    directory=sources_root()/Path(__file__).resolve().parents[1].name
    main=Source(directory/MAIN,"https://www.hubrecht.eu/app/uploads/2017/11/DeLaat_Key_2014_DeVree_Targeted-sequencing-by-proximity-ligation-for-comprehensive-variant-deletion-and-local-haplotyping.pdf")
    supp=Source(directory/SUPPLEMENT,"Published Supplementary Text and Figures linked from https://doi.org/10.1038/nbt.2959")
    if have(check,main,label="published main Online Methods"):
        text=' '.join(main.path.read_text().split())
        primary,secondary=restriction_hierarchy()
        check("recognition motifs transcribed independently from published original", all(motif in text for motif in (primary,secondary)),True)
        check("original Methods identify paired-end acquisition", "we perform paired-end sequencing" in text,True)
        check("original distinguishes independent-end mapping from acquisition", "Paired ends are therefore treated separately" in text,True)
    if have(check,supp,label="published generic Supplementary Protocol"):
        text=' '.join(supp.path.read_text().split())
        check("generic source protocol independently names the PCR polymerase", "Phire Polymerase" in text,True)
        check("both digestion-to-ligation heat treatments match the source",
              all(phrase in text for phrase in ("20 minutes at 65°C", "on ice for 1 min",
                                                "65°C for 25 minutes")), True)
        check("source distinguishes TLA primers from adapter-tailed 4C primers", "TLA primers do not contain dangling sequences" in text,True)
        table = text.split("Supplementary Table 2 De Vree et al.", 1)[1]
        check("both PSD2 primer sequences match Supplementary Table 2",
              all(primer in table for primer in PSD2_PRIMERS), True)
        dimensions=re.search(r"divideover(\d+)x(\d+)ulrxns",re.sub(r"\s+","",text))
        check("PCR array dimensions match the independently printed preparation",(PCR_COUNT,PCR_ALIQUOT_UL),tuple(map(int,dimensions.groups())) if dimensions else None)
    check.report()
