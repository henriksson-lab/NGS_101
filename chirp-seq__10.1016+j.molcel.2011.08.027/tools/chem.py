"""Source-scoped ChIRP-seq workflow for the deposited TERC odd-pool sample."""
from dataclasses import dataclass
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, panel, protocol_graph_panels, revcomp
from illumina import P5, TRUSEQ_READ1
from page import head, info
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from endprep import dA_tail_only, dA_tailed_scene
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry

def scene(name,text):
    sc=Scene();sc.strand(name,[Segment(name,text,placeholder=True)]);return sc

def clean(g,key,x,label):
    condition=g.input(key+'_condition',label,K.CONDITION)
    kept=g.product(key+'_kept','Source recovered material; no perfect purity or quantitative partition assumed',K.MOLECULAR)
    waste=g.product(key+'_waste','Actually separated cleanup fractions with unquantified molecular carryover',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,waste));g.discard(waste,'Source physical separation, not perfect molecular classification.');return kept

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source mixture',catalyst=False,product=None,state=None,chemical_state=None):
    stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else K.CONDITION)
    y=g.product(key+'_product',product or label+'; all physical reaction companions retained until separation',K.MOLECULAR,state=state,chemical_state=chemical_state)
    kwargs={}
    if kind==S.MAGIC:kwargs['reason']='Source operation established; exact internal chemistry/geometry not assembled from unreviewed historical originals.'
    inputs=[(x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)]
    if kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.PROXIMITY_LIGATION} and not catalyst:
        enzyme=g.input(key+'_enzyme','Explicit catalytic component of source mixture: '+reagent,K.CATALYST);inputs.append((enzyme,R.CATALYST))
    g.react(key,label,kind,inputs,(y,),**kwargs);return y

def qc_split(g,key,x,label):
    assay=g.product(key+'_assay','Physically separate source analytical aliquot',K.QC)
    kept=g.product(key+'_retained','Unassayed retained preparation for downstream library work',K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(assay,kept));g.mark_terminal(Terminal(assay.id,Disposition.QC,'Source analytical aliquot never feeds retained library.'));return kept
SOURCE='PublishedMolCell44pp667–678 author-labPDF source_pdf_87b24b6fe07e40b97170.pdf, Methods1143–1275; printedDOI/title/dateverifiedoriginalp1. AssociatedMSPMC3249421selectedcomparisononly. DOI10.1016/j.molcel.2011.08.027.'
TITLE = "ChIRP-seq — RNA-associated chromatin"
PAGE_FILE = "chirp-seq.html"
NOTES = "01_chem.html"
SAMPLE = "Author-deposited GSE31332 GSM820431 (HeLa_Terc_odd), Extraction protocol"
KIT = "Illumina Sample Preparation for ChIP, v1.0, pp. 1, 5 (genomic DNA kit 0801-0303)"
KIT_OLIGOS = "Illumina Adapter Sequences 1000000002694 v00, p. 29 (Genomic DNA)"
PCR_1_1 = Segment("PCR primer 1.1", P5 + TRUSEQ_READ1, inferred=True)
PCR_2_1 = Segment("PCR primer 2.1", "CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT", inferred=True)
PCR_1_1_STOCK = Construct([PCR_1_1])
PCR_2_1_STOCK = Construct([PCR_2_1])

READOUT = ("NCBI RunInfo for the deposited TERC odd sample SRX101817/SRR360703 records "
           "single-end reads averaging 36 bases on an Illumina Genome Analyzer II. "
           "The article gives the sharper model label Genome Analyzer IIx and 36-base reads. "
           "The historical sequencing primer site and any index acquisition remain open.")



def add_library(graph, dna):
    def reference_column_cleanup(key, substrate, column, page):
        source = f"Illumina Sample Preparation for ChIP, v1.0, p. {page}; conditional kit workup"
        selection = graph.input(key + "_column", column, K.SELECTION, source=source, inferred=True)
        retained = graph.product(key + "_eluate", "Recovered DNA in the column eluate",
                                 K.MOLECULAR, state=substrate.state, inferred=True)
        excluded = graph.product(key + "_excluded", "Column flow-through and washes", K.WASTE)
        graph.react(key, "INFERRED — recover the DNA from the " + column + " column",
                    S.CLEANUP, ((substrate, R.TEMPLATE), (selection, R.SELECTION)),
                    (retained, excluded), source=source, changes_molecule=False)
        graph.discard(excluded, "Only the reference column eluate proceeds.")
        graph.declare_reviewed_scope((key, selection.id), source)
        return retained

    repair = graph.input("end_repair_enzymes",
                         "T4 DNA polymerase, Klenow fragment and T4 polynucleotide kinase",
                         K.CATALYST, source=SAMPLE)
    insert = role("recovered genomic DNA")
    blunt_view = Scene.duplex([insert], label="Repaired genomic duplex", mod5="p",
                             mod3="OH", unpaired=(insert.name + "'",))
    blunt = graph.product("blunt_dna", "Blunt, 5′-phosphorylated DNA class",
                          K.MOLECULAR, state=blunt_view)
    graph.react("end_repair", "Repair and phosphorylate the fragment ends", S.END_REPAIR,
                ((dna, R.TEMPLATE), (repair, R.CATALYST)), (blunt,), source=SAMPLE)
    repaired_eluate = reference_column_cleanup("end_repair_cleanup", blunt, "QIAquick", 2)
    enzyme = graph.input("tailing_enzyme", "Klenow exo-minus", K.CATALYST, source=SAMPLE)
    datp = graph.input("tailing_datp", "dATP", K.MOLECULAR, source=SAMPLE)
    tail_view = dA_tailed_scene(dA_tail_only(
        Construct([insert]), top_five_prime_phosphate=True, bottom_five_prime_phosphate=True),
        label="A-tailed genomic duplex")
    tailed = graph.product("tailed_dna", "DNA class with opposed 3′ dA overhangs",
                           K.MOLECULAR, state=tail_view)
    graph.react("a_tail", "Add 3′ dA overhangs", S.TAILING,
                ((repaired_eluate, R.TEMPLATE), (enzyme, R.CATALYST), (datp, R.STRUCTURAL)),
                (tailed,), source=SAMPLE)
    tailed_eluate = reference_column_cleanup("a_tail_cleanup", tailed, "MinElute", 3)
    adapter_stock = Scene()
    adapter_stock.strand("adapter", [role("Illumina adapter body"), Segment("dT", "T")],
                         label="Source-reported 3′ dT end")
    adapter = graph.input("illumina_adapter", "Illumina 0801-0303 adapter with 3′ dT",
                          K.ADAPTER, source=SAMPLE, state=adapter_stock)
    ready = deepcopy(tailed_eluate.state)
    donor = adapter.state.strands["adapter"]
    receiving_tip = ready.strands["top"].segs[-1].name
    ready.anneal("adapter", donor.segs, to="top", pair=("dT", receiving_tip),
                 unpaired=(donor.segs[0].name,), label=donor.label)
    substrate_end = next(end for end in ready.overhangs
                         if end.strand == "top" and end.first == receiving_tip)
    donor_end = ready.ligation_end("adapter", "dT", kind="cohesive", polarity="3-prime")
    ligase = graph.input("ligation_catalyst", "Library ligation catalyst, kit identity open",
                          K.CATALYST, source=SAMPLE)
    original_top = tailed_eluate.state.strands["top"].segs
    original_bottom = tailed_eluate.state.strands["bottom"].segs
    joined_view = Scene()
    opposite_arm = role("Opposite adapter region")
    local_arm = role("Arm opposite the source dT")
    joined_view.strand("top", (opposite_arm, *original_top, local_arm),
                       label="INFERRED selected adapter-flanked DNA strand")
    joined_view.anneal("bottom", (donor.segs[-1], *original_bottom), to="top",
                      pair=(original_bottom[0].name, original_top[0].name),
                      unpaired=(original_bottom[0].name, original_bottom[-1].name),
                      label="Local adapter dT and retained genomic partner")
    joined_view.junction("top", original_top[-1].name, local_arm.name,
                         "Representative adapter attachment after the retained dA")
    joined_view.note("bottom", "Only the local adapter dT contact is resolved. "
                     "Adapter bodies and native covalent seams remain unresolved.")
    adapted = graph.product(
        "adapted_dna", "Ligation mixture containing adapter-flanked DNA",
        K.MOLECULAR, state=joined_view, inferred=True)
    graph.react("adapter_ligation", "Ligate the library adapters", S.LIGATION,
                ((tailed_eluate, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
                (adapted,), source=SAMPLE, geometry=AdapterLigationGeometry.known(
                    "cohesive", ready, contact_pairs=((donor_end, substrate_end),),
                    statement="GSM820431 reports complementary dA and dT termini. This "
                    "view checks one aligned dT/dA contact. The opposite dA remains "
                    "visible on the fragment. The stock strand arrangement and "
                    "both covalent junctions remain open."))
    adapted_eluate = reference_column_cleanup("ligation_cleanup", adapted, "QIAquick", 4)
    polymerase = graph.input("library_polymerase", "Library PCR enzyme, identity open",
                             K.CATALYST, source=SAMPLE)
    forward = graph.input("library_forward", "Inferred genomic DNA PCR primer 1.1",
                          K.OLIGO, source=KIT + "; " + KIT_OLIGOS,
                          state=PCR_1_1_STOCK, inferred=True)
    reverse = graph.input("library_reverse", "Inferred genomic DNA PCR primer 2.1",
                          K.OLIGO, source=KIT + "; " + KIT_OLIGOS,
                          state=PCR_2_1_STOCK, inferred=True)
    amplified = graph.product(
        "amplified_library", "Amplified library with residual reaction components",
        K.MOLECULAR, inferred=True, state=Scene.duplex((
            PCR_1_1,
            Segment("Captured genomic insert and unassigned junctions", "XXXXXXXX", placeholder=True),
            Segment("Opposite primer-derived arm", revcomp(PCR_2_1.top), inferred=True),
        ), label="INFERRED — representative amplified DNA duplex"))
    graph.react("library_pcr", "INFERRED — Amplify with genomic DNA kit primers for 15 cycles", S.PCR,
                ((adapted_eluate, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                 (polymerase, R.CATALYST)), (amplified,), source=SAMPLE,
                geometry=PCRGeometry.unavailable(adapted_eluate.state,
                    reason="The historical kit identifies the primer bodies. Native binding "
                           "sites, modifications and first-copy pairing remain open."))
    pcr_eluate = reference_column_cleanup("pcr_cleanup", amplified, "MinElute", 5)
    gel = graph.input("library_gel", "Agarose gel band selected around 250 bp",
                      K.SELECTION, source=SAMPLE)
    selected_gel = graph.product("library_gel_slice", "Excised gel slice containing selected DNA",
                                 K.MOLECULAR, state=pcr_eluate.state)
    excluded = graph.product("gel_excluded", "Material outside the recovered gel band", K.WASTE)
    graph.react("library_size_selection", "INFERRED arms — excise the approximately 250 bp band",
                S.SELECTION, ((pcr_eluate, R.TEMPLATE), (gel, R.SELECTION)),
                (selected_gel, excluded), source=SAMPLE, changes_molecule=False)
    graph.discard(excluded, "Excluded by the reported gel-band selection.")
    recovered = reference_column_cleanup("library_gel_cleanup", selected_gel,
                                         "QIAquick Gel Extraction", 6)
    library = graph.product("library", "Gel-recovered ChIRP DNA library", K.LIBRARY,
                            state=recovered.state)
    graph.react("library_loading_material", "Carry gel-recovered DNA into sequencing",
                S.GENERIC, ((recovered, R.TEMPLATE),), (library,), source=SAMPLE,
                changes_molecule=False)
    graph.sequence(library, SequencingPlan(acquired_roles=("Read 1",),
                                          read_lengths={"Read 1": 36}, limitation=READOUT))
    graph.declare_reviewed_scope((
        "end_repair_enzymes", "end_repair", "tailing_enzyme", "tailing_datp", "a_tail",
        "illumina_adapter", "ligation_catalyst", "adapter_ligation", "library_polymerase",
        "library_forward", "library_reverse", "library_pcr", "library_gel",
        "library_size_selection", "library_loading_material", "library",
    ), SAMPLE)


def prepare_capture_beads(graph):
    """Prepare the separate C1 bead stock used for the hybridized material."""
    stock = graph.input('capture_bead_stock', 'Streptavidin magnetic C1 beads',
                       K.MOLECULAR, source=SOURCE)
    washed = clean(graph, 'preblocking_wash', stock,
                   'Wash C1 beads three times in nuclear lysis buffer')
    yeast_rna = graph.input('blocking_yeast_rna', 'Yeast total RNA in the blocking mixture',
                            K.MOLECULAR, source=SOURCE)
    albumin = graph.input('blocking_bsa', 'Bovine serum albumin',
                          K.MOLECULAR, source=SOURCE)
    blocked = graph.product('beads_blocking_mix', 'Blocked C1 beads and residual blocking mixture',
                            K.MOLECULAR)
    graph.react('block_capture_beads', 'Incubate C1 beads with yeast RNA and BSA for 1 h',
                S.BINDING, ((washed, R.TEMPLATE), (yeast_rna, R.STRUCTURAL),
                            (albumin, R.STRUCTURAL)), (blocked,), source=SOURCE)
    washed_blocked = clean(graph, 'postblocking_wash', blocked,
                           'Wash blocked C1 beads three times in nuclear lysis buffer')
    buffer = graph.input('bead_resuspension_buffer', 'Nuclear lysis buffer',
                         K.CONDITION, source=SOURCE)
    resuspended = graph.product('blocked_beads', 'Washed and blocked C1 suspension at original volume',
                                K.MOLECULAR)
    graph.react('resuspend_capture_beads', 'Resuspend washed beads to the original stock volume',
                S.GENERIC, ((washed_blocked, R.TEMPLATE), (buffer, R.CONDITION)),
                (resuspended,), changes_molecule=False, source=SOURCE)
    aliquot = graph.product('capture_bead_aliquot', 'Selected C1 bead suspension for capture',
                           K.SELECTION)
    remainder = graph.product('capture_bead_remainder', 'Untransferred prepared bead stock, if any',
                              K.SELECTION)
    graph.react('allocate_capture_beads', 'Allocate 100 µL bead suspension per 100 pmol probe',
                S.SPLIT, ((resuspended, R.TEMPLATE),), (aliquot, remainder),
                changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 'The original stock size and amount remaining are unassigned.'))
    graph.declare_reviewed_scope((
        'capture_bead_stock', 'preblocking_wash_condition', 'preblocking_wash',
        'blocking_yeast_rna', 'blocking_bsa', 'block_capture_beads',
        'postblocking_wash_condition', 'postblocking_wash', 'bead_resuspension_buffer',
        'resuspend_capture_beads', 'allocate_capture_beads',
    ), SOURCE)
    return aliquot


@dataclass(frozen=True)
class ProbeBackbone:
    nodes:tuple=('target-complementary DNA region (sequence unreviewed)','18-carbon spacer arm (internal composition unreviewed)','biotin')
    def __post_init__(self):
        if self.nodes!=('target-complementary DNA region (sequence unreviewed)','18-carbon spacer arm (internal composition unreviewed)','biotin'):raise ValueError('SourceorderedDNA/spacer/biotin architecture required, notvendorlinkerequivalence')
    def dna_sequence(self):raise ValueError('UnknownDNA plusnon-nucleotidespacer/biotincannotflattenintoDNA')
    def captured_dna(self,dna_id):
        if not dna_id:raise ValueError('IndependentcapturedDNAidentityrequired')
        return {'dna':dna_id,'probe_backbone':self.nodes,'dna_direct_biotin':()}

def graph_for_scope(pool='odd',crosslinker='glutaraldehyde'):
    if pool not in {'odd','even'} or crosslinker not in {'glutaraldehyde','formaldehyde'}:raise ValueError('Sourceprobesplitpool/crosslinkbranchrequired')
    g=ProtocolGraph('ChIRP-seq — '+pool+'/'+crosslinker,authority=SOURCE,representation='published_instance')
    selected = pool == 'odd' and crosslinker == 'glutaraldehyde'
    x=g.input('cells','HeLa S3 cells overexpressing human telomerase and TERC' if selected else 'Alternative ChIRP source cell preparation',K.MOLECULAR,primary=True)
    x=op(g,'crosslink',x,'Source1%'+crosslinker+'PBS10minRT',S.CROSS_LINKING,reagent='Source'+crosslinker)
    x=op(g,'quench',x,'Source0.125Mglycine5min',S.QUENCHING,reagent='Sourceglycine')
    x=clean(g,'pellet',x,'SourcePBSwash/scrape/pellet;800gFAor2500gGA')
    x=op(g,'swell',x,'SourceSwellingBuffer10minice/dounce',S.EXTRACTION,reagent='SourceTris/KOAc/MgOAc/NP40/DTT/PMSF/proteaseinhibitor/SuperaseIn')
    x=clean(g,'nuclei',x,'Source2500g5minnucleirecovery')
    x=op(g,'nuclear_lysis',x,'SourceSDSnuclearlysis10minice',S.EXTRACTION,reagent='SourceTris/EDTA/SDS/inhibitors')
    x=op(g,'sonicate',x,'SourceBioruptorsolubilizationandDNA100–500bpfragmentation',S.FRAGMENTATION,reagent='SourceBioruptorphysicalsonication',product='FragmentedcrosslinkedDNA/RNA/proteinpreparation withallreactioncompanions; fullends/occupancyunassembled')
    probe=g.input('probe_pool','Source'+pool+'tilingDNApool with3primebiotin/18carbonspacer, exactTableS4membersunreviewed',K.OLIGO,chemical_state=ProbeBackbone(),state=scene('probe_inventory','[DNA target-complementary pool]—[source18-carbon spacer, chemistry unassembled]—[3primebiotin]'))
    hyb_buffer = g.input('hyb_buffer', 'Two volumes of hybridization buffer', K.CONDITION)
    diluted = g.product('diluted_chromatin', 'Diluted chromatin preparation', K.MOLECULAR)
    g.react('dilute_chromatin', 'Dilute chromatin before adding tiling probes', S.GENERIC,
            ((x, R.TEMPLATE), (hyb_buffer, R.CONDITION)), (diluted,),
            changes_molecule=False, source=SOURCE)
    conditions = g.input('hyb_conditions', '37 °C rotation with 100 pmol probe per 3 mL',
                         K.CONDITION)
    hybridized = g.product('hybridized', 'Probe-hybridized RNA and associated chromatin mixture',
                           K.MOLECULAR)
    g.react('hybridize', 'Hybridize the selected antisense probe pool for four hours',
            S.HYBRIDIZATION, ((diluted, R.TEMPLATE), (probe, R.STRUCTURAL),
                             (conditions, R.CONDITION)), (hybridized,), source=SOURCE)
    beads = prepare_capture_beads(g)
    bound = g.product('bound', 'Magnetically selected bead–probe–RNA–chromatin preparation',
                      K.MOLECULAR)
    flow = g.product('unbound', 'Separated unbound capture fraction', K.MOLECULAR)
    g.react('capture', 'Incubate with C1 beads at 37 °C for 30 min, then recover the bead fraction magnetically',
            S.AFFINITY_CAPTURE, ((hybridized, R.TEMPLATE), (beads, R.SELECTION)),
            (bound, flow), source=SOURCE)
    g.mark_terminal(Terminal(flow.id, Disposition.UNRESOLVED,
                             'The later fate of the removed fraction is unassigned.'))
    x=clean(g,'wash',bound,'Sourcefive40xbeadvolume2xSSC/0.5%SDSwashes')
    eluents=[]
    for n in (1,2):
        key='rna_elution_'+str(n)
        buffer = g.input(key + '_buffer', 'Source DNA elution buffer', K.CONDITION)
        rnase_a = g.input(key + '_rnase_a', 'RNase A', K.CATALYST)
        rnase_h = g.input(key + '_rnase_h', 'RNase H', K.CATALYST)
        treated = g.product(key + '_product',
                            'Released DNA, RNA cleavage products and residual bead material',
                            K.MOLECULAR)
        g.react(key, 'Digest the RNA bridge during DNA elution', S.DIGESTION,
                ((x,R.TEMPLATE), (buffer,R.CONDITION), (rnase_a,R.CATALYST), (rnase_h,R.CATALYST)),
                (treated,))
        x = treated
        liquid=g.product(key+'_eluate','SourcecollectedDNA-containingeluent'+str(n),K.MOLECULAR);residue=g.product(key+'_residue','Remainingbead-associatedmaterialafterelution'+str(n),K.MOLECULAR)
        g.react(key+'_collect','Sourcephysicaleluentcollection',S.CLEANUP,((x,R.TEMPLATE),),(liquid,residue));eluents.append(liquid);x=residue
    g.mark_terminal(Terminal(x.id,Disposition.UNRESOLVED,'Sourcepost-elutionbead/probe/residualDNA/RNAcompanion, laterfateunassigned.'))
    x=g.product('pooled_eluate','Actualcombinedfirst+secondDNA-containingeluents, withunremovedreactioncompanions',K.MOLECULAR);g.react('combine_eluents','Sourcecombinesbothelutionsteps',S.POOL,tuple((z,R.TEMPLATE) for z in eluents),(x,))
    if crosslinker=='formaldehyde':x=op(g,'reverse_crosslink',x,'SourceFA65Covernightcrosslinkreversal',S.CHEMICAL_CONVERSION,reagent='Source65Covernightconditions')
    else:x=op(g,'proteinase',x,'SourceGA/nonreversiblecrosslinkpreparation PK65C45min',S.DEPROTEINIZATION,reagent='SourcePK0.2U/ul',catalyst=True,product='ProteolyzedDNA/RNA/proteinremnantmixture; GAdoesnotbecomeFAreversiblecrosslinks')
    organic = g.input('organic_extraction_mix',
                      'Equal volume of phenol/chloroform/isoamyl alcohol', K.CONDITION)
    aqueous = g.product('aqueous_dna', 'Recovered DNA-bearing aqueous phase', K.MOLECULAR)
    other_phase = g.product('organic_residue', 'Excluded organic and interphase material', K.WASTE)
    g.react('organic_extract', 'Extract DNA into the recovered aqueous phase', S.EXTRACTION,
            ((x,R.TEMPLATE), (organic,R.CONDITION)), (aqueous, other_phase))
    g.discard(other_phase, 'Excluded during aqueous phase transfer; exact carryover open.')
    ethanol = g.input('organic_recover_condition', 'Ethanol precipitation at −80 °C overnight',
                      K.SELECTION)
    precipitated = g.product('organic_recover_kept', 'Recovered DNA precipitate for downstream library preparation',
                              K.MOLECULAR)
    remaining_liquid = g.product('organic_recover_waste', 'Excluded ethanol precipitation liquid',
                                 K.WASTE)
    g.react('organic_recover', 'Precipitate and recover DNA from the aqueous phase',
            S.CLEANUP, ((aqueous,R.TEMPLATE), (ethanol,R.SELECTION)),
            (precipitated, remaining_liquid))
    g.discard(remaining_liquid, 'Excluded by DNA recovery; exact carryover and recovery open.')
    x = precipitated
    if selected:
        add_library(g, x)
        graph_scope = (
            "cells", "crosslink_reagent", "crosslink", "quench_reagent", "quench",
            "pellet_condition", "pellet", "swell_reagent", "swell", "nuclei_condition",
            "nuclei", "nuclear_lysis_reagent", "nuclear_lysis", "sonicate_reagent",
            "sonicate", "probe_pool", "hyb_buffer", "dilute_chromatin", "hyb_conditions", "hybridize",
            "capture", "wash_condition", "wash", "rna_elution_1_buffer",
            "rna_elution_1_rnase_a", "rna_elution_1_rnase_h", "rna_elution_1",
            "rna_elution_1_collect", "rna_elution_2_buffer", "rna_elution_2_rnase_a",
            "rna_elution_2_rnase_h", "rna_elution_2", "rna_elution_2_collect",
            "combine_eluents", "proteinase_reagent", "proteinase", "organic_extraction_mix",
            "organic_extract", "organic_recover_condition", "organic_recover",
        )
        g.declare_reviewed_scope(graph_scope, SOURCE)
        return g
    x=op(g,'dna_library',x,'SourcecitedJohnson2007ChIP-seqDNA-libraryconstructioninterface',reagent='ActualcitedpredecessorDNAendrepair/adapters/PCR/readgeometryunreviewed; no modernChIPkit substituted')
    g.sequence(x,SequencingPlan(acquisition='unspecified',limitation='PublishedGenomeAnalyzerIIx36bpreads; exactlibraryprimers/index/endsunassembled. Odd/evenconcordanceiscomputedcomparison, notphysicalmixingofcapturepools. RNA/proteinvalidationelutionsareseparateassaybranches.'))
    g.add_source_item(SourceItem('pending','ActualpublishedSI/probeTableS4andcitedJohnson2007DNA-libraryoriginal','Mainfinalsourceknownoperationsmodelled; probesequences/fullspacercomposition/end/librarygeometryunreviewed, noabsenceclaim.'))
    return g

def protocol_graph():
    return graph_for_scope().require_publishable()


def render_page():
    graph = protocol_graph().require_publishable()
    plan, = graph.sequencing.values()
    return "\n".join((
        head(TITLE), '<main class="wrap" data-protocol-complete="true">', f"<h1>{TITLE}</h1>",
        info('<a href="https://doi.org/10.1016/j.molcel.2011.08.027">Chu et al. (2011)</a> · '
             '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM820431">Deposited TERC odd sample</a>'),
        '<p class="research-notes"><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table((
            sp.read_spec("Read 1", plan.read_lengths.get("Read 1"),
                         "DNA recovered from TERC-associated chromatin", "include"),)),
        f"<p>{plan.limitation}</p>",
        panel(graph.materials["library"].state.rows(),
              caption="INFERRED — regional DNA library from the glutaraldehyde-crosslinked HeLa TERC odd capture"),
        info("Read 1 maps chromatin DNA recovered through TERC. The odd and even probe "
             "pools were captured separately, and their sequencing results were compared."),
        '<h2>From the TERC capture to a chromatin DNA library</h2>',
        info("Biotinylated antisense probes capture TERC-associated chromatin through RNA. "
             "RNase digestion releases associated DNA, and both DNA eluates enter the "
             "selected preparation. Recovered DNA receives adapter ends, is amplified "
             "and supplies the gel-selected library."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("bound", "diluted_chromatin"),
            ("pooled_eluate", "wash_kept"),
            ("blunt_dna", "organic_recover_kept"),
            ("tailed_dna", "end_repair_cleanup_eluate"),
            ("adapted_dna", "a_tail_cleanup_eluate"),
            ("amplified_library", "ligation_cleanup_eluate"),
            ("library_gel_slice", "pcr_cleanup_eluate"),
        )),
        '<details><summary>TERC probe pools and historical Illumina kit scope</summary>',
        info("The historical 0801-0303 kit supports the inferred primer families. "
             "Probe pool members, exact adapter junctions and native first-copy pairing remain open."),
        '</details></main>',
    ))
def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();p=ProbeBackbone();g=protocol_graph();f=graph_for_scope(crosslinker='formaldehyde')
    c('CapturedchromatinDNAdoesnotinheritprobebiotin',p.captured_dna('DNA')['dna_direct_biotin'],())
    try:p.dna_sequence();bad=False
    except ValueError:bad=True
    c('CarbonspacerandbiotincannotflattenintoDNA',bad,True)
    c('SecondRNaseelutionusesremainingbeadpreparation',g.steps['rna_elution_2'].inputs[0].material,'rna_elution_1_residue')
    c('EluentpoolcontainsbothactualDNAfractions',tuple(x.material for x in g.steps['combine_eluents'].inputs),('rna_elution_1_eluate','rna_elution_2_eluate'))
    c('GAbranchdoesnotborrowFAovernightreversal','proteinase' in g.steps and 'reverse_crosslink' not in g.steps and 'reverse_crosslink' in f.steps,True)
    c('Oddandevenareindependentcaptureinputs',graph_for_scope('odd').materials['probe_pool'].label!=graph_for_scope('even').materials['probe_pool'].label,True)
    q=Source(sources_root()/'chirp-seq__10.1016+j.molcel.2011.08.027'/'source_pdf_87b24b6fe07e40b97170.pdf.txt','get_sources --slugs chirp-seq__10.1016+j.molcel.2011.08.027')
    if have(c,q,label='publishedfinal'):
        t=q.path.read_text();c('Finalsourceprints18carbonspacerand36bpacquisition','18-carbon spacer' in t and '36 bp' in t,True)
    c.report()
if __name__=='__main__':selftest()
