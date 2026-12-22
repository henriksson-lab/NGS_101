from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SequencingPlan
from page import head,info
from seqprimers import read_spec, read_spec_table
PAGE_FILE='chem.html'

def operations(g):
    def op(key,x,label,reagent=None,state=None,kind=S.GENERIC,reagent_kind=K.CONDITION,reagent_role=R.CONDITION,condition=None):
        inputs=[(x,R.TEMPLATE)]
        if reagent:
            z=g.input(key+'_reagent',reagent,reagent_kind);inputs.append((z,reagent_role))
        if condition:
            inputs.append((g.input(key+'_condition',condition,K.CONDITION),R.CONDITION))
        y=g.product(key+'_product',label+'; preparation includes unremoved reaction components',K.MOLECULAR,state=state)
        g.react(key,label,kind,inputs,(y,),changes_molecule=kind is not S.GENERIC);return y
    def clean(key,x,label):
        z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Physically retained source fraction: '+label,K.MOLECULAR,state=x.state)
        w=g.product(key+'_removed','Physically removed fractions: '+label,K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Source physical workup only; no perfect specificity or purity assertion.');return y
    return op,clean

def end(g,x,label):g.sequence(x,SequencingPlan(acquisition='unspecified',limitation=label))
def incomplete(g,branch):
    # Independently reviewed fixed source inputs/operations, not graph enumeration.
    g.declare_reviewed_scope(('glycan','dbco_reagent','dbco_condition','dbco','hplc_selection','hplc','azide_oligo','complement','anneal','click_condition','click','quench_reagent','quench_condition','quench','bind','binding_wash_selection','binding_wash','allocate','index_forward','index_reverse','pcr1','pool','purify1_selection','purify1','quantify_split','quantify','pcr2_reagent','pcr2','library_selection','library','library_kept'),SOURCE)
    if branch=='bacteria':
        g.declare_reviewed_scope(('bacteria','cell_pellet_selection','cell_pellet','resuspend'),SOURCE)
    else:
        g.declare_reviewed_scope(('binding_protein','beads','capture','boil','boil_condition'),SOURCE)
    g.add_source_item(SourceItem('unassembled','Study-specific first-round index primers and second-round NGS adaptor primers',LIMIT+' The published article and SI (read 2026-12-22) print neither the primer orders nor the platform; a second independent reader and either the primer orders or matching raw reads are needed.'));return g


from dataclasses import dataclass,replace
from protocol_graph import Terminal,Disposition
from pcr import PCRGeometry, PCRPrimer

def join(g,key,inputs,label,kind=S.GENERIC,condition=None):
    y=g.product(key+'_product',label+';unremoved companion species remain',K.MOLECULAR)
    ports=[(x,R.TEMPLATE if i==0 else R.STRUCTURAL) for i,x in enumerate(inputs)]
    if condition:
        ports.append((g.input(key+'_condition',condition,K.CONDITION),R.CONDITION))
    g.react(key,label,kind,ports,(y,));return y

def render_page():
    graph = protocol_graph()
    contact = code1_priming_projection()
    start = graph.materials['pcr_aliquot']
    retained = Workflow(MolecularState('DNA reporter selected from the lectin fraction', tuple(Scene.duplex(start.state.segments, label='Published Code1 reference').rows())),
                        track_graph=False)
    for key, action in (
        ('pcr1_product', 'Copy the glycan code and add sample identifiers'),
        ('pcr2_product', 'Add sequencing adapters to the pooled products'),
        (ENDPOINT, 'Recover the adapter-bearing library for sequencing'),
    ):
        output = graph.materials[key]
        retained.react(action, output.state.rows(), name=output.label)
    return "\n".join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Sequencing output', 'Unassigned',
                      'Match the glycan reporter code and assign the count by its sample-index pair.',
                      'extract_and_demultiplex'),
        ), 'The supplement describes computational code and index matching. It leaves service read and Index Read allocations open.'),
        info(LIMIT),
        '<h2>Library preparation from the released lectin reporters</h2>',
        workflow_panel(retained),
        '<details><summary>Full lectin preparation and representative Code1 contacts</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, ENDPOINT)),
        panel(contact.rows(), caption="INFERRED — the two local priming regions on Code1"),
        '</details></main></body></html>',
    ))

TITLE='NGGM — DNA-coded glycan library decoded by sequencing'
SOURCE='Published Analytical Chemistry article (2019), Experimental Section, and published Supporting Information pp. S2–S3 and Table S2'
LIMIT='Private incomplete source graph. The published article and Supporting Information were read and agree with the modelled operations. Code1 is a published reference. Actual index tails, occupancy and library adaptor geometry remain open. DNA reporters measure selected glycan ligand classes,not cell identity. No perfect conjugation,binding or fraction recovery predicted.'
ENDPOINT='lectin_submitted'
@dataclass(frozen=True)
class CodeGlycan:
    code_id:str
    stage:str='azide-DNA'
    def __post_init__(self):
        if not self.code_id or self.stage not in {'azide-DNA','glycan-DBCO','glycan-DNA','quenched'}:raise ValueError('Explicit source code identity/stage needed')
    def click(self):
        if self.stage!='azide-DNA':raise ValueError('Azide DNA needed')
        return replace(self,stage='glycan-DNA')
    def quench(self):
        if self.stage!='glycan-DNA':raise ValueError('Selected conjugated class needed')
        return replace(self,stage='quenched')

def lectin_code_reference():
    """A source-transcribed member of the defined lectin DNA code library."""
    return Construct([
        Segment("first primer-binding region", "TGTAAAACGACGGCCAGT"),
        Segment("Code1 glycan identifier", "GTGACGATGTACAGGAATGC",
                feature=feature("nggm.glycan", "feature_barcode", "fixed")),
        Segment("second primer-binding region", "GTCATAGCTGTTTCCTGC"),
    ], name="NGGM defined-library Code1, Supporting Information Table S2")


def code1_priming_projection():
    reference = lectin_code_reference()
    first, _, second = reference.segments
    return PCRGeometry.exact(
        reference,
        PCRPrimer("Forward Code1-facing region", first.top, anneal_nt=len(first)),
        PCRPrimer("Reverse Code1-facing region", revcomp(second.top), anneal_nt=len(second)),
        statement="The reported terminal regions support inward-facing 18-base contacts. "
                  "The full indexed oligos and post-boil template occupancy remain open.",
    )


def branch_graph(branch='lectin'):
    if branch not in {'lectin','antibody','bacteria'}:raise ValueError('Source branch required')
    g=ProtocolGraph(TITLE+' ('+branch+')',authority=SOURCE,representation='published_instance');op,clean=operations(g)
    gly=g.input('glycan','Source defined AEAB-glycan mixture;source structures/code dictionary not instantiated',K.MOLECULAR,primary=True)
    gly=op('dbco',gly,'Couple the glycan to the linking reagent','DBCO-PEG4-NHS;coupling ensemble/yield uncomputed',kind=S.CHEMICAL_CONVERSION,reagent_kind=K.MOLECULAR,reagent_role=R.STRUCTURAL,condition='Source phosphate reaction conditions')
    gly=clean('hplc',gly,'Source reversed-phase HPLC glycan-PEG4-DBCO purification/quantification')
    a=g.input('azide_oligo','Source5′azideDNA,18nt primer/20nt code/18nt primer;whole sequence unreviewed',K.OLIGO)
    b=g.input('complement','Source unmodified complementary oligo;whole sequence unreviewed',K.OLIGO)
    dna=join(g,'anneal',(a,b),'Equal molar strands95°C5min,cool0.1°C/s to10°C;source azide dsDNA',S.HYBRIDIZATION)
    x=join(g,'click',(gly,dna),'Join the glycan to its DNA reporter',S.CHEMICAL_CONVERSION,
           condition='Source room-temperature coupling period')
    x=op('quench',x,'Quench remaining click-reactive reagent','Azidoethanol;unreacted compounds/reaction products remain',kind=S.QUENCHING,reagent_kind=K.MOLECULAR,reagent_role=R.STRUCTURAL,condition='Source azidoethanol quench')
    if branch=='bacteria':
        cells=g.input('bacteria','Source400µL cultureOD~1',K.BIOLOGICAL)
        cells=clean('cell_pellet',cells,'Source3000g1min;retain bacteria pellet')
        x=join(g,'bind',(x,cells),'Resuspend/incubate bacteria+glycanDNA25fmol each in100µLTSM/BSA/Triton/salmonDNA1h')
        x=clean('binding_wash',x,'Centrifuge/three100µLTSM washes;keep cell pellet')
        x=op('resuspend',x,'Resuspend washed cells in100µLPBS;no boil or clarified-supernatant step inherited')
        fraction='Source1µL cell suspension forPCR'
    else:
        protein=g.input('binding_protein','Source biotin lectin1µg' if branch=='lectin' else 'Source blood-type antibody1µL',K.MOLECULAR)
        x=join(g,'bind',(x,protein),'Incubate glycanDNA1.25fmol each+bindingprotein in10µLTSM/BSA/Triton/salmonDNA2.5h',S.BINDING)
        if branch=='antibody':
            beads=g.input('beads','Source SA magneticbeads preincubated with biotin antimouseIgM2h;not direct antibody biotin inference',K.MOLECULAR)
        else:beads=g.input('beads','Source1µL1mg/mL SA magneticbeads',K.MOLECULAR)
        x=join(g,'capture',(x,beads),'Bind the lectin complexes to beads before separation',S.BINDING)
        x=clean('binding_wash',x,'Magnetic separation/three10µLTSM washes;keep beads')
        x=op('boil',x,'Heat the suspension before sampling the supernatant',
             kind=S.THERMAL_TREATMENT,condition='Source suspension heating conditions')
        fraction='Source1µL supernatant forPCR;residual beads/liquid independent'
    chosen=g.product('pcr_aliquot',fraction,K.MOLECULAR,
                     state=lectin_code_reference() if branch == 'lectin' else None);rest=g.product('remainder','Remaining source suspension or beads/liquid;laterfate unassigned',K.MOLECULAR)
    g.react('allocate',fraction,S.SPLIT,((x,R.TEMPLATE),),(chosen,rest));g.terminals[rest.id]=Terminal(rest.id,Disposition.STORED,'Source residual retained,not automatically destroyed or selected.')
    f=g.input('index_forward','Source firstPCR indexedforward primer;whole sequence unreviewed',K.OLIGO);r=g.input('index_reverse','Source firstPCR indexedreverse primer;whole sequence unreviewed',K.OLIGO)
    if branch == "lectin":
        mix = g.input("pcr1_mix", "First-round PCR polymerase and reagent stock",
                      K.CATALYST)
        # Supporting Information p. S4 gives the 5′ adaptor-binding / index / 3′ code-facing order.
        first_round_parts = [
            Segment('First adaptor-binding region', 'XXXX', placeholder=True),
            Segment('First sample-index region', 'XXXX', placeholder=True,
                    feature=feature('nggm.sample.left', 'sample_index', 'unknown')),
            *chosen.state.segments,
            Segment('Second sample-index region', 'XXXX', placeholder=True,
                    feature=feature('nggm.sample.right', 'sample_index', 'unknown')),
            Segment('Second adaptor-binding region', 'XXXX', placeholder=True),
        ]
        amplicon = Scene.duplex(first_round_parts,
                               label='INFERRED — Code1 with inward priming regions and sample identifiers')
        amplicon.note('top', 'Unknown regions have schematic widths. Original primer orders and '
                      'occupied first-copy sites remain open.')
        amplified = g.product("pcr1_product",
                              "New sample-coded DNA amplicons and retained reaction companions",
                              K.MOLECULAR, state=amplicon, inferred=True)
        g.react("pcr1", "Amplify the DNA codes with distinct sample-index primers",
                S.PCR, ((chosen, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL),
                        (mix, R.CATALYST)), (amplified,),
                geometry=PCRGeometry.unavailable(chosen.state, reason=
                    "The defined code has two 18-nt priming regions around its 20-nt glycan "
                    "identifier. A separate reference shows the Code1 contacts. Full index attachments remain open. "
                    "The shown amplicon carries the selected published code. Full sample indexes and post-boil occupancy remain unresolved."))
        peers = g.input("other_pcr1_products",
                        "Other independently amplified lectin sample products",
                        K.MOLECULAR)
        x = g.product("pool_product", "Pooled first-round lectin amplicons", K.MOLECULAR,
                      state=amplified.state, inferred=True)
        g.react("pool", "Mix comparable amounts of separate first-round PCR products",
                S.POOL, ((amplified, R.TEMPLATE), (peers, R.TEMPLATE)), (x,),
                changes_molecule=False)
        g.declare_reviewed_scope(("other_pcr1_products", "pcr1_mix"),
                                 SOURCE + "; Sample Preparation for NGS Sequencing")
    else:
        x=join(g,'pcr1',(chosen,f,r),'Source20–30cyclePCR;two sample-index sequences,newDNAcopies distinct from conjugate template')
        x=op('pool',x,'Mix comparable amounts of different first-roundPCR products;membership unassigned')
    x=clean('purify1',x,'PureLinkQuickPCR purification')
    analytical=g.product('quantification_aliquot','Source analytical quantification aliquot;amount unassigned',K.MOLECULAR);production=g.product('quantified_production','ProductionDNA retained separately from analytical aliquot',K.MOLECULAR,state=x.state)
    g.react('quantify_split','Separate source quantification aliquot;amount unreviewed',S.SPLIT,((x,R.TEMPLATE),),(analytical,production))
    qc=g.product('quantification_qc','Analytically assayed DNA fraction;method unreviewed',K.QC);g.react('quantify','Source analytical quantification',S.GENERIC,((analytical,R.TEMPLATE),),(qc,),changes_molecule=False);g.terminals[qc.id]=Terminal(qc.id,Disposition.QC,'Assayed fraction not automatically amplified as production library.');x=production
    if branch == 'lectin':
        forward = g.input('pcr2_forward', 'Forward contribution to adapter PCR, order unassigned', K.OLIGO)
        reverse = g.input('pcr2_reverse', 'Reverse contribution to adapter PCR, order unassigned', K.OLIGO)
        mix = g.input('pcr2_reagent', 'Source adapter PCR mixture, formulation unassigned', K.CATALYST)
        adapted_state = Scene.duplex([
            Segment('First sequencing-adapter extension', 'XXXX', placeholder=True),
            *x.state.strands['top'].segs,
            Segment('Second sequencing-adapter extension', 'XXXX', placeholder=True),
        ], label='INFERRED — adapter-bearing Code1 duplex')
        adapted_state.note('top', 'Inferred outer extensions from the reported adapter PCR. '
                           'Unknown regions have schematic widths. The overlaps and run-primer sites remain open.')
        adapted = g.product('pcr2_product', 'Adapter-amplified DNA carrying the two sample identifiers',
                            K.MOLECULAR, state=adapted_state, inferred=True)
        g.react('pcr2', 'Add sequencing adapters by the reported second PCR', S.PCR,
                ((x,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),(mix,R.CATALYST)),
                (adapted,), geometry=PCRGeometry.unavailable(x.state, reason=
                    'The manuscript reports a second PCR for adapter addition. The actual primer orders, '
                    'first-round template ends, occupied contacts and adapted product geometry remain open.'))
        g.declare_reviewed_scope(('pcr2_forward', 'pcr2_reverse'),
                                 SOURCE + '; Sample Preparation for NGS Sequencing, directional primer roles inferred')
        x = adapted
    else:
        x=op('pcr2',x,'Source printed10µg mixture,10cyclePCR addingNGSadapters;literal quantity retained','Source adapter primers/polymerase mixture;exact oligo/end geometry unassembled')
    x=clean('library',x,'Source secondPCR product purification beforeAdmeraHealth submission')
    if branch == 'lectin':
        provider = g.input('lectin_sequencing_provider', 'Admera Health sequencing service',
                           K.CONDITION, source=SOURCE)
        submitted = g.product(ENDPOINT, 'Purified lectin library submitted for sequencing',
                              K.LIBRARY, state=x.state)
        g.react('submit_lectin_library', 'Submit the recovered lectin library to Admera Health',
                S.GENERIC, ((x, R.TEMPLATE), (provider, R.CONDITION)), (submitted,),
                changes_molecule=False, source=SOURCE)
        g.declare_reviewed_scope((provider.id, 'submit_lectin_library', submitted.id), SOURCE)
        x = submitted
    end(g,x,'SourceNGS service submission explicit;actualinstrument/cycles/primers/readlayout unreviewed. Barcode counts computational,not physical binding amount guarantee.')
    return incomplete(g,branch)
def protocol_graph():return branch_graph()
def selftest():
    from checks import Check
    c=Check();a=branch_graph();b=branch_graph('bacteria');ab=branch_graph('antibody')
    c('DBCO is a physical coupling reagent',(a.materials['dbco_reagent'].kind,next(p.role for p in a.steps['dbco'].inputs if p.material=='dbco_reagent')),(K.MOLECULAR,R.STRUCTURAL))
    c('Azidoethanol is a physical quench reagent',(a.materials['quench_reagent'].kind,next(p.role for p in a.steps['quench'].inputs if p.material=='quench_reagent')),(K.MOLECULAR,R.STRUCTURAL))
    c('Lectin capture follows solution binding',a.steps['capture'].inputs[0].material,'bind_product')
    c('BacterialPCR selects actual cell suspension','suspension' in b.materials['pcr_aliquot'].label,True)
    c('Bacterial branch does not inherit boiling','boil' in b.steps,False)
    c('Antibody capture has source secondary-antibody beads','antimouseIgM' in ab.materials['beads'].label,True)
    c("Lectin first-round PCR uses the defined code-length reference",
      tuple(len(part) for part in a.steps["pcr1"].geometry.template.segments), (18, 20, 18))
    c("Lectin production pool takes separate first-round products",
      tuple(port.material for port in a.steps["pool"].inputs),
      ("pcr1_product", "other_pcr1_products"))
    c('Adapter PCR uses retained productionDNA',a.steps['pcr2'].inputs[0].material,'quantified_production')
    c('Saved source remainder remains separate',a.terminals['remainder'].disposition,Disposition.STORED)
    n=CodeGlycan('selected_source_code');c('Conjugation retains code identity',n.click().quench().code_id,n.code_id)
    try:n.quench();bad=False
    except ValueError:bad=True
    c('Cannot claim quenched conjugate before declared coupling',bad,True)
    c('Incomplete final source geometry prevents publication',a.publishable,False);c.report()
