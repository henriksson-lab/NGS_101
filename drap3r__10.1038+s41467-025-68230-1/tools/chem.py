"""Private source-qualified partial preparation; no complete molecular/absence claim."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene,Segment,revcomp,feature
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2
class B:
    def __init__(self,title,authority,label,kind=K.MOLECULAR):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',label,kind,primary=True)
    def stock(self,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cat(self,key,label):return self.stock(key,label,K.CATALYST,R.CATALYST)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind=S.MAGIC,inputs=(),product='Actual source preparation; whole occupied substrates/products/side products and conversion unassembled',state=None,**kw):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state)
        if kind==S.MAGIC:kw.setdefault('reason','Positive source operation; whole occupied molecules, end distributions, detailed molecular products and conversion unassembled, not a source-absence claim.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label):
        y=self.g.product(key+'_kept','Actual retained physical source fraction, carryover/recovery unassigned',K.MOLECULAR,state=self.x.state);w=self.g.product(key+'_waste','Actual excluded workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Actual source workup fraction excluded; no quantitative purification claim.');self.x=y;return y
    def aliquot(self,key,label,kept='Selected source aliquot',rest='Untransferred stock, amount/fate unassigned',qc=False,conditions=()):
        y=self.g.product(key+'_selected',kept,K.QC if qc else K.MOLECULAR,state=self.x.state);r=self.g.product(key+'_remainder',rest,K.MOLECULAR,state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),*conditions),(y,r))
        if qc:self.g.mark_terminal(Terminal(y.id,Disposition.QC,kept));self.x=r;return r
        self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,rest));self.x=y;return y
    def finish(self, key, label, plan, *, instrument, source):
        library = self.g.product(key, label, K.LIBRARY, state=self.x.state)
        load_step = key + '_load'
        self.g.react(load_step, 'Load the selected RNA library onto the source RA flow cell',
                     S.GENERIC, ((self.x, R.TEMPLATE), (instrument, R.CONDITION)),
                     (library,), changes_molecule=False, source=source)
        self.g.declare_reviewed_scope((instrument.id, load_step), source)
        self.g.sequence(library, plan)
        return library

def oligo(seq,name='whole source oligo',mod5=None,mod3=None):
    import re
    parts=[Segment(name+' '+str(i),part,placeholder=bool(re.search('[NRYKMSWBDHV]',part))) for i,part in enumerate(re.split('([NRYKMSWBDHV]+)',seq)) if part]
    s=Scene();s.strand('oligo',parts,mod5=mod5,mod3=mod3);return s

from adapter_ligation import AdapterLigationGeometry
A = "GGCTTCTTCTTGCTCTTAGGTAGTAGGTTC"
B_TN = "GAGGCGAGCGGTCAATTTTCCTAAGAGCAAGAAGAAGCCAAAANN"
STEM = A[:20]
B_END = B_TN[-6:]
B_STEM = B_TN[-26:-6]
B_TAIL = B_TN[:-26]
AUTHORITY = ("Published PMC12775064, Methods (DRAP3R) and Results (Figure 1); "
             "Supplementary Information Figure S1a and Supplementary Table 4, p. 18.")
PAGE_FILE = "drap3r.html"
RNA004_GUIDE = (
    "https://nanoporetech.com/resources/technique/targeted-sequencing/document/"
    "direct-rna-sequencing-sqk-rna004"
)


def a_scene():
    return oligo(A, mod5="P")


def b_parts():
    return [Segment("B 5′ arm", B_TAIL), Segment("B paired stem", B_STEM),
            Segment("B A4 capture tract", B_END[:4]),
            Segment("B terminal N2", B_END[4:], placeholder=True)]


def b_scene():
    scene = Scene()
    scene.strand("b", b_parts(), label="Oligo B-TN from Supplementary Table 4")
    return scene


def adapter_scene(with_rna=False, *, sealed=False, copied=False, retained=None):
    a_parts = [Segment("A paired stem", STEM), Segment("A 3′ arm", A[len(STEM):])]
    rna_end = [Segment("RNA terminal context", "NN", placeholder=True, inferred=True),
               Segment("RNA poly(U) footprint", "UUUU", inferred=True)]
    b_segments = b_parts()
    if copied:
        if not sealed:
            raise ValueError("The reference hybrid requires ligated RNA")
        rna_end.insert(0, Segment("Adjacent RNA region", "N" * 12, placeholder=True))
        b_segments.append(Segment("Copied cDNA interval", "N" * 12, placeholder=True,
                                  inferred=True))
    if retained is not None:
        ready = deepcopy(retained)
        ready.anneal("rna", rna_end, to="b", pair=("RNA terminal context", "B terminal N2"),
                     mod3="OH", label="INFERRED — compatible end of the selected native RNA")
        return ready
    scene = Scene()
    top = rna_end + a_parts if sealed else a_parts
    scene.strand("a", top, mod5="" if sealed else "P",
                 label="INFERRED — selected RNA–A ligation product" if sealed else "Oligo A")
    scene.anneal("b", b_segments, to="a", pair=("B paired stem", "A paired stem"),
                 unpaired=("B 5′ arm",),
                 label="INFERRED — B-TN with a companion DNA copy" if copied else None)
    if sealed:
        scene.junction("a", "RNA poly(U) footprint", "A paired stem",
                       "RNA 3′ end to Oligo A 5′ end")
    else:
        scene.ligation_end("a", "A paired stem", kind="splinted", polarity="5-prime",
                           owner="adapter", text="5′-phosphorylated Oligo A")
    if with_rna:
        scene.anneal("rna", rna_end, to="b", pair=("RNA terminal context", "B terminal N2"),
                     mod3="OH", label="INFERRED — selected RNA 3′-end footprint")
    return scene


def protocol_graph():
    b=B('DRAP3R selectedtotalRNApolyUdirectRNApreparation',AUTHORITY,'Actual20–25ugtotalRNA; cellculture/organism/perturbationoutsideboundary');g=b.g
    subtraction_source = 'Published DRAP3R library preparation, PMC12775064 JATS line 204'
    rna_body = Segment('native host RNA interval', '[RNA]', placeholder=True)
    depleted_rna = Scene()
    depleted_rna.strand('RNA', [rna_body], label='Selected RNA in the unbound fraction')
    polya = g.product('polya_bound', 'First Dynabeads-bound poly(A) RNA fraction', K.MOLECULAR)
    non = g.product('non_polya', 'RNA recovered in the first pull-down supernatant',
                    K.MOLECULAR, state=depleted_rna, source=subtraction_source)
    beads = b.stock('polya_beads', 'Dynabeads mRNA Purification Kit',
                    K.SELECTION, R.SELECTION, source=subtraction_source)
    g.react('polya_subtract', 'Retain the first supernatant after oligo(dT) bead pull-down',
            S.AFFINITY_CAPTURE, ((b.x, R.TEMPLATE), beads), (polya, non),
            source=subtraction_source)
    g.declare_reviewed_scope(('polya_subtract', 'polya_beads'), subtraction_source)
    g.mark_terminal(Terminal(polya.id, Disposition.UNRESOLVED,
                             'Bead-bound material stays outside this library.'))
    b.x = non
    b.clean('non_polya_precip','SourceethanolprecipitateactualnonpolyAsupernatantRNA')
    b.aliquot('ribominus_input','Source10ugselectedRNAforRiboMinus','Actual10ugnonpolyARNA','UntransferrednonpolyARN Astock')
    depletion_source = 'Published DRAP3R library preparation, PMC12775064 PDF lines 781–786'
    depletion_stock = b.stock('ribominus_stock', 'Invitrogen RiboMinus Transcriptome Isolation Kit',
                              K.SELECTION, R.SELECTION, source=depletion_source)
    depleted = g.product('ribominus_product', 'Retained poly(A)- and rRNA-depleted RNA fraction',
                         K.MOLECULAR, state=b.x.state, source=depletion_source)
    excluded = g.product('ribominus_excluded', 'Material excluded by the rRNA depletion',
                         K.WASTE, source=depletion_source)
    g.react('ribominus', 'Retain the RNA fraction after RiboMinus depletion', S.SELECTION,
            ((b.x, R.TEMPLATE), depletion_stock), (depleted, excluded),
            source=depletion_source, changes_molecule=False)
    g.discard(excluded, 'Depletion rejects are excluded from this library. Kit-internal fractions, carryover and recovery are unassigned.')
    b.x = depleted
    b.clean('depleted_precip','SourceethanolprecipitateafterrRNAdepletion')
    assay_source = 'Published DRAP3R library preparation, PMC12775064 JATS line 204'
    assay_input = g.product('qubit_selected', 'Post-depletion RNA aliquot for Qubit',
                            K.QC, state=b.x.state)
    library_stock = g.product('qubit_remainder', 'Remaining poly(A)- and rRNA-depleted RNA stock',
                              K.MOLECULAR, state=b.x.state)
    g.react('qubit', 'Allocate RNA for concentration measurement', S.SPLIT,
            ((b.x,R.TEMPLATE),), (assay_input,library_stock), source=assay_source)
    fluorometer = g.input('qubit_instrument', 'Qubit fluorometer; assay kit unassigned',
                          K.CONDITION, source=assay_source)
    measured = g.product('qubit_measured', 'Assayed RNA aliquot', K.QC)
    concentration = g.product('qubit_concentration', 'Measured concentration of the depleted RNA',
                              K.CONDITION)
    g.react('qubit_measure', 'Measure depleted RNA concentration', S.GENERIC,
            ((assay_input,R.TEMPLATE),(fluorometer,R.CONDITION)), (measured,concentration),
            changes_molecule=False, source=assay_source)
    g.mark_terminal(Terminal(measured.id,Disposition.QC,'Separate analytical material.'))
    b.x = library_stock
    rna=b.aliquot('library_input','Select the reported mass of depleted RNA for DRAP3R',
                  'Actual 500 ng RNA','Untransferred poly(A)- and rRNA-depleted RNA stock',
                  conditions=((concentration,R.CONDITION),))
    a=g.input('oligo_a','Sourcewhole5P OligoA',K.OLIGO,state=a_scene(),chemical_state={'source_ordering':'/5PHOS/'+A})
    bb=g.input('oligo_b','Oligo B-TN, Supplementary Table 4',K.OLIGO,state=b_scene(),chemical_state={'known_stem':B_STEM,'three_prime_terminal':'AAAANN','source_reverse_reading':'3primeNNAAAA5prime','five_prime_arm':B_TAIL})
    pair=g.product('adapter_stock','Source-preannealed custom DRAP3R adapter stock',K.ADAPTER,state=adapter_scene())
    g.react('anneal','Source1.4uMeachA/Bin100ul95C2min/.1Csec to4C',S.HYBRIDIZATION,((a,R.TEMPLATE),(bb,R.STRUCTURAL),b.cond('anneal_buffer','Source10mMTris7.5/50mMNaCl')),(pair,))
    prior=b.x;b.x=pair;adapter=b.aliquot('adapter_input','ActualcustomRTAligationaliquot, volumeunassigned','SelectedRTAaliquot','Untransferred100ulRTApreparationstock');b.x=prior
    ligstock=g.input('first_ligation_stock','Aggregate historical RNA004 first-ligation reagent inventory; actual packaging, enzyme identity and complete formulation unassembled',K.MOLECULAR);enz=g.product('first_ligase','First-ligation inventory enzyme component; identity and packaging unassembled',K.CATALYST);other=g.product('first_lig_other','Other first-ligation inventory components; formulation and packaging unassembled',K.MOLECULAR)
    g.react('first_stock_components','Inventory decomposition for bookkeeping; actual first-ligation packaging/addition schedule unassembled',S.GENERIC,((ligstock,R.TEMPLATE),),(enz,other),changes_molecule=False)
    b.op("first_ligation", "INFERRED — ligate Oligo A to the selected RNA 3′ end",
         S.LIGATION, ((adapter, R.STRUCTURAL), (enz, R.CATALYST), (other, R.STRUCTURAL)),
         geometry=AdapterLigationGeometry.known(
             "splinted", adapter_scene(retained=adapter.state),
             statement="The ordered Oligo B-TN capture tract aligns a selected poly(U) RNA 3′ end with Oligo A's 5′ phosphate."),
         state=adapter_scene(sealed=True),
         product="Selected RNA–Oligo A ligation product; substrate distributions remain open")
    rtstock=g.input('rt_stock','Aggregate source SSIII reaction reagent inventory; actual packaging, nucleotide formulation and conditions unassembled',K.MOLECULAR);rte=g.product('rt_enzyme','SSIII inventory enzyme component; packaging unassigned',K.CATALYST);rtnt=g.product('rt_nt','RT inventory nucleotide component; packaging unassigned',K.MOLECULAR);rtbuf=g.product('rt_buffer','RT inventory conditions; packaging unassigned',K.CONDITION)
    g.react('rt_stock_components','RT inventory decomposition for bookkeeping, not evidence of one prepared master mix; no duplicate supply',S.GENERIC,((rtstock,R.TEMPLATE),),(rte,rtnt,rtbuf),changes_molecule=False)
    tmp=g.product('rt_template', 'Selected ligated RNA–RTA template in the same mixture',
                  K.MOLECULAR, state=b.x.state, inferred=True);pr=g.product('retained_b_primer','INFERRED copresentRTA-B3OHprimerassignmentfromnamedRTA/localpair, notnewfreeprimer',K.OLIGO,state=b_scene(),inferred=True)
    g.react('rt_components','CopresentRNA/RTAcomponents, notphysicalfractions orfreshBaddition',S.GENERIC,((b.x,R.TEMPLATE),),(tmp,pr),changes_molecule=False);b.x=tmp
    hybrid = adapter_scene(sealed=True, copied=True)
    b.op('rt', 'INFERRED — make a protective cDNA copy from B-TN with SuperScript III',
         S.REVERSE_TRANSCRIPTION, ((pr,R.STRUCTURAL),(rte,R.CATALYST),(rtnt,R.STRUCTURAL),(rtbuf,R.CONDITION)),
         state=hybrid, product='Selected RNA/cDNA hybrid and other reaction components')
    digest_view = deepcopy(b.x.state)
    digest_view.strand("Other RNA", [Segment("Single-strand RNA digestion products and possible residual RNA",
                                             "[RNA products]", placeholder=True)])
    b.op('rnase_a', 'Source RNase A treatment after reverse transcription', S.DIGESTION,
         (b.cat('rnase_a_stock','Actual43ugmlRNaseA'),b.cond('rnase_conditions','Source.4MNaCl37C15min')),
         state=digest_view, product='Representative protected RNA/cDNA interval and digestion products')
    b.op('pk', 'Source proteinase K treatment and RNase inactivation', S.DEPROTEINIZATION,
         (b.cat('pk_stock','ActualsourceProteinaseK, doseunassembled'),
          b.cond('pk_program','Source37C15min then70C15min')), state=b.x.state)
    rla_state = Scene()
    rla_state.strand("RLA", [Segment("RLA polymer and ends unresolved", "[RLA]", placeholder=True)])
    rla_source = 'Published DRAP3R Methods, PMC12775064, Direct RNA Sequencing library preparation'
    rla = g.input('rla_stock', 'RNA004 RNA Ligation Adapter (RLA)', K.ADAPTER,
                  state=rla_state, source=rla_source)
    ligase = g.input('rla_ligase', 'T4 DNA ligase in the available RNA004 guide', K.CATALYST,
                     inferred=True, source=RNA004_GUIDE)
    retained_hybrid = deepcopy(b.x.state)
    rna_strand, *_ = retained_hybrid.strands
    retained_hybrid.note(rna_strand,
                         "RLA is contributed at the source ligation step. "
                         "The motor adapter and its linkage lie outside this resolved interval.")
    ligation_buffer = g.input('rla_buffer', 'NEBNext Quick Ligation Reaction Buffer in the available RNA004 guide',
                              K.CONDITION, inferred=True, source=RNA004_GUIDE)
    b.op('rla', 'Ligate the RNA004 sequencing adapter after proteinase K treatment', S.LIGATION,
         ((rla,R.STRUCTURAL),(ligase,R.CATALYST),(ligation_buffer,R.CONDITION)),
         geometry=AdapterLigationGeometry.unavailable(
             'The study delegates RLA ligation to RNA004 after proteinase K treatment of the '
             'RNA/cDNA preparation. The available guide identifies the ligase and buffer; '
             'the study-era revision, actual RLA contact and seal remain unresolved.',
             b.x.state, rla.state),
         state=retained_hybrid, product='Motor-adapter-associated library with the known RNA/cDNA interval')
    b.clean('final_cleanup','Recover the adapter-ligated library using the study’s 2× AMPure XP cleanup')
    g.declare_reviewed_scope(
        ('rla_stock','rla_ligase','rla_buffer','rla','final_cleanup_condition','final_cleanup'),
        'Published DRAP3R Methods, PMC12775064 PDF lines 795–803, and the available RNA004 '
        'guide, section 3. The study overrides bead type and ratio.',
    )
    loading_source = 'Published DRAP3R Methods, PMC12775064 PDF lines 800–804'
    instrument = g.input('minion_flowcell', 'MinION Mk.1b with RNA-specific RA flow cell',
                         K.CONDITION, source=loading_source)
    b.finish('library', 'DRAP3R selected poly(U) RNA nanopore library', SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Native RNA bases enter from the captured 3′ end. Align the '
                             'RNA-derived interval to identify endogenous poly(U)-bearing transcripts.'},
        limitation='The run duration is 24 hours. MinKNOW retains reads of at least 20 nt '
                   'with Q-score filtering disabled. The threshold is a minimum retained length. '
                   'The loaded mass, volume and native RNA/RTA/RLA landing remain unresolved.',
    ), instrument=instrument, source=loading_source)
    g.declare_reviewed_scope((
        'source', 'non_polya_precip', 'non_polya_precip_condition', 'ribominus_input',
        'ribominus_stock', 'ribominus', 'depleted_precip', 'depleted_precip_condition',
        'qubit', 'qubit_instrument', 'qubit_measure', 'library_input',
    ), 'Published DRAP3R Methods, PMC12775064 lines 204–206, native isolation and depletion. '
       'The kit-internal geometry remains open.')
    g.declare_reviewed_scope((
        'oligo_a', 'oligo_b', 'anneal_buffer', 'anneal', 'adapter_input', 'first_ligation_stock',
        'first_stock_components', 'first_ligation', 'rt_stock', 'rt_stock_components',
        'rt_components', 'rt', 'rnase_a_stock', 'rnase_conditions', 'rnase_a',
        'pk_stock', 'pk_program', 'pk', 'library',
    ), 'Published DRAP3R library preparation Methods and rendered Supplementary Table 4. '
       'The named reagents and transfers are documented. Exact historical kit supply '
       'components and native junctions remain open.')
    g.add_source_item(SourceItem(
        'historical_rna004_and_depletion',
        'Historical RNA004, Dynabeads and RiboMinus procedural scope',
        'The defining Methods delegate these procedures. The current RNA004 comparison '
        'supports reagent roles only. Exact applicable revisions and native RLA occupancy '
        'remain open.'))
    return g


def render_page():
    from chemdraw import panel, protocol_graph_panels
    from page import head, info
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['library']
    return "\n".join((
        head(graph.name), '<main class="wrap"><h1>DRAP3R</h1>',
        '<p><a href="01_drap3r.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        read_spec_table((read_spec('Read 1', None, plan.read_uses['Read 1'], 'include'),),
                        plan.limitation),
        panel(graph.materials['library'].state.rows(),
              caption='INFERRED — RNA/cDNA interval retained in the motor-adapter library. '
                      'The RNA is sequenced. The cDNA protects the selected interval during treatment.'),
        info("Private draft for endogenous poly(U) RNA. INFERRED — the selected RNA/cDNA "
             "interval persists through RLA ligation. The study-era kit revision and exact "
             "RLA junction remain open."),
        '<h2>Capture the RNA end and retain the protected substrate</h2>',
        protocol_graph_panels(graph, private_preview=True, first_view=(
            ('rt_product', 'library_input_selected'),
            ('rla_product', 'rnase_a_product'),
        )),
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();adapter_scene(True)
    c('SourcewholeA30fixture',A,'GGCTTCTTCTTGCTCTTAGGTAGTAGGTTC')
    c('Source20bpstemwrittenbottom3to5',revcomp(B_STEM),STEM)
    c('SourceB3endnotUMI',B_END,'AAAANN')
    c('Firstsupernatantisproduction',g.steps['non_polya_precip'].inputs[0].material,'non_polya')
    c('PolyAstockretainedseparately',g.terminals['polya_bound'].disposition,Disposition.UNRESOLVED)
    c('RCSnotaddedback',all('rcs'not in x for x in g.materials),True)
    c('No freshBprimeratRT',g.steps['rt'].inputs[1].material,'retained_b_primer')
    c('Bprimerassignmentmarkedderived',g.materials['retained_b_primer'].inferred,True)
    c('RNaseafteractualRTmixture',g.steps['rnase_a'].inputs[0].material,'rt_product')
    c('Direct RNA route is PCR-free', [step.id for step in g.steps.values() if step.kind == S.PCR], [])
    p=sources_root()/Path(__file__).resolve().parents[1].name/'s41467-025-68230-1_PMC12775064.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1038/s41467-025-68230-1')):
        t=''.join(p.read_text().split()).replace('µ','μ');c('Literalfirstsupernatant','retainedthesupernatantafterthefirstpulldown'in t,True);c('SourceRNaseproteinandsalt','43μg/mlfinalconcentration'in t and'0.4MNaCl'in t,True)
    table = p.with_name("s41467-025-68230-1_supp_41467_2025_68230_MOESM1_ESM.pdf.txt")
    if have(c, Source(table, "https://pmc-oa-opendata.s3.amazonaws.com/PMC12775064.1/41467_2025_68230_MOESM1_ESM.pdf")):
        table_text = "".join(table.read_text().split())
        a_rendered = "".join(part.top for part in adapter_scene().strands["a"].segs)
        b_rendered = "".join(part.top for part in adapter_scene().strands["b"].segs)
        c("Rendered phosphorylated Oligo A matches Table 4", "OligoA/5PHOS/" + a_rendered in table_text, True)
        c("Rendered full Oligo B-TN, including its variable end, matches Table 4",
          "OligoB-TN" + b_rendered in table_text, True)
    c('Partialnotpublishedready',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
