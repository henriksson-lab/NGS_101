"""Source-qualified Smart-3SEQ reference-RNA preparation."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, revcomp, feature
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition,DetailView,AnnotationSlot
from pcr import PCRGeometry, PCRPrimer
from protocol_model import role
from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2

PAGE_FILE = "smart-3seq.html"
TITLE = "Smart-3SEQ"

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
    def clean(self, key, label, reagent, retained, discarded, *, selection=False):
        supply = (self.stock(key+'_condition', reagent, K.SELECTION, R.SELECTION)
                  if selection else self.cond(key+'_condition', reagent))
        kept = self.g.product(key+'_kept', retained, K.MOLECULAR, state=self.x.state)
        waste = self.g.product(key+'_waste', discarded, K.WASTE)
        self.g.react(key, label, S.CLEANUP, ((self.x, R.TEMPLATE), supply), (kept, waste))
        self.g.discard(waste, 'Excluded workup fraction. Exact composition and recovery remain unassigned.')
        self.x = kept
    def aliquot(self,key,label,kept='Selected source aliquot',rest='Untransferred stock, amount/fate unassigned',qc=False):
        y=self.g.product(key+'_selected',kept,K.QC if qc else K.MOLECULAR,state=self.x.state);r=self.g.product(key+'_remainder',rest,K.MOLECULAR,state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r))
        if qc:self.g.mark_terminal(Terminal(y.id,Disposition.QC,kept));self.x=r;return r
        self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,rest));self.x=y;return y
    def pcr(self,key,label,forward,reverse,*,geometry,**kw):
        # Source one bulk preparation: produced components are copresent, not physical fractions.
        chemicals=kw.pop('primer_chemicals',{})
        stock=self.g.input(key+'_stock','Actual source prepared PCR reagent stock; quantitative internal recipe specified in step, components same tube',K.MOLECULAR)
        specs=[('f',K.OLIGO,forward,R.STRUCTURAL),('r',K.OLIGO,reverse,R.STRUCTURAL),('enzyme',K.CATALYST,None,R.CATALYST),('nt',K.MOLECULAR,None,R.STRUCTURAL),('buffer',K.CONDITION,None,R.CONDITION)]
        out=[];ins=[]
        for suffix,kind,state,role in specs:
            z=self.g.product(key+'_'+suffix,'Same prepared PCR stock '+suffix,kind,state=state,chemical_state=chemicals.get(suffix));out.append(z);ins.append((z,role))
        self.g.react(key+'_components','Copresent components of ONE source PCR stock, not extra additions',S.GENERIC,((stock,R.TEMPLATE),),tuple(out),changes_molecule=False)
        return self.op(key,label,S.PCR,ins,geometry=geometry,**kw)
    def finish(self,key,label,plan):
        run_source = 'Published Smart-3SEQ Library characterization and sequencing, PMC6836736 line 142'
        instrument = self.g.input('nextseq_500', 'NextSeq 500 with High Output v2 reagent kit',
                                  K.CONDITION, source=run_source)
        y=self.g.product(key,label,K.LIBRARY,state=self.x.state)
        self.g.react(key+'_load',label,S.GENERIC,((self.x,R.TEMPLATE),(instrument,R.CONDITION)),
                     (y,),changes_molecule=False,source=run_source)
        self.g.declare_reviewed_scope((instrument.id,), run_source)
        self.g.sequence(y,SequencingPlan(
            limitation=plan, read_lengths={'Read 1': 86, 'Index 1 (i7)': 6},
            acquired_roles=('Read 1', 'Index 1 (i7)'),
            read_uses={'Read 1': 'extract_then_include', 'Index 1 (i7)': 'extract'},
        ));return y

def oligo(seq,name='whole source oligo',mod5='',mod3=''):
    import re
    parts=[Segment(name+' '+str(i),part,placeholder=bool(re.search('[NRYKMSWBDHV]',part))) for i,part in enumerate(re.split('([NRYKMSWBDHV]+)',seq)) if part]
    s=Scene();s.strand('oligo',parts,mod5=mod5,mod3=mod3);return s

FIRST=TRUSEQ_READ2[:-1]+'T'*30+'V'
SECOND_PREFIX='C'+TRUSEQ_READ1[-21:]
SECOND=SECOND_PREFIX+'N'*5+'GGG'
PCR_P5=P5+TRUSEQ_READ1[4:]
# Supplemental File 2 p.10 prints 48 six-base [i7] choices; index 1 (CGT GAT, primer strand)
# is drawn as the representative printed member.
REPRESENTATIVE_I7='CGTGAT'
PCR_P7=P7+REPRESENTATIVE_I7+TRUSEQ_READ2
# Quail et al. 2008 Supplementary Protocol 11 qPCR oligos (cited delegate).
QUAIL_F='AATGATACGGCGACCACCGAGATC'
QUAIL_R='CAAGCAGAAGACGGCATACGAGATC'
QUAIL_DLP='CCCTACACGACGCTCTTCCGATCT'
SOURCE_ORDERINGS={'first':'/5Biosg/'+FIRST,'second':'/5Biosg/'+SECOND_PREFIX+'N'*5+'rGrGrG','P5':PCR_P5[:-1]+'*'+PCR_P5[-1],'P7':P7+'[i7]'+TRUSEQ_READ2[:-1]+'*'+TRUSEQ_READ2[-1]}
AUTHORITY='Published PMC6836736main136–146/154 plus SupplementalFile2 printedJan8,2019 standardintactRNA/option2/actualoligopage10. No FFPE/LCM merge.'
def first_scene():return oligo(FIRST,mod5='biotin')
def anchored_first_primer():
    view = Scene()
    anchor = Segment('Example RNA base before the tail', 'C', inferred=True)
    tail = Segment('Representative 30-base poly(A) window', 'A' * 30, inferred=True)
    handle = Segment('1S 5′ handle', FIRST[:-31])
    primer_tail = Segment('1S dT30', FIRST[-31:-1])
    primer_anchor = Segment('Example V member paired to C', 'G', inferred=True)
    view.strand('RNA', [role('Upstream RNA'), anchor, tail],
                label='INFERRED — representative tail-bearing fragment')
    view.anneal('1S', [handle, primer_tail, primer_anchor], to='RNA',
                pair=(primer_anchor.name, anchor.name), mod5='biotin',
                unpaired=(handle.name,), label='1S primer already present in the mixture')
    return view


UMI = feature('smart3seq.umi', 'umi', 'random')
INDEX = feature('smart3seq.i7', 'sample_index', 'fixed',
                note='representative printed index 1 of 48 (Supplemental File 2 p.10)')


def second_scene():
    s = Scene()
    s.strand('tso', [
        Segment('source DNA handle', SECOND_PREFIX),
        Segment('source random molecular UMI', 'N' * 5, placeholder=True, feature=UMI),
        Segment('source terminal rG3', 'GGG', note='Three source riboguanosines'),
    ], mod5='biotin')
    return s


def p7_scene():
    s = Scene()
    s.strand('primer', [
        Segment('source P7', P7),
        Segment('source i7 index 1 (representative of 48 printed)', REPRESENTATIVE_I7, feature=INDEX),
        Segment('source reverse read tail', TRUSEQ_READ2),
    ])
    return s


def cDNA_template():
    return Construct([
        Segment('copied 2S PCR binding region', SECOND_PREFIX, inferred=True),
        Segment('source five-base UMI', 'N' * 5, placeholder=True, feature=UMI),
        Segment('representative switch-junction triplet', 'GGG', inferred=True),
        role('transcript-derived DNA'),
        Segment('copied 1S anchor class', 'B', placeholder=True, inferred=True),
        Segment('copied 1S poly(T) tract', revcomp(FIRST[-31:-1]), inferred=True),
        Segment('copied 1S PCR binding region', revcomp(TRUSEQ_READ2[:-1]), inferred=True),
    ], 'Representative switched cDNA duplex')


def indexed_product(template):
    return Construct([
        Segment('P5-extended primer region', PCR_P5),
        *template.segments[1:-2],
        Segment('retained 1S-side tract outside the PCR footprint',
                revcomp(FIRST[-31:-2]), inferred=True),
        Segment('copied P7 primer binding region', revcomp(TRUSEQ_READ2), inferred=True),
        Segment('sample i7 index 1, read orientation', revcomp(REPRESENTATIVE_I7), feature=INDEX),
        Segment('copied P7', revcomp(P7), inferred=True),
    ], 'Representative indexed PCR product strand')


def render_page():
    from page import head, info
    import seqprimers as sp
    from chemdraw import duplex_rows, panel, protocol_graph_panels
    from protocol_views import assemble_page

    graph = protocol_graph().require_publishable()
    terminal, = graph.sequencing
    plan = graph.sequencing[terminal]
    library = graph.materials[terminal].state
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, (
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>Smart-3SEQ</h1>',
        info('Reference-RNA route from <a href="https://doi.org/10.1101/gr.234807.118">Foley et al.</a> and Supplemental File 2 (January 2019).'),
        '<p class="research-notes"><a href="01_smart-3seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table((
            sp.read_spec('Read 1', plan.read_lengths['Read 1'],
                         'Bases 1–5: UMI. Bases 6–8: switch junction. Remaining bases: transcript-derived sequence.',
                         'extract_then_include'),
            sp.read_spec('Index 1 (i7)', plan.read_lengths['Index 1 (i7)'],
                         'Sample index', 'demultiplex'),
        ), "Reference RNA on NextSeq 500 High Output v2 (FC-404-2005). Native primer sites "
           "use printed index 1 (read as ATCACG) to represent the 48 printed i7 choices."),
        panel(duplex_rows(library, label="reference-RNA library", unpaired=unpaired),
              caption="INFERRED — representative Smart-3SEQ library with 5-base UMI and 6-base sample-index positions"),
        info('The released parser moves the first five bases to the read name and drops bases '
             '6–8 before retaining transcript sequence for alignment.'),
        '<h2>From a poly(A)-anchored RNA fragment to an indexed library</h2>',
        info("The 1S primer anchors to the poly(A) end, and the 2S oligo supplies "
             "the UMI and switch junction during the same incubation. PCR adds P5, "
             "P7 and i7. The selected reference-RNA preparation pools indexed PCR "
             "products before SPRI recovery."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("rt_ts_product", "source"),
            ("pcr_product", "rt_heat_product"),
            ("pre_spri_pool", "pcr_product"),
        )),
        '<details><summary>Library quantification and conditional Quail primer contact</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details></main>',
    ))

def protocol_graph():
    b=B('SMART-3SEQ standard RNA andpre-SPRIpool preparation',AUTHORITY,'Source1ul purifiednondegradedtotalRNA; concentration andactualbatchN unassigned');g=b.g
    first=g.input('first_primer','Source.5ul20uM1Swholebiotinprimer',K.OLIGO,state=first_scene(),chemical_state={'source_ordering':SOURCE_ORDERINGS['first'],'five_prime':'biotin','terminal_T_run':30})
    b.op('fragment','SourceRNAfragment80C5min in5ultotal beforeRT',S.FRAGMENTATION,((first,R.STRUCTURAL),b.stock('fragment_nt','Source1ul10mMeachdNTPs; retainedforRT'),b.cond('frag_buffer','Source2ul5xSMARTScribebuffer+.5ul80mMMgCl2;4ulmix added to1ulRNA')))
    primed = b.op('anneal_first', 'INFERRED — the carried 1S primer anchors at the start of poly(A)',
                  S.HYBRIDIZATION, ((first, R.STRUCTURAL),), state=anchored_first_primer(),
                  source='Supplemental File 1, Detailed explanation of the Smart-3SEQ method',
                  product='Selected tail-bearing RNA paired with the co-present 1S primer')
    tso=g.input('second_primer','Source.5ul20uM2SwholebiotinRNA-endedoligo',K.OLIGO,state=second_scene(),chemical_state={'source_ordering':SOURCE_ORDERINGS['second'],'terminal_sugar':'three riboguanosines','five_prime':'biotin'})
    template = cDNA_template()
    rt_source = 'Supplemental File 1, Detailed explanation of the Smart-3SEQ method'
    first_copy = Scene()
    first_copy.strand('first cDNA',
                     [*primed.state.strands['1S'].segs,
                      role('Copied transcript sequence'),
                      Segment('Representative nontemplated dC bases', 'CCC', inferred=True)],
                     mod5='biotin')
    enzyme, enzyme_role = b.cat('smartscribe', '1 µL of 100 U/µL SMARTScribe added to the single RT mixture')
    inhibitor = b.cat('rt_inhib', '0.5 µL of 20× RNase inhibitor')
    rt_buffer = b.cond('tsrt_buffer', '2 µL of 5 M TMG and 1 µL of 20 mM DTT; carried 1S and dNTPs')
    nascent = g.product('rt_first_copy_product', 'Representative first cDNA before switching',
                        K.MOLECULAR, state=first_copy, inferred=True)
    carried_enzyme = g.product('carried_smartscribe', 'SMARTScribe remaining in the same incubation',
                               K.CATALYST)
    carried_tso = g.product('carried_2s', 'Previously supplied 2S oligo', K.OLIGO,
                            state=tso.state)
    g.react('rt_first_copy', 'INFERRED — extend 1S and represent terminal dC before switching',
            S.REVERSE_TRANSCRIPTION,
            ((primed, R.TEMPLATE), (primed, R.SELF_PRIMER), (enzyme, enzyme_role),
             (tso, R.STRUCTURAL), inhibitor, rt_buffer),
            (nascent, carried_enzyme, carried_tso), source=rt_source)
    b.x = nascent
    switched = b.op('rt_ts', 'INFERRED — synthesize the complementary cDNA strand in the same RT incubation',
         kind=S.TEMPLATE_SWITCHING, state=template, source=rt_source,
         product='Representative template-switched cDNA duplex',
         inputs=((carried_tso, R.STRUCTURAL), (carried_enzyme, R.CATALYST)),
         reason='The source describes sequential copying events inside one RT mixture.')
    heated = b.op('rt_heat', 'Heat the RT mixture and cool it before PCR', S.THERMAL_TREATMENT,
         (b.cond('rt_heat_condition', '70 °C for 10 min, then 4 °C hold'),),
         product='Same RNA and template-switched cDNA mixture after heating',
         state=switched.state, changes_molecule=False)
    geometry = PCRGeometry.exact(
        heated.state, PCRPrimer('P5 primer', PCR_P5, len(SECOND_PREFIX)),
        PCRPrimer('P7 primer', PCR_P7, len(TRUSEQ_READ2)),
        statement='Both exact 3′ arms land inward on the representative Fig. 1F duplex.',
    )
    b.pcr('pcr','Sourceadd2.5ul2uMeachP5/P7pair+12.5ul2xKAPA;25ultotal;cyclesdependonRNAandN;98C15s/60C30s/72C10s final72C60s',oligo(PCR_P5),p7_scene(),geometry=geometry,state=indexed_product(template),primer_chemicals={'f':{'source_ordering':SOURCE_ORDERINGS['P5'],'PS_bond_before_last_base':True},'r':{'source_ordering':SOURCE_ORDERINGS['P7'],'PS_bond_before_last_base':True}})
    # The source selects entire prepared PCR tubes for pre-SPRI pooling.
    other=g.input('other_indexed_pcr','ActualotherdistinctlyindexedPCRproducts prepared bysamepublishedbranch; number/inputamounts/indexchoices unassembled',K.MOLECULAR,primary=True)
    pool=g.product('pre_spri_pool','Combined indexed PCR samples; one representative library shown',K.MOLECULAR,state=b.x.state)
    g.react('pool','Sourceoption2combinecooledPCRsamples, eachdifferentindex',S.POOL,((b.x,R.TEMPLATE),(other,R.TEMPLATE)),(pool,));b.x=pool
    b.clean('spri1', 'Bind pooled PCR products and retain the magnetic pellet',
            '15 × N µL SPRI bead mix, 5 min at room temperature',
            'First SPRI bead pellet resuspended at the next step', 'First SPRI supernatant',
            selection=True)
    b.clean('respri', 'Resuspend the first pellet, recapture on the magnet, and wash the pellet',
            '96 µL Re-SPRI mix (60 µL water and 36 µL bead mix or binding buffer), followed by two 1 mL 80% ethanol washes',
            'Washed bead pellet, air-dried for 2 min', 'Re-SPRI supernatant and ethanol wash fractions')
    b.clean('spri_elute', 'Resuspend the pellet off the magnet, then collect the supernatant on the magnet',
            '10 µL DNA Storage Buffer, 30 s before returning to the magnet',
            'Transferred sequencing-ready library supernatant', 'Residual magnetic bead pellet')
    sizing_source = 'Published Smart-3SEQ Methods, Library preparation and sequencing, JATS line 142'
    size_aliquot = g.product('tapestation_aliquot', 'Analytical material for fragment profile',
                             K.QC, state=b.x.state)
    retained_for_quant = g.product('tapestation_remainder', 'Library retained for quantification',
                                   K.MOLECULAR, state=b.x.state)
    g.react('tapestation', 'Allocate a separate library aliquot for sizing',
            S.SPLIT, ((b.x, R.TEMPLATE),), (size_aliquot, retained_for_quant), source=sizing_source, changes_molecule=False)
    instrument = g.input('tapestation_instrument', 'Agilent 2200 TapeStation High Sensitivity D1000 kit',
                         K.CONDITION, source=sizing_source)
    profile = g.product('tapestation_selected', 'Measured analytical fragment profile', K.QC)
    g.react('measure_tapestation', 'Measure the fragment-size profile',
            S.GENERIC, ((size_aliquot, R.TEMPLATE), (instrument, R.CONDITION)), (profile,),
            source=sizing_source, changes_molecule=False)
    g.mark_terminal(Terminal(profile.id, Disposition.QC, 'Separate analytical fragment profile.'))
    g.declare_reviewed_scope((instrument.id, 'measure_tapestation'), sizing_source)
    b.x = retained_for_quant
    qpcr_source = ('Published Smart-3SEQ Methods, Library preparation and sequencing; '
                   'Quail et al. 2008 (10.1038/nmeth.1270), Quantification, p. 1009.')
    analytical = g.product('qpcr_selected', 'Separate library aliquot for dual-labeled probe qPCR',
                           K.MOLECULAR, state=b.x.state)
    retained = g.product('qpcr_remainder', 'Library stock retained for normalization', K.MOLECULAR, state=b.x.state)
    g.react('qpcr', 'Allocate a separate qPCR aliquot from the purified library', S.SPLIT,
            ((b.x, R.TEMPLATE),), (analytical, retained), changes_molecule=False, source=qpcr_source)
    # Quail et al. 2008 Supplementary Protocol 11 (cited by Foley et al. for the
    # dual-labeled probe qPCR) prints these oligos. Foley et al. print no orders of
    # their own, so their use here is INFERRED inheritance of the cited assay.
    qref = 'Quail et al. 2008 (10.1038/nmeth.1270), Supplementary Protocol 11.'
    probe_state = oligo(QUAIL_DLP, name='Quail DLP', mod5='6-FAM', mod3='TAMRA')
    probe = g.input('qpcr_probe', 'Quail DLP dual-labeled probe (pairs within the Read 1 arm)',
                    K.OLIGO, source=qref, state=probe_state, inferred=True)
    assay = g.product('qpcr_assay', 'Used qPCR analytical preparation', K.QC)
    measurement = g.product('qpcr_molarity', 'Amplifiable-library concentration estimate',
                            K.CONDITION, source=qpcr_source)
    qf = g.input('qpcr_forward', 'Quail c_qPCR_v2.1 P5-side primer', K.OLIGO, source=qref,
                 state=oligo(QUAIL_F, name='c_qPCR_v2.1'), inferred=True)
    qr = g.input('qpcr_reverse', 'Quail PE_qPCR_v2.2 P7-side primer', K.OLIGO, source=qref,
                 state=oligo(QUAIL_R, name='PE_qPCR_v2.2'), inferred=True)
    qmix = g.input('qpcr_polymerase', 'Platinum Taq in the cited Quail assay', K.CATALYST,
                   source=qref, inferred=True)
    assay_conditions = g.input(
        'qpcr_reference_additions', 'Reference assay uses buffer, separate magnesium, dNTPs, ROX and water',
        K.CONDITION, inferred=True, source=qref)
    g.declare_reviewed_scope((assay_conditions.id,), qref)
    g.react('measure_qpcr', 'INFERRED — measure library concentration with the cited Quail probe qPCR',
            S.PCR, ((analytical, R.TEMPLATE), (qf, R.STRUCTURAL), (qr, R.STRUCTURAL),
                    (qmix, R.CATALYST), (probe, R.STRUCTURAL), (assay_conditions, R.CONDITION)),
            (assay, measurement), source=qpcr_source,
            geometry=PCRGeometry.exact(
                analytical.state, PCRPrimer('Quail c_qPCR_v2.1', QUAIL_F, inferred=True),
                PCRPrimer('Quail PE_qPCR_v2.2', QUAIL_R, inferred=True),
                statement='Both Quail primers land on the representative index-1 library. The '
                          '3′-terminal C of PE_qPCR_v2.2 pairs with the first base of index 1; '
                          'it mismatches libraries whose printed index does not start with C.'))
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Analytical material is excluded from sequencing.'))
    b.x = retained
    pooling_source = ('Published Smart-3SEQ Methods, Library preparation and '
                      'Library characterization and sequencing.')
    peers = g.input('other_quantified_library_stocks',
                    'Separate quantified library stocks after cleanup',
                    K.MOLECULAR, source=pooling_source,
                    chemical_state={'allocation': 'independently quantified library stocks',
                                    'scope': 'Each contributes according to its own assay result.'})
    normalized_pool=g.product('equimolar_pool','Sequencing pool mixed according to qPCR measurements; one representative library shown',
                              K.MOLECULAR, state=b.x.state)
    g.react('mix_quantified_libraries', 'Mix separate assayed libraries in equimolar amounts',
            S.POOL, ((b.x, R.TEMPLATE), (peers, R.TEMPLATE), (measurement, R.CONDITION)),
            (normalized_pool,), changes_molecule=False, source=pooling_source)
    g.add_source_item(SourceItem(
        'two_pooling_stages',
        'The reference-RNA preparations combine indexed PCR samples before SPRI cleanup. '
        'Final equimolar mixing uses separately quantified contributions after cleanup.',
        'Published Methods and Supplemental File 2, Option 2 and Quantification and validation. '
        'The paper does not enumerate every contribution to the final sequencing pool.',
    ))
    b.x=normalized_pool
    b.aliquot('loading','Allocate material from the quantified sequencing pool','Actualsequencingpoolaliquot','Untransferredsourcepurifiedindexedpool')
    phix=g.input('phix','Actualsource1%PhiX174DNAcontrolsequencinglibrary, concentration/volumeunassigned',K.MOLECULAR)
    mix=g.product('spiked_pool','Sequencing mixture with independent PhiX control; one library shown',K.MOLECULAR,state=b.x.state)
    g.react('spike','Sourcephysical1%PhiXcontroladdition tosequencingpreparation',S.GENERIC,((b.x,R.TEMPLATE),(phix,R.SPIKE_IN),b.cond('loading_buffer','Actualinstrumentloadingdilutionbuffer')),(mix,),changes_molecule=False);b.x=mix
    b.finish('library','SMART-3SEQselectedNextSeqreferenceRNApool','PublishedreferenceRNA NextSeq500R1=86/i7=6; first5R1basesUMI,next3G. Whole occupied primerlandings/TSjunctions andactualindices unassembled; LCM76/MiSeq169 not substituted.')
    g.add_source_item(SourceItem('source_scope','The1S whole source ordering has30terminalT after a33nttail (canonicalR2 minus itslastT); adding30T afterfullcanonicalR2 would introduceoneextraT.','Wholemodifiedsourcefixtures, no publicationerror asserted.'))
    g.cover_source_item(SourceCoverage('source_scope', 'modelled', 'first_primer'))
    g.cover_source_item(SourceCoverage('two_pooling_stages', 'modelled', 'mix_quantified_libraries'))
    g.declare_reviewed_scope((
        'source','first_primer','fragment_nt','frag_buffer','fragment','second_primer',
        'anneal_first','smartscribe','rt_inhib','tsrt_buffer','rt_first_copy','rt_ts','rt_heat_condition','rt_heat','pcr_stock','pcr_components','pcr',
        'other_indexed_pcr','pool','spri1_condition','spri1','respri_condition','respri','spri_elute_condition','spri_elute',
        'tapestation','qpcr','qpcr_probe','qpcr_forward','qpcr_reverse','qpcr_polymerase','measure_qpcr','other_quantified_library_stocks','mix_quantified_libraries','loading','phix','loading_buffer','spike','library_load','library',
    ), AUTHORITY)
    return g.require_publishable()

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('1S annealing uses the fragmentation mixture', g.steps['anneal_first'].inputs[0].material,
      'fragment_product')
    c('RT uses the primed mixture', g.steps['rt_first_copy'].inputs[0].material, 'anneal_first_product')
    c('OnlyoneSMARTScribeaddition',sum(any(p.material=='smartscribe'for p in step.inputs)for step in g.steps.values()),1)
    c('ActualPCRpool beforeSPRI',g.steps['spri1'].inputs[0].material,'pre_spri_pool')
    c('OtherindexedPCR contributespool',len(g.steps['pool'].inputs),2)
    c('PhysicalPhiXspike',g.steps['spike'].inputs[1].role,R.SPIKE_IN)
    c('NoextraTwholefirstprimer',FIRST,'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC'+'T'*30+'V')
    p=sources_root()/Path(__file__).resolve().parents[1].name/'gr.234807.118_supp_supp_gr.234807.118_Supplemental_File_2.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1101/gr.234807.118')):
        text=''.join(p.read_text().split())
        for name,seq in SOURCE_ORDERINGS.items():c('Wholeoriginalmodifiedordering '+name,seq in text,True)
    c('Source-qualified graph passes publication validation',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
