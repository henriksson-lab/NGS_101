"""Private2014DSB-specific TdT/biotin/S1 route, locally source-qualified."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, revcomp, feature
from endprep import dA_tail_only, dA_tailed_scene
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
class B:
    def __init__(self,title,authority,start,kind=K.BIOLOGICAL,*,source_id='source'):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input(source_id,start,kind,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source mixture including incomplete/unreacted/off-target classes; occupancy/recovery unassigned',reason=None,state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']=reason or 'Positive source operation; complete occupied molecular inputs/products and historical formulation unassembled, not a missing-information conclusion.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label):
        y=self.g.product(key+'_kept','Actual source retained physical fraction; yield/carryover unassigned',K.MOLECULAR,state=self.x.state);w=self.g.product(key+'_waste','Actual separated source workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Actual workup fraction excluded; no perfect specificity or molecular yield claim.');self.x=y
    def recover_gel_band(self, key, gel_label, band_label, extraction_label):
        g = self.g
        source = 'Published PMC4139894 section 3.5, library preparation'
        gel = g.input(key + '_matrix', gel_label, K.SELECTION, source=source)
        band = g.product(key + '_band', band_label, K.MOLECULAR, state=self.x.state)
        excluded = g.product(key + '_excluded', 'Excluded gel regions and fragments', K.WASTE)
        g.react(key + '_excise', f'Excise {band_label}', S.SELECTION,
                ((self.x, R.TEMPLATE), (gel, R.SELECTION)), (band, excluded),
                changes_molecule=False, source=source)
        g.discard(excluded, 'Gel regions outside the selected band.')
        extraction = g.input(key + '_extraction', extraction_label, K.SELECTION, source=source)
        eluate = g.product(key + '_kept', 'DNA eluate recovered from the excised region',
                           K.MOLECULAR, state=band.state)
        waste = g.product(key + '_extraction_waste', 'Residual gel and extraction fractions', K.WASTE)
        g.react(key, 'Extract the DNA from the excised gel region', S.CLEANUP,
                ((band, R.TEMPLATE), (extraction, R.SELECTION)), (eluate, waste),
                changes_molecule=False, source=source)
        g.discard(waste, 'Residual gel and excluded extraction material.')
        self.x = eluate

    def split(self,key,label,selected,remainder):
        y = self.g.product(key + '_selected', selected, K.MOLECULAR, state=self.x.state)
        r = self.g.product(key + '_remainder', remainder, K.MOLECULAR, state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r));self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder));self.x=y;return y

def adapted_fragment(tailed):
    scene = Scene()
    insert = tailed.strands['top'].segs[0]
    opposite = tailed.strands['bottom'].segs[0]
    scene.strand('adapted strand', (
        Segment('First adapter region', '[adapter region]', placeholder=True, inferred=True),
        insert,
        Segment('Second adapter region', '[adapter region]', placeholder=True, inferred=True),
    ), label='INFERRED — selected adapter-bearing fragment')
    scene.anneal('opposite strand', (opposite,), to='adapted strand',
                 pair=(opposite.name, insert.name))
    scene.note('adapted strand', 'Only the genomic interval is paired in this view. '
               'The adapter strands, joined positions and ends remain unresolved.')
    return scene

from illumina import TRUSEQ_READ1,P7
FW=TRUSEQ_READ1[:22]
RV=P7[:22]+'C'
LITERAL_TE_ML=200
AUTHORITY='Published2014PMC4139894main3.4DSB/common3.5/3.1/Fig1b/5/3.7; actualPDFp9 verified200mL/Fw/Rv. One original, not later2018chapter.'
def oligo(seq):
    s=Scene();s.strand('primer',[Segment('whole source primer',seq)]);return s

def negative_control_graph():
    control_source = 'Published DSB-seq Results §2.2, Figure 3 and Methods §3.4'
    b = B('Independent DSB-seq negative-label control', control_source,
          'Separate high-molecular-weight DNA for the negative-label control',
          K.MOLECULAR, source_id='control_dna')
    g = b.g
    b.op('control_tail','Source negative-label tailing: substituteTTP forbiotin16dUTP',S.TAILING,(b.stock('control_tdt','SourcecontrolTdT24000U',K.CATALYST,R.CATALYST),b.stock('control_dctp','Sourcecontrol0.5mMdCTP',K.MOLECULAR,R.STRUCTURAL),b.stock('control_ttp','SourceTTP substitutesbiotin16dUTP, exactsourceorderingretained',K.MOLECULAR,R.STRUCTURAL),b.cond('control_conditions','Source same3mlTdTbuffer37C30min exceptlabelsubstitution')),
       product='Unlabelled tailing mixture; complete end distribution remains unassigned')
    b.op('control_workup','Source negative-label selection/recovery control; exact downstream processing/quantification allocation unassembled',S.MAGIC,(b.stock('control_preparation','Actual source parallelworkup/selectionpreparation; internalstocks/fractionsunassembled',K.MOLECULAR,R.STRUCTURAL),),reason='Source Results §2.2 and Figure 3 define a negative control of labeling and selection. Its full workup and S1 allocation remain open.')
    measured = g.product('control_measured', 'Assayed negative-label recovery control', K.QC)
    g.react('control_measure', 'Quantify DNA recovered from the negative-label control',
            S.GENERIC, ((b.x, R.TEMPLATE),), (measured,), changes_molecule=False,
            source=control_source,
            reason='Figure 3 reports recovered DNA normalized to cell count. The assay stock is unassigned.')
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Independent analytical control.'))
    g.declare_reviewed_scope((
        'control_dna', 'control_tdt', 'control_dctp', 'control_ttp', 'control_conditions',
        'control_tail', 'control_preparation', 'control_workup', 'control_measure',
    ), control_source)
    return g


def protocol_graph():
    b=B('DSB-Seq2014 source-specific biotin/TdT preparation',AUTHORITY,'Source500ug preparedHCT116HMWgDNA; common3.1/3.2upstream extraction/ETOexposure outside graph',K.MOLECULAR);g=b.g
    b.op('tdt','Source500ugDNA/3mlRochebuffer/24000UTdT37C30min',S.TAILING,(b.stock('tdt_enzyme','SourceTdT24000U',K.CATALYST,R.CATALYST),b.stock('dctp','Source0.5mMdCTP tailing substrate',K.MOLECULAR,R.STRUCTURAL),b.stock('biotin_dutp','Source0.02mMBiotin16dUTP covalenttail label',K.MOLECULAR,R.STRUCTURAL),b.cond('tdt_conditions','Source3mlRocheTdTbuffer37C30min')),
       product='Source biotin-nucleotide-containing3tails plus unreactedDNA/freeNTPs; no quantitative DSB specificity/yield claim')
    b.op('tdt_stop','SourceEDTA20mM stop',S.QUENCHING,(b.cond('edta','Source20mMfinalEDTA'),))
    b.clean('tail_extract', 'Recover aqueous DNA after phenol/chloroform extraction')
    b.clean('tail_precipitate_first', 'Recover DNA in the first ammonium acetate/ethanol precipitation')
    b.clean('tail_clean', 'Repeat precipitation with 2 M ammonium acetate and ethanol, then resuspend in TE. '
            'The printed 200 mL resuspension volume remains unresolved.')
    b.op('sonicate','SourceBioruptor30x30smedium/30siceintervals to200–400bp',S.FRAGMENTATION,(b.cond('sonication','Source physical sonication conditions'),))
    bound=g.product('streptavidin_bound','Source kilobaseBINDER bead-retained preparation; exactbound/freeDNA classes unassigned',K.MOLECULAR);flow=g.product('streptavidin_unbound','Actual nonretained selection fraction; laterfateunassigned',K.MOLECULAR)
    g.react('capture','SourceDynabeadskilobaseBINDER streptavidin capture',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),b.stock('streptavidin_beads','Source streptavidin-coatedkilobaseBINDERbeads',K.SELECTION,R.SELECTION)),(bound,flow));g.mark_terminal(Terminal(flow.id,Disposition.UNRESOLVED,'Nonretained fraction not implicitly sequenced.'));b.x=bound
    b.clean('capture_wash','Source4washes50degrees+4RT with10mMTrispH7.5/1mMEDTA/2MNaCl')
    b.op('release', 'Heat the bead preparation to release captured DNA',
         S.THERMAL_TREATMENT,
         (b.cond('release_buffer', '10 mM Tris pH 7.5, 1 mM EDTA, 1 M NaCl and '
                 '2 M β-mercaptoethanol, 75 °C for 4 h'),),
         product='Released DNA with terminal biotin tails and possible residual bead-associated '
                 'material; recovery unassigned')
    b.clean('release_clean', 'Purify released DNA with QIAquick before removing biotin tails')
    b.op('s1','Source30US1nuclease/110ulrecommendedbuffer37C30min',S.DIGESTION,(b.stock('s1_enzyme','SourceFermentasS1nuclease30U',K.CATALYST,R.CATALYST),b.cond('s1_conditions','Source110ulrecommendedbuffer37C30min')),product='Source tail-removal DNA classes plus remaining/incompletelycleaved/damagedDNA and tailfragments; exact molecular ends unassembled')
    b.clean('s1_clean','SourceQIAquickPCRpurification afterS1')
    g.declare_reviewed_scope((
        'source', 'tdt_enzyme', 'dctp', 'biotin_dutp', 'tdt_conditions', 'tdt', 'edta',
        'tdt_stop', 'tail_extract_condition', 'tail_extract', 'tail_precipitate_first_condition',
        'tail_precipitate_first', 'tail_clean_condition', 'tail_clean', 'sonication', 'sonicate',
        'streptavidin_beads', 'capture', 'capture_wash_condition', 'capture_wash',
        'release_buffer', 'release', 'release_clean_condition', 'release_clean',
        's1_enzyme', 's1_conditions', 's1', 's1_clean_condition', 's1_clean',
    ), 'Published PMC4139894 Methods §3.4 and Figure 1b, DSB label and recovery. '
       'The precursor reference is a tagging and enrichment precedent. The local paper '
       'specifies these DSB steps, including release and S1 tail removal.')
    body = Construct([Segment('Unknown duplex insert', 'XXXX', placeholder=True,
                              note='Schematic region; sequence and length unassigned')])
    blunt = Scene.duplex(tuple(body), label='Selected blunt end-repaired duplex', mod5='p', mod3='OH')
    blunt.strands['top'].mod5 = 'p'
    blunt.strands['top'].mod3 = 'OH'
    b.op('end_repair','Local source3.5 EpicentreENDRepair45minRT',S.END_REPAIR,(b.stock('end_enzymes','Source1ulT4DNApolymerase+T4PNK mix',K.CATALYST,R.CATALYST),b.stock('end_dntps','Source0.25mMeachdNTP structuralpool',K.MOLECULAR,R.STRUCTURAL),b.stock('end_atp','Source1mMATP',K.MOLECULAR,R.STRUCTURAL),b.cond('end_buffer','Source33mMTrisacetate/66mMpotassiumacetate/10mMmagnesiumacetate/.5mMDTT')),
         state=blunt, product='Selected blunt end-repaired DNA and other reaction material')
    b.clean('end_clean','Source purification afterend-repair; exactinternalworkupunassembled')
    b.op('a_tail','Source15UKlenowexo-minus/.2mMdATP37C30min',S.TAILING,(b.stock('klenow','Source15UKlenowexo-minus',K.CATALYST,R.CATALYST),b.stock('datp','Source.2mMdATP covalentsubstrate',K.MOLECULAR,R.STRUCTURAL),b.cond('atail_conditions','Source37C30min')),product='Source dA-tailed DNA mixture; incomplete and unreacted molecules may remain',
         state=dA_tailed_scene(
             dA_tail_only(body, top_five_prime_phosphate=True, bottom_five_prime_phosphate=True),
             'Selected dA-tailed duplex'))
    adapter_view = Scene()
    adapter_view.strand("historical Illumina adapter", [
        Segment("adapter reagent", "[stock strands and ends unresolved]", placeholder=True),
    ])
    ligation_source = 'Published PMC4139894 §3.5, Template Preparation for Sequencing Analysis'
    adapter = b.stock('adapters', '0.1 µL historical Illumina adaptor oligo mix',
                      K.ADAPTER, R.STRUCTURAL, state=adapter_view, source=ligation_source)
    ligase = b.stock('ligase', '1000 U T4 DNA ligase', source=ligation_source)
    incubation = b.cond('ligation_conditions', 'Room-temperature ligation for 30 minutes')
    geometry = AdapterLigationGeometry.unavailable(
        'The recovered blunt DNA receives a protruding 3′ dA before ligation. '
        'The reported Illumina stock, strand orders and occupied joins remain open.',
        b.x.state, adapter_view)
    b.op('adapter_ligate', 'Ligate Illumina adaptors to the A-tailed DNA', S.LIGATION,
         (adapter, ligase, incubation), geometry=geometry, state=adapted_fragment(b.x.state))
    b.clean('postligation','SourceQIAquickPCRpurification')
    b.recover_gel_band('pre_pcr_gel', '2% Invitrogen E-Gel', 'the 200–400 bp region',
                       'QIAGEN MinElute Gel Extraction Kit; recovered in 12 µL')
    stock=g.input('pcr_stock','Sourceprepared18cyclePCRstock, exactquantitiesunassembled',K.MOLECULAR);f=g.product('fw','SourcewholeFw',K.OLIGO,state=oligo(FW));r=g.product('rv','SourcewholeRv23nt',K.OLIGO,state=oligo(RV));nts=g.product('pcr_nts','SamepreparedPCR nucleotidecomponent',K.MOLECULAR);enzyme=g.product('pcr_enzyme','SamePCR enzymecomponent, identityunassembled',K.CATALYST);buf=g.product('pcr_buffer','SamepreparedPCRconditions',K.CONDITION)
    g.react('pcr_components','Same source preparedPCRstockcomponents, not freshduplicateadditions',S.GENERIC,((stock,R.TEMPLATE),),(f,r,nts,enzyme,buf),changes_molecule=False)
    amplified = Scene.duplex((
        Segment('Forward-primer-derived end', FW, inferred=True),
        Segment('Unassigned amplified interval', 'XXXX', placeholder=True),
        Segment('Reverse-primer-derived complement', revcomp(RV), inferred=True),
    ), label='INFERRED — selected product of both source PCR primers')
    amplified.note('top', 'The primer-derived ends bound one product class. '
                   'Adapter landings and the intervening sequence remain open.')
    b.op('pcr','Source18cycles98C30s/65C30s/72C30s',S.PCR,((f,R.STRUCTURAL),(r,R.STRUCTURAL),(nts,R.STRUCTURAL),(enzyme,R.CATALYST),(buf,R.CONDITION)),geometry=PCRGeometry.unavailable(b.x.state,reason='Wholehistoricaladapter/occupiedprimerlanding/completeDNAproducts unassembled; actualsourcewholeFW/RV retained.'), state=amplified)
    b.recover_gel_band('post_pcr_gel', '2.5% agarose gel', 'the 220–500 bp region',
                       'QIAGEN gel extraction kit')
    b.split('load_aliquot','Sourceclusterloadingallocation, exactamountunassigned','ActualGenomeAnalyzerloadingaliquot','Untransferredsourcepurifiedlibrarystock, fateunassigned')
    lib = g.product('library', 'Selected purified DSB-seq library for cluster generation',
                    K.LIBRARY, state=b.x.state)
    g.react('load', 'Submit the recovered library aliquot for Genome Analyzer cluster generation',
            S.GENERIC, ((b.x, R.TEMPLATE),), (lib,), changes_molecule=False,
            source='Published Methods §3.5, Template Preparation for Sequencing Analysis')
    g.declare_reviewed_scope(
        ('end_repair', 'end_enzymes', 'end_dntps', 'end_atp', 'end_buffer',
         'end_clean', 'end_clean_condition', 'a_tail', 'klenow', 'datp',
         'atail_conditions', 'adapter_ligate', 'adapters', 'ligase', 'ligation_conditions',
         'postligation', 'postligation_condition', 'pre_pcr_gel', 'pre_pcr_gel_matrix',
         'pre_pcr_gel_excise', 'pre_pcr_gel_extraction', 'pcr_stock', 'pcr_components', 'pcr',
         'post_pcr_gel', 'post_pcr_gel_matrix', 'post_pcr_gel_excise',
         'post_pcr_gel_extraction', 'load_aliquot', 'load', lib.id),
        'JATS PMC4139894 §3.5, Template Preparation for Sequencing Analysis. '
        'The stock classes, named PCR primers and excised bands are source-scoped. '
        'Complete sequence, occupied adapter and PCR contacts remain open.')
    g.sequence(lib, SequencingPlan(
        acquisition='unspecified',
        limitation='The published Methods specify Illumina Genome Analyzer sequencing and '
                   'alignment of 36-base reads to hg19. The analysis removes redundant reads. '
                   'Figure 5 reports tag densities across gene regions. The S1 workup '
                   'removes the biotinylated tail before library construction, so the '
                   'published analysis supports enrichment profiles from the recovered '
                   'fragments. The deposited layout, instrument cycles, primer contacts '
                   'and index roles remain open.'))
    g.add_source_item(SourceItem(
        'source_discrepancy', 'Unresolved values in the source DSB preparation',
        'Methods §3.4 prints 200 mL for TE resuspension. Methods §3.1 reports 20 '
        'minutes of exposure and Figure 5 reports 5 minutes. The intended volume '
        'and exposure of the sequenced preparation remain open.',
    ))
    g.add_source_item(SourceItem(
        'native_library_ends', 'Historical Illumina adapter and native acquisition',
        'Methods §§3.5 and 3.7 give the PCR primer orders and mapped read length. '
        'Historical adapter stock, the occupied PCR and sequencing-primer contacts, '
        'and the instrument recipe remain open.',
    ))
    return g

PAGE_FILE = 'dsb-seq.html'


def render_page():
    from chemdraw import MolecularState, Workflow, panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    import seqprimers as sp

    graph = protocol_graph()
    title = 'DSB-seq library preparation'
    blunt = graph.materials['end_clean_kept']
    route = Workflow(MolecularState('Blunt duplex recovered after end repair',
                                    tuple(blunt.state.rows())), track_graph=False)
    for key, name, note in (
        ('a_tail_product', 'A-tail the polished fragment',
         'Each 3′ end carries a protruding dA.'),
        ('adapter_ligate_product', 'Ligate the historical adapters',
         'The genomic duplex carries the adapter regions. Their exact contacts remain open.'),
        ('pre_pcr_gel_kept', 'Select the adapter-bearing fragments',
         'Fragments around 200–400 bp provide the input to amplification.'),
        ('pcr_product', 'Copy the selected fragments with the two reported primers',
         'The copied ends include the ordered primer sequences.'),
        ('post_pcr_gel_kept', 'Recover the final library band',
         'The 220–500 bp PCR products supply the sequencing aliquot.'),
    ):
        route.react(name, graph.materials[key].state.rows(), name=name, note=note)
    return "\n".join((
        head(title),
        '<main class="wrap"><h1>' + title + '</h1>',
        '<p><a href="01_dsb-seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(
            (sp.read_spec('Sequencing output', '36 aligned bases', 'Recovered human genomic '
                          'sequence for break-associated enrichment profiles.', 'include'),),
            graph.sequencing['library'].limitation),
        panel(graph.materials['library'].state.rows(), cls='long',
              caption='INFERRED — the printed PCR primer-derived ends bound '
                      'a selected product; native historical adapter strands '
                      'and precursor contacts remain open.'),
        info('Methods §3.4 prints 200 mL for TE resuspension. The intended volume remains open. '
             'Methods §3.1 reports 20 minutes of etoposide exposure, and Figure 5 reports 5 minutes. '
             'The exposure applicable to the selected library remains open.'),
        '<h2>From the recovered DNA to the selected library</h2>',
        workflow_panel(route),
        '<details><summary>Full DSB preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Independent negative-label recovery control</summary>',
        workflow_panel(workflow_from_protocol_graph(negative_control_graph(), 'control_measured'),
                       reference=True),
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Biotintailing precedesphysicalshear',g.steps['sonicate'].inputs[0].material,'tail_clean_kept')
    c('S1usesreleasedpurifiedDNA',g.steps['s1'].inputs[0].material,'release_clean_kept')
    c('LibraryrepairfollowsS1',g.steps['end_repair'].inputs[0].material,'s1_clean_kept')
    c('PCRusesactualselectedband',g.steps['pcr'].inputs[0].material,'pre_pcr_gel_kept')
    control = negative_control_graph()
    c('ControlisactualindependentDNA',control.steps['control_tail'].inputs[0].material,'control_dna')
    c('Controlisnotproductionreads',control.terminals['control_measured'].disposition,Disposition.QC)
    c('Sourceunitnotnormalized',LITERAL_TE_ML,200)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'ijms150713111_PMC4139894.xml.txt'
    if have(c,Source(p,'https://doi.org/10.3390/ijms150713111')):
        t=''.join(p.read_text().split());c('ActualwholeFwtranscription',FW in t,True);c('ActualwholeRvtranscription',RV in t,True);c('Sourcebiotin/S1inventory','Biotin-16-dUTP'in t and '30UofS1'in t,True);c('Literal200mLsource','200mLofTEbuffer'in t,True)
    c('Privatepartial remainsunready',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
