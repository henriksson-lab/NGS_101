"""Private S1-END-seq associated-AM frontend and source outline; not complete END recipe."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, complement_segments, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from endprep import blunt_duplex_scene
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,DepositedReadLayout,DetailView,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from page import head, info

END_FINISH = 'Canela et al. 2016, END-seq Methods (PMC6299834), library finishing paragraph'
WONG_FINISH = 'Wong et al. 2021, END-seq, Table 1 and §3.5, cited by PMC9547894'
S1_METHODS = 'Associated PMC9547894, END-seq, S1-END-seq and P1-END-seq, line 205'
END_PREP = 'Canela et al. 2016, END-seq Methods (PMC6299834), Figure 1A and library preparation'
RKO_SAMPLE = 'GSE204808, GSM6180989 extraction protocol and SRR19364489 archive metadata'
RKO_RUN = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR19364489&rettype=full&retmode=xml'
class B:
    def __init__(self,title,authority,start):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,K.MOLECULAR,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source copresent reaction mixture; incomplete/unreacted classes and carryover unassigned',*,state=None,source=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state,source=source);kw={}
        if kind==S.MAGIC:kw['reason']='Positive source operation; historical component formulation/whole molecular products unassembled, not source absence.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),source=source,**kw);self.x=y;return y
    def split(self,key,label,branches):
        yy=tuple(self.g.product(key+'_'+name,txt,K.MOLECULAR,state=self.x.state)for name,txt,disp in branches);self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),yy)
        for y,(_,txt,disp)in zip(yy,branches):
            if disp is not None:self.g.mark_terminal(Terminal(y.id,disp,txt))
        self.x=yy[0];return yy
    def clean(self,key,label):
        y=self.g.product(key+'_kept','Source retained physical fraction; recovery/carryover unassigned',K.MOLECULAR);w=self.g.product(key+'_waste','Actual separated wash/workup fraction',K.WASTE);self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Source separated workup; no perfect specificity/yield.');self.x=y
    def capture(self,key,label,inputs,*,state=None):
        y=self.g.product(key+'_bound','Source bead/membrane bound mixture; purity unassigned',K.MOLECULAR,state=state);u=self.g.product(key+'_unbound','Unretained physical capture fraction',K.MOLECULAR);self.g.react(key,label,S.AFFINITY_CAPTURE,((self.x,R.TEMPLATE),)+tuple(inputs),(y,u));self.g.mark_terminal(Terminal(u.id,Disposition.UNRESOLVED,'No later recovery assigned.'));self.x=y
from illumina import TRUSEQ_READ1,NEBNEXT_ARM_READ2
AD1_PREFIX=revcomp(TRUSEQ_READ1)[1:-1]
AD1_LOOP='UUTUTUU'
AD1=AD1_PREFIX+AD1_LOOP+TRUSEQ_READ1
AD2='GATCGGAAGAGCACACGTC'+'U'*8+'AGACGTGTGCTCTTCCGATCT'
RAW1='5P-'+AD1_PREFIX+'UU[Biotin-dT]U[Biotin-dT]UU'+TRUSEQ_READ1[:-1]+'*'+TRUSEQ_READ1[-1]
RAW2='5P-'+AD2[:-1]+'*'+AD2[-1]
SOURCE_OLIGO_EXCEPTIONS={'adapter1':'AssociatedAM originalKeyResources821 whole modified ordering read directly inJATS: 5P GATCGGAAGAGCGTCGTGTAGGGAAAGAGTG UU[Biotin-dT]U[Biotin-dT]UU ACACTCTTTCCCTACACGACGCTCTTCCGATC* T. Text matcher fragments Biotin-dT notation. Local normalized-original whole modified pattern plus actual model polymer fixture retain every fixed base/dU/biotinT/PS, no U-to-N/T substitution.'}
def inventory(n):
    s=Scene()
    if n==1:
        segs=[Segment('prefix',AD1_PREFIX),Segment('dU2','UU',note='Source deoxyuridines'),Segment('biotin_T1','T',note='SourcebiotindT'),Segment('dU1','U',note='Sourcedeoxyuridine'),Segment('biotin_T2','T',note='SourcebiotindT'),Segment('dU2b','UU',note='Sourcedeoxyuridines'),Segment('suffix',TRUSEQ_READ1)]
    else:segs=[Segment('prefix',AD2[:19]),Segment('dU8','U'*8,note='Source8deoxyuridines'),Segment('suffix',AD2[27:])]
    s.strand('ordering',segs,mod5='P',mod3='OH; sourcephosphorothioatefinalinternucleotidebond');return s
def inferred_stem(n):
    sequence, prefix = (AD1, AD1_PREFIX) if n==1 else (AD2, AD2[:19])
    paired_suffix = sequence[-len(prefix)-1:-1]
    scene = Scene()
    scene.strand('5′ window', [Segment('5′ arm',prefix,inferred=True)], mod5='phosphate')
    scene.anneal('3′ window', [Segment('3′ arm',paired_suffix,inferred=True),
                 Segment('terminal thymidine',sequence[-1],inferred=True)],
                 to='5′ window',pair=('3′ arm','5′ arm'),mod3='OH')
    scene.note('5′ window','INFERRED — terminal windows of one possible fold of the single ordered strand.')
    scene.overhang('3′ window','terminal thymidine',polarity='3-prime')
    return scene


def hairpin_contact(substrate, number):
    stem = inferred_stem(number)
    recipient, = substrate.overhangs
    donor, = stem.overhangs
    return AdapterLigationGeometry.known(
        'cohesive', substrate, stem, contact_pairs=((donor, recipient),),
        statement='INFERRED — the ordered hairpin 3′ dT pairs the 3′ dA described '
                  'by the cited END-seq route. Native ligation occupancy remains open.')


def retained_ends(insert, *, second='unassigned'):
    first = inferred_stem(1)
    first_p, = first.strands['5′ window'].segs
    first_arm, first_t = first.strands['3′ window'].segs
    second_stem = inferred_stem(2)
    second_p, = second_stem.strands['5′ window'].segs
    second_arm, second_t = second_stem.strands['3′ window'].segs
    top = [insert, Segment('Captured end dA', 'A', inferred=True), first_p]
    original_bottom, = complement_segments([insert])
    bottom = [first_arm, first_t, original_bottom]
    if second in ('tailed', 'ligated', 'opened'):
        bottom.append(Segment('Opposite 3′ dA', 'A', inferred=True))
    if second in ('ligated', 'opened'):
        top[:0] = [second_arm, second_t]
        bottom.append(second_p)
    scene = Scene()
    scene.strand('top', top, label='INFERRED — selected adapter-bearing DNA')
    scene.anneal('bottom', bottom, to='top', pair=(original_bottom.name, insert.name))
    if second == 'tailed':
        scene.overhang('bottom', 'Opposite 3′ dA', polarity='3-prime', owner='substrate')
    if second == 'opened':
        scene.note('top', 'USER opens the two omitted dU loops. The displayed terminal stem '
                   'and junction intervals remain in this inferred product class.')
    else:
        scene.note('top', 'Terminal windows only. Adapter 1 remains attached across shearing '
                   'and capture. Its two stems connect through the omitted biotinylated loop.')
    if second == 'ligated':
        scene.note('bottom', 'Adapter 2 has a separate omitted dU loop at the other end.')
    return scene
def protocol_graph():
    b = B('S1-END-seq RKO replicate 1', S1_METHODS,
          'Untreated human RKO cells, GSM6180989');g=b.g
    b.op('embed','Embed cells in source 1% agarose plugs',S.GENERIC,(b.stock('agarose','Sourceagarosephysicalmatrix',K.MOLECULAR,R.STRUCTURAL),),product='Sourceagaroseembeddedcells; exactplugnumber/allocationunassembled')
    b.op('proteinase','SourcePK1h50Cthen7h37C',S.DEPROTEINIZATION,(b.stock('pk','SourceProteinaseK'),b.cond('pk_conditions','Source50C/37C programme, otherhistoricalstockdetailsunassembled')))
    b.clean('pk_wash','Source1xWB/3xTE,15mineachretainplugs')
    b.op('rna_digest','SourceRNaseA1h37C',S.DIGESTION,(b.stock('rnase','SourceRNaseA'),))
    b.clean('rna_wash','Source3xWB/EB/2xS1buffer,15mineach;retainplugs')
    b.split('plug_allocation','Selectedplugcomponent; actualplugcount/cohortunassigned',[('selected','One selectedsourceplugcomponentfor100ulS1reaction',None),('others','Otherpossibleplug/samplematerial; allocation/fateunassembled',Disposition.UNRESOLVED)])
    b.op('s1_digest','Source200US1/100ulS1buffer37C30min perplug; NOT1.8UneuronalSSBrecipe',S.DIGESTION,(b.stock('s1','SourceThermoFisherS1nuclease200U'),b.cond('s1_buffer','40mMsodiumacetatepH4.5/300mMNaCl/2mMZnSO4')),product='SourceS1cleavedDNAstructuralclassesandunreacted/offtargetDNAcopresentinplug; no100percentspecificity')
    b.op('edta','Source10mMEDTAfinal terminatesS1',S.QUENCHING,(b.cond('edta_stock','SourceEDTA10mMfinal'),))
    genomic_segment = Segment('Representative genomic interval in plug', 'N' * 24, placeholder=True)
    blunt = blunt_duplex_scene(Construct([genomic_segment]),
                               label='INFERRED blunt recipient interval in the plug')
    b.op('end_polish', 'INFERRED — blunt the selected end in the plug', S.END_REPAIR,
         (b.stock('end_repair_catalyst', 'End-polishing enzymes from the cited END-seq route',
                  source=END_PREP, inferred=True),), state=blunt, source=END_PREP)
    tailed = Scene()
    tailed.strand('top', [genomic_segment, Segment('3′ dA', 'A', inferred=True)],
                  label='INFERRED selected ligating end')
    complement = complement_segments([genomic_segment])
    tailed.anneal('bottom', complement, to='top',
                  pair=(complement[0].name, genomic_segment.name))
    tailed.overhang('top', '3′ dA', polarity='3-prime', owner='substrate')
    b.op('end_frontend', 'INFERRED — add a 3′ dA at the selected end', S.TAILING,
         (b.stock('end_tail_catalyst', 'End-tailing enzyme from the cited END-seq route',
                  source=END_PREP, inferred=True),), state=tailed, source=END_PREP)
    # Both source whole-ordering inventories are supplied once; do not infer wholefold/endstate fromthisinventory.
    a1=g.input('adapter1','SourceKeyResourcesENDadapter1'+RAW1,K.ADAPTER,state=inventory(1),chemical_state={'source_ordering':RAW1,'dU_not_T':True,'biotin_dT_count':2,'PS':'finalbond'})
    a2=g.input('adapter2','SourceKeyResourcesENDadapter2'+RAW2,K.ADAPTER,state=inventory(2),chemical_state={'source_ordering':RAW2,'dU_not_T':True,'PS':'finalbond'})
    for number,adapter in ((1,a1),(2,a2)):
        g.annotate(DetailView(adapter.id,'INFERRED — terminal stem of adapter '+str(number),
                              'Checked pairing of the ordered terminal arms in a possible fold.',
                              state=inferred_stem(number)))
    l1 = g.input('ligase1', 'First hairpin ligation catalyst, native stock unassigned',
                 K.CATALYST, source=END_PREP, inferred=True)
    l2 = g.input('ligase2', 'Second hairpin ligation catalyst, native stock unassigned',
                 K.CATALYST, source=END_PREP, inferred=True)
    captured_end = retained_ends(genomic_segment)
    b.op('ligation1', 'INFERRED — attach the biotinylated hairpin at the selected end',
         S.LIGATION, ((a1,R.STRUCTURAL),(l1,R.CATALYST)), hairpin_contact(b.x.state, 1),
         state=captured_end)
    b.op('sonicate', 'Shear DNA after attaching the biotinylated adapter', S.FRAGMENTATION,
         (b.cond('sonicator','Historical END-seq sonication conditions unresolved'),),
         state=captured_end, product='Sheared DNA including the biotin-adapted fragment class')
    b.capture('streptavidin', 'Recover the biotin-adapted DNA on streptavidin beads',
              (b.stock('beads','Streptavidin magnetic beads',K.SELECTION,R.SELECTION),),
              state=b.x.state)
    repaired = retained_ends(genomic_segment, second='blunt')
    repaired.note('bottom', 'The inferred polished end opposite the captured adapter is blunt.')
    b.op('repair_sheared_end', 'INFERRED — polish the sheared end after capture', S.END_REPAIR,
         (b.stock('sheared_end_repair', 'Cited END-seq uses T4 DNA polymerase, Klenow and T4 PNK',
                  source=END_PREP, inferred=True),), state=repaired, source=END_PREP)
    opposite_tailed = retained_ends(genomic_segment, second='tailed')
    b.op('tail_sheared_end', 'INFERRED — add a 3′ dA at the sheared end', S.TAILING,
         (b.stock('sheared_end_tail', 'Cited END-seq uses Klenow exo-minus',
                  source=END_PREP, inferred=True),), state=opposite_tailed, source=END_PREP)
    b.op('ligation2', 'INFERRED — attach the second hairpin at the opposite end',
         S.LIGATION, ((a2,R.STRUCTURAL),(l2,R.CATALYST)), hairpin_contact(b.x.state, 2),
         state=retained_ends(genomic_segment, second='ligated'))
    opened = retained_ends(genomic_segment, second='opened')
    early_mix = b.stock('end_user_ready_mix','KAPA HiFi HotStart ReadyMix present during USER in the Wong reference',
                        source=WONG_FINISH,inferred=True)
    b.op('open_hairpins','INFERRED — open both dU-bearing hairpins with USER',
         S.DIGESTION, (b.stock('user','USER enzyme named in original END-seq'),early_mix),
         product='Selected hairpin-opened DNA and reaction companions',
         state=opened,source=END_FINISH)
    forward = g.input('end_p5', 'TruSeq P5-side primer family from the cited END-seq reference',
                      K.OLIGO, source=WONG_FINISH, inferred=True)
    reverse = g.input('end_p7', 'TruSeq P7-side primer family from the cited END-seq reference',
                      K.OLIGO, source=WONG_FINISH, inferred=True)
    amplified = Scene.duplex([
        Segment('Fixed AD1-side interval in a completed END-seq copy',
                a1.state.strands['ordering'].segs[-1].top, inferred=True),
        Segment('Unassigned region spanning the copied AD1 junction', 'N' * 8, placeholder=True),
        genomic_segment,
        Segment('Primer-completed arm B', 'N' * 8, placeholder=True),
    ], label='INFERRED — completed END-seq molecule with a retained AD1-side interval')
    amplified.note('top', 'The represented interval follows the cited adapter and primer families. '
                   'The printed index windows and selected study orders remain unassigned.')
    b.op('end_finish','INFERRED — amplify the hairpin-opened DNA with TruSeq primers',
         S.PCR, ((forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),
                 b.stock('end_pcr_polymerase','Additional KAPA HiFi HotStart ReadyMix in the Wong PCR reference',
                         source=WONG_FINISH,inferred=True),
                 b.cond('end_pcr_program', 'Original END-seq reference: 16 amplification cycles; '
                        'study program unassigned')),
         geometry=PCRGeometry.unavailable(opened,reason='The source delegates to END-seq, which '
             'amplifies after USER opening. Wong Table 1 supplies the related primer families and their fixed arms. '
             'Native contacts, the printed P5 window width and the study index remain open.'),
         state=amplified,source=END_FINISH)
    library_input = b.x
    retained = g.product('quantified_stock', 'Library stock retained for sequencing',
                         K.MOLECULAR, state=library_input.state)
    aliquot = g.product('quantification_aliquot', 'KAPA library quantification aliquot',
                        K.QC, state=library_input.state)
    g.react('allocate_quantification', 'Reserve a separate library aliquot for quantification',
            S.SPLIT, ((library_input, R.TEMPLATE),), (retained, aliquot),
            changes_molecule=False, source=RKO_SAMPLE)
    kapa = g.input('quantification_kit', 'KAPA Library Quantification Kit',
                   K.CONDITION, source=RKO_SAMPLE)
    result = g.product('library_quantification', 'Measured library concentration', K.QC)
    g.react('quantify', 'Measure the analytical aliquot with KAPA',
            S.GENERIC, ((aliquot, R.TEMPLATE), (kapa, R.CONDITION)), (result,),
            changes_molecule=False, source=RKO_SAMPLE)
    g.mark_terminal(Terminal(result.id, Disposition.QC, 'Independent analytical material.'))
    b.x = retained
    b.split('loading_split', 'Select library for loading',
            [('aliquot', 'Selected library loading aliquot', None),
             ('remainder', 'Untransferred library stock', Disposition.UNRESOLVED)])
    lib = g.product('library', 'Library submitted for the RKO sequencing run',
                    K.LIBRARY, state=b.x.state)
    g.react('loading_boundary', 'Submit the selected library to the NextSeq 550',
            S.GENERIC, ((b.x, R.TEMPLATE),), (lib,), changes_molecule=False, source=RKO_SAMPLE)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1',),
        read_lengths={'Read 1': 75},
        deposited_reads=(DepositedReadLayout('SRR19364489', (('Read 1', 75),), RKO_RUN),),
        limitation='GSM6180989 and SRR19364489 identify the selected untreated RKO run as '
                   'single-end NextSeq 550. The archive contains 45,188,415 reads of 75 bases. '
                   'The associated manuscript separately '
                   'reports a 150-base paired-end kit on an instrument printed as “MiSeq 200”. '
                   'No index stream was deposited. Instrument index acquisition and native '
                   'sequencing contacts remain open.'))
    g.declare_reviewed_scope(
        ('source', 'allocate_quantification', kapa.id, 'quantify',
         'loading_split', 'loading_boundary', lib.id), RKO_SAMPLE)
    g.declare_reviewed_scope(
        ('embed', 'agarose', 'proteinase', 'pk', 'pk_conditions', 'pk_wash',
         'pk_wash_condition', 'rna_digest', 'rnase', 'rna_wash', 'rna_wash_condition',
         'plug_allocation', 's1_digest', 's1', 's1_buffer', 'edta', 'edta_stock'), S1_METHODS)
    g.declare_reviewed_scope(
         ('end_repair_catalyst', 'end_polish', 'end_tail_catalyst', 'end_frontend',
          'ligase1', 'ligase2', 'repair_sheared_end', 'sheared_end_repair',
          'tail_sheared_end', 'sheared_end_tail',
         'beads', 'streptavidin', 'sonicator', 'sonicate'), END_PREP)
    g.declare_reviewed_scope(
        ('adapter1', 'adapter2', 'ligation1', 'ligation2'),
        'Associated PMC9547894 Figure 1A and Key Resources, lines 821 and 823')
    g.declare_reviewed_scope(('open_hairpins', 'user', 'end_finish', 'end_pcr_program'), END_FINISH)
    g.declare_reviewed_scope((forward.id, reverse.id, 'end_user_ready_mix', 'end_pcr_polymerase'),
                             WONG_FINISH + '; inferred named master-mix contributions from the reference')
    g.add_source_item(SourceItem(
        'pending', 'Native adapter junctions, historical kit allocations and occupied primer sites',
        'The cited END-seq route supplies the inferred regional end classes. The exact study '
        'incorporation and sequencing-primer geometry remain open.'))
    return g
PAGE_FILE = 's1-end-seq.html'
PREVIEW_TITLE = 'S1-END-seq library finishing'


def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    terminal, = graph.sequencing
    recovered = graph.materials['end_polish_product']
    workflow = Workflow(MolecularState('Inferred blunt recipient end after S1 cleavage and polishing',
                                       tuple(recovered.state.rows())),track_graph=False)
    for material, title in (
        ('end_frontend_product','INFERRED — add a 3′ dA to the selected end'),
        ('streptavidin_bound','Attach the first hairpin and recover biotin-bearing fragments after shearing'),
        ('tail_sheared_end_product','INFERRED — polish and tail the opposite sheared end'),
        ('ligation2_product','INFERRED — attach the second hairpin'),
        ('open_hairpins_product','Open both dU-bearing loops with USER'),
        (terminal,'INFERRED — amplify and recover the library for Read 1'),
    ):
        workflow.react(title,graph.materials[material].state.rows())
    return "\n".join((
        head(PREVIEW_TITLE),
        '<main class="wrap"><h1>' + PREVIEW_TITLE + '</h1>',
        '<p><a href="01_s1-end-seq.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        '<p>Read 1 maps the processed end of the captured fragment to the human genome reference. '
        'The selected RKO run deposited one 75-base read per spot.</p>',
        info(graph.sequencing[terminal].limitation),
        panel(graph.materials['end_finish_product'].state.rows(),
              caption='INFERRED — selected END-seq copy with the fixed AD1-side interval'),
        '<h2>From the selected DNA end to the sequenced library</h2>',
        workflow_panel(workflow),
        '<details><summary>Read 1 and the selected RKO sequencing run</summary>',
        read_spec_table((read_spec('Read 1', 75, 'Map the captured end to the human genome.',
                                   'include'),),
                        'SRR19364489 deposited one fixed 75-base read per spot on the NextSeq 550.'),
        '</details>',
        '<details><summary>Full S1 and END-seq preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, terminal)), '</details>',
        '<details><summary>Conditional adapter folds</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    import re
    c=Check();g=protocol_graph();c('PKbeforeRNase',g.steps['rna_digest'].inputs[0].material,'pk_wash_kept');c('S1washbeforecleavage',g.steps['s1_digest'].inputs[0].material,'plug_allocation_selected');c('EDTAquenchesS1',g.steps['edta'].inputs[0].material,'s1_digest_product');c('Adapterbeforefragment',g.steps['sonicate'].inputs[0].material,'ligation1_product');c('Captureafterfragment',g.steps['streptavidin'].inputs[0].material,'sonicate_product');c('Unretainedcaptureopen',g.terminals['streptavidin_unbound'].disposition,Disposition.UNRESOLVED)
    c('Adapter1actualwholepolymer', ''.join(x.top for x in inventory(1).strands['ordering'].segs),'GATCGGAAGAGCGTCGTGTAGGGAAAGAGTGUUTUTUUACACTCTTTCCCTACACGACGCTCTTCCGATCT');c('Adapter2actualwholepolymer',''.join(x.top for x in inventory(2).strands['ordering'].segs),'GATCGGAAGAGCACACGTCUUUUUUUUAGACGTGTGCTCTTCCGATCT');c('UinventorynotN',AD1.count('U'),5)
    c('First ligation follows selected-end tailing', g.steps['ligation1'].inputs[0].material,
      'end_frontend_product')
    c('Second ligation follows tailing at the sheared end', g.steps['ligation2'].inputs[0].material,
      'tail_sheared_end_product')
    for key in ('ligation1', 'ligation2'):
        c(key + ' regional dA:dT contact pairs', g.steps[key].geometry.cohesive_end_compatibility(), True)
    c('RKO single-end read length', g.sequencing['library'].read_lengths, {'Read 1': 75})
    c('Quantification takes the analytical aliquot', g.steps['quantify'].inputs[0].material,
      'quantification_aliquot')
    c('Loading draws from the retained stock', g.steps['loading_split'].inputs[0].material,
      'quantified_stock')
    c('Wong reference keeps the USER and PCR master-mix additions distinct',
      ('end_user_ready_mix' in tuple(port.material for port in g.steps['open_hairpins'].inputs),
       'end_pcr_polymerase' in tuple(port.material for port in g.steps['end_finish'].inputs)),
      (True,True))
    p=sources_root()/Path(__file__).resolve().parents[1].name/'j.molcel.2022.08.007_PMC9547894.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1016/j.molcel.2022.08.007')):
        text=re.sub(r'\s+','',p.read_text()).replace('∗','*')
        c('Sourcewholemodifiedadapter1',('5’-phosphate-'+RAW1[3:]+"-3’")in text,True);c('Sourcewholemodifiedadapter2',('5’-phosphate-'+RAW2[3:]+"-3’")in text,True)
    c('Privatepartial',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
