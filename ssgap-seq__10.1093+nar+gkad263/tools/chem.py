"""Private ssGap-seq: retained crosslinked chromatin conversion before reversecrosslinking."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene, Segment, complement_segments
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
class B:
    def __init__(self,title,authority,start):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,K.MOLECULAR,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source copresent reaction mixture; incomplete/unreacted classes and carryover unassigned', *, state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']='Positive source operation; historical component formulation/whole molecular products unassembled, not source absence.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def split(self,key,label,branches):
        yy = tuple(self.g.product(key + '_' + name, txt,
                                  K.QC if disp is Disposition.QC else K.MOLECULAR, state=self.x.state)
                   for name, txt, disp in branches)
        self.g.react(key, label, S.SPLIT, ((self.x, R.TEMPLATE),), yy)
        for y,(_,txt,disp)in zip(yy,branches):
            if disp is not None:self.g.mark_terminal(Terminal(y.id,disp,txt))
        self.x=yy[0];return yy
    def clean(self, key, label, *, source=None):
        kept = self.g.product(key + '_kept', 'Recovered fraction; carryover unassigned',
                              K.MOLECULAR, state=self.x.state)
        waste = self.g.product(key + '_waste', 'Separated workup fraction', K.WASTE)
        condition = self.cond(key + '_condition', label)
        self.g.react(key, label, S.CLEANUP, ((self.x, R.TEMPLATE), condition),
                     (kept, waste), source=source)
        self.g.discard(waste, 'Source physical separation; specificity and yield are unassigned.')
        self.x = kept
    def capture(self,key,label,inputs):
        y=self.g.product(key+'_bound','Source bead/membrane bound mixture; purity unassigned',K.MOLECULAR);u=self.g.product(key+'_unbound','Unretained physical capture fraction',K.MOLECULAR);self.g.react(key,label,S.AFFINITY_CAPTURE,((self.x,R.TEMPLATE),)+tuple(inputs),(y,u));self.g.mark_terminal(Terminal(u.id,Disposition.UNRESOLVED,'No later recovery assigned.'));self.x=y

from pcr import PCRGeometry
def adapted_precursor(stage, prior=None):
    """Regional library precursor from the IDT workflow, with unknown oligo orders."""
    parent = tuple(prior.strands['parent'].segs) if prior is not None else (
        Segment('Bisulfite-treated original', 'X' * 24, placeholder=True,
                note='Sequence, length and uracil positions unassigned'),
        Segment('Adaptase tail', 'X' * 8, placeholder=True, inferred=True,
                note='Variable low-complexity tail; length unassigned'),
        Segment('R2 Stubby adapter', 'X' * 12, placeholder=True, inferred=True,
                note='Historical oligo order and modeled interval length unassigned'),
    )
    s = Scene()
    s.strand('parent', parent, label='INFERRED adapted parent strand')
    if stage != 'r2':
        copied = complement_segments(parent) if stage == 'copy' else list(prior.strands['copy'].segs)
        if stage == 'r1':
            copied_end = copied[-1]
            adapter = Segment('R1 Stubby adapter', '[R1 adapter]',
                              placeholder=True, inferred=True)
            copied.append(adapter)
        s.anneal('copy', copied, to='parent', pair=(copied[0].name, parent[-1].name),
                 label='INFERRED complementary uracil-free library strand',
                 unpaired=('R1 Stubby adapter',) if stage == 'r1' else ())
        if stage == 'r1':
            s.junction('copy', copied_end.name, adapter.name,
                       'Conditional attachment to the end of the extension copy')
            s.note('copy', 'The copied strand receives R1 in this kit reference. '
                   'Exact donor and flanking bases remain unassigned.')

    return s

def amplified_library(precursor):
    converted_insert = precursor.strands['parent'].segs[0]
    return Scene.duplex([
        Segment('First library end', 'X' * 8, placeholder=True),
        converted_insert,
        Segment('Opposite library end', 'X' * 8, placeholder=True),
    ], label='INFERRED amplified copy of the retained bisulfite-treated interval')


PAGE_FILE = 'ssgap-seq.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info

    graph = protocol_graph()
    return '\n'.join((
        head('ssGap-seq'),
        '<main class="wrap"><h1>ssGap-seq</h1>',
        '<p><a href="01_ssgap-seq.html">Research notes</a></p>',
        info('Private preview of the native MG1655 analytical preparation. '
             'Exact historical kit oligos remain unresolved.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</main>',
    ))


def protocol_graph():
    b=B('ssGap-seq selectedchickenantiRecAcomponent','PublishedPMC10287960Methods59–85; publishedSI FigS1. Main200–300bp/actualRNase dose selected; SI300–500bp/.2mgml differencesretained. No wholehistoricalkitconstructorinheritance.','Source40mlOD~.5MG1655Ecoli cellcomponent, non-UV selectedbranch; genotype/proteinvariantsnotextrapolated');g=b.g
    b.op('crosslink','Source1percentformaldehyde10minRT',S.CROSS_LINKING,(b.cond('formaldehyde','Source1percentformaldehyde'),))
    b.op('quench','Source125mMglycine10minRT',S.QUENCHING,(b.cond('glycine','Source125mMglycine'),))
    b.clean('cell_wash','Source2xicecoldTBSwash/pelletstored−80C')
    b.op('resuspend', 'Resuspend the crosslinked pellet in 2 mL ChIP lysis buffer',
         S.GENERIC, (b.cond('lysis_conditions', 'Source20mMTris8/150mMNaCl/1mMEDTA/'
                            '1percentTriton/1percentdeoxycholate/2xproteaseinhibitors'),),
         product='Whole pellet suspension before sonication and clarification')
    b.op('sonicate','SourceCovarisS2main200–300bp; SI FigS1states300–500bp, notnormalized',S.FRAGMENTATION,(b.cond('covaris','Source8x60s20percentdutyintensity8/200cyclesburst5–8C'),))
    sup=g.product('clarified_lysate','Sourcesupernatant afterinsolubleremoval',K.MOLECULAR);pel=g.product('clarify_pellet','Sourceinsolublepellet',K.MOLECULAR);g.react('clarify','Source16000g5min4C',S.CLEANUP,((b.x,R.TEMPLATE),b.cond('centrifuge','Sourcecentrifugation')),(sup,pel));g.mark_terminal(Terminal(pel.id,Disposition.UNRESOLVED,'Separatedpelletlaterfateunassigned'));b.x=sup
    b.split('lysate_aliquot','Source250ullysateselectedfrom~2mlclarifiedstock',[('selected','Source250ullysate',None),('rest','Untransferredclarifiedlysatestock; actualvolumelossunassigned',Disposition.UNRESOLVED)])
    b.op('antibody_bind','Source250ullysisbuffer+5ulchickenantiRecA4Covernight',S.BINDING,(b.stock('antibody','SourcephysicalchickenantiRecAprotein5ul',K.MOLECULAR,R.STRUCTURAL),b.cond('antibody_conditions','Source250ullysisbuffer/overnight4C')))
    resin = g.input('preciphen_raw', 'PrecipHen agarose stock for chicken anti-RecA capture',
                    K.MOLECULAR)
    washed_resin = g.product('preciphen', '100 µL source prewashed PrecipHen resin', K.SELECTION)
    resin_wash = g.product('preciphen_wash', 'Separated resin prewash fraction', K.WASTE)
    g.react('prewash_preciphen', 'Prewash the PrecipHen resin with ChIP lysis buffer',
            S.CLEANUP, ((resin, R.TEMPLATE),
                        b.cond('preciphen_wash_buffer', 'Source ChIP lysis buffer')),
            (washed_resin, resin_wash))
    g.discard(resin_wash, 'Resin prewash separated before capture')
    b.capture('ip', 'Incubate with the prewashed PrecipHen resin for 2 h at room temperature',
              ((washed_resin, R.SELECTION),))
    b.clean('ip_wash','Source2x1mleachlysis/highsalt500mMNaCl/LiCl250mM/TE; retainbeads')
    eluates=[]
    for i in [1,2]:
        e=g.product('eluate'+str(i),'Source250uleluate'+str(i),K.MOLECULAR);r=g.product('resin'+str(i),'Sourcepostelutionresin/residualmixture',K.MOLECULAR);g.react('elute'+str(i),'Source250ul.1MNaHCO3/1percentSDS5min',S.CLEANUP,((b.x,R.TEMPLATE),b.cond('elution_conditions'+str(i),'Sourceelutionbuffer')),(e,r));eluates.append(e);b.x=r
    g.mark_terminal(Terminal(b.x.id,Disposition.UNRESOLVED,'Post-secondelutionresinfateunassigned'))
    pool=g.product('eluate_pool','Actual500ulcombinedtwoeluates',K.MOLECULAR);g.react('pool_eluates','Sourcepooltwo250uleluates',S.POOL,tuple((x,R.TEMPLATE)for x in eluates),(pool,));b.x=pool
    b.clean('ip_buffer_exchange','SourceAmiconUltra10k3xTEwashthenBioSpinP6; retain~40–50ulCROSSLINKEDchromatin')
    b.op('bisulfite','Sourceadd460ul5Mbisulfite/20mMhydroquinone37C18hNONdenaturing',S.CHEMICAL_CONVERSION,(b.cond('bisulfite_solution','Fresh5Mstock/20mMhydroquinone addedsolution; finaldilutionnotcalled5M'),),product='Sourcecrosslinkedchromatin withC→UconversionenrichedinssDNA; dsDNAconversion/background/unconvertedclassespersist. ChemicalU, notreportedT.')
    b.clean('bisulfite_wash','SourceAmicon10kfourwaterwashesBEFOREdesulphonation')
    b.op('desulphonate','Source.3MNaOH20minRTdesulphonation',S.CHEMICAL_CONVERSION,(b.cond('naoh','Source.3MNaOH'),),product='SourceconvertedDNAchromatin/unconvertedclasses; no3end/wholeproductinference')
    b.clean('post_naoh','SourceAmiconfourTEwashesthenBioSpinP6/10mMTris8')
    b.op('rnase','Source1ul10ugulRNaseA37C10min; SI FigS1 insteadlabels.2mgml',S.DIGESTION,(b.stock('rnase_enzyme','SourceRNaseA10ugactualaddition; incubationvolumeunassigned'),))
    b.op('reverse_crosslink','Source200ultotal/PK.25mgml/1percentSDS65C4h',S.DEPROTEINIZATION,(b.stock('pk','SourceProteinaseK'),b.cond('reverse_conditions','SourceSDS65C4hthermalreversecrosslink+proteinasecompoundboundary')),product='Sourceproteolyzed/reversecrosslinkedconvertedDNAwithresidualproteins; completecrosslinkreversalnotassumed')
    b.capture('dna_column_bind', 'INFERRED — bind bisulfite-treated IP DNA to Monarch silica',
              (b.stock('dna_cleanup_matrix', 'Monarch PCR & DNA Cleanup silica matrix',
                       K.SELECTION,R.SELECTION),
               b.cond('dna_binding_buffer', 'Kit binding buffer; study preparation and amount unassigned')))
    b.clean('dna_column_wash', 'INFERRED — wash bound IP DNA on the Monarch column')
    b.clean('dna_cleanup', 'Recover IP DNA in source 20 µl EB (10 mM Tris, pH 8.5)')
    b.split('library_input','Source10ulof20ulIPDNAselectedforlibrary',[('selected','Source10ullibraryinput',None),('rest','SourceuntransferredIPDNAstock',Disposition.UNRESOLVED)])
    xgen_source = 'IDT xGen Methyl-Seq DNA Library Prep Kit v4, Figure 1 and pp. 14–16'
    r2 = b.stock('adaptase_preparation', 'R2 Stubby adapter contribution in the vendor Adaptase reaction',
                 K.ADAPTER, R.STRUCTURAL, inferred=True, source=xgen_source)
    b.op('adaptase', 'INFERRED kit reference — tail the original and attach the R2 adapter',
         S.ADAPTER_ATTACHMENT, (r2,), state=adapted_precursor('r2'))
    b.op('adaptase_extension', 'INFERRED kit reference — extend the complementary copy',
         S.EXTENSION, (
             b.stock('extension_oligo', 'Vendor extension primer; order unresolved',
                     K.OLIGO, R.STRUCTURAL, inferred=True, source=xgen_source),
             b.stock('extension_enzyme', 'Vendor extension enzyme', inferred=True,
                     source=xgen_source),
         ), state=adapted_precursor('copy', b.x.state))
    b.clean('xgen_extension_cleanup',
            'INFERRED kit reference — recover copied DNA after extension',
            source=xgen_source)
    r1_stock = Scene()
    r1_stock.strand('R1 Stubby stock', [
        Segment('Unassigned adaptor stock', '[historical orders and termini unresolved]', placeholder=True),
    ])
    r1 = b.stock('r1_stubby', 'R1 Stubby adapter contribution', K.ADAPTER, R.STRUCTURAL,
                 inferred=True, state=r1_stock, source=xgen_source)
    b.op('ligate_r1', 'INFERRED kit reference — ligate R1 Stubby to the copied strand',
         S.LIGATION, (
             r1, b.stock('r1_ligase', 'Vendor R1 ligation enzyme', inferred=True,
                          source=xgen_source),
         ), geometry=AdapterLigationGeometry.unavailable(
             'The matching kit diagram establishes the acceptor strand. '
             'Exact covalent end geometry and study oligo orders remain open.', b.x.state, r1[0].state),
         state=adapted_precursor('r1', b.x.state))
    b.clean('xgen_ligation_cleanup',
            'INFERRED kit reference — recover ligation products before indexing',
            source=xgen_source)
    g.declare_reviewed_scope(
        ('adaptase', 'adaptase_preparation', 'adaptase_extension', 'extension_oligo',
         'extension_enzyme', 'xgen_extension_cleanup', 'xgen_extension_cleanup_condition',
         'ligate_r1', 'r1_stubby', 'r1_ligase', 'xgen_ligation_cleanup',
         'xgen_ligation_cleanup_condition'),
        xgen_source + '; conditional reagent-family reference only',
    )
    st=g.input('pcr_preparation','SourcehistoricalxGen16cyclepreparedPCRreaction',K.MOLECULAR);cat=g.product('pcr_catalyst','PCRcatalystcomponentofsamehistoricalreaction',K.CATALYST);nt=g.product('pcr_nt','PCRnucleotidesofsamepreparedreaction',K.MOLECULAR);f=g.product('pcr_f','SourcePCRforwardprimercomponent, wholeorderingunassembled',K.OLIGO);r=g.product('pcr_r','SourcePCRreverseprimercomponent, wholeorderingunassembled',K.OLIGO);g.react('pcr_components','RepresentonesourcepreparedPCRstock; no freshspecificenzyme/NTdoseinferred',S.GENERIC,((st,R.TEMPLATE),),(cat,nt,f,r),changes_molecule=False)
    pcr_program = g.input('pcr_program', '16 published library amplification cycles; individual holds unassigned',
                          K.CONDITION, source='Published PMC10287960 Library preparation, line 85')
    b.op('pcr','Source16PCRcycles; exactwholeprimer/runlandingunassembled',S.PCR,((cat,R.CATALYST),(nt,R.STRUCTURAL),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(pcr_program,R.CONDITION)),geometry=PCRGeometry.unavailable(b.x.state, reason='The compatible xGen adapter-bearing strand classes are shown. Historical oligo identities and exact primer contacts remain open.'),
         state=amplified_library(b.x.state))
    g.declare_reviewed_scope((pcr_program.id, 'pcr'),
                             'Published PMC10287960 Library preparation, line 85; native contacts open.')
    b.clean('spri1','SourcefirstSPRIpurificationround');b.clean('spri2','SourcesecondSPRIpurificationround')
    assay_source = 'Published PMC10287960 Library preparation, line 85'
    production = g.product('library_qc_production', 'Quantified library stock retained for sequencing',
                            K.MOLECULAR, state=b.x.state)
    qubit = g.product('library_qc_qubit', 'Separate Qubit aliquot', K.QC, state=b.x.state)
    qpcr = g.product('library_qc_qpcr', 'Separate qPCR aliquot', K.QC, state=b.x.state)
    g.react('library_qc', 'Allocate purified library for quantification',
            S.SPLIT, ((b.x, R.TEMPLATE),), (production, qubit, qpcr),
            changes_molecule=False, source=assay_source)
    for key, aliquot, label in (('qubit', qubit, 'Qubit'), ('qpcr', qpcr, 'qPCR')):
        assay = g.input(key + '_assay', label + ' library quantification', K.CONDITION,
                        source=assay_source)
        observed = g.product(key + '_measurement', f'{label} quantification result', K.QC)
        g.react('measure_' + key, f'Quantify the separate library aliquot by {label}',
                S.GENERIC, ((aliquot, R.TEMPLATE), (assay, R.CONDITION)), (observed,),
                changes_molecule=False, source=assay_source)
        g.mark_terminal(Terminal(observed.id, Disposition.QC, 'Independent analytical material.'))
        g.declare_reviewed_scope((assay.id, 'measure_' + key), assay_source)
    g.declare_reviewed_scope(('library_qc',), assay_source)
    b.x = production
    b.split('loading','Selectedsequencingaliquot/remainder; amountunassigned',[('selected','Sourceproductionloadingaliquot',None),('rest','Untransferredfinishedlibrarystock',Disposition.UNRESOLVED)])
    run_source = 'Published PMC10287960 Library preparation, line 85'
    instrument = g.input('miniseq_mid', 'Illumina MiniSeq, 300-cycle Mid Output kit',
                         K.CONDITION, source=run_source)
    lib = g.product('library', 'Selected ssGap-seq library submitted to the MiniSeq',
                    K.LIBRARY, state=b.x.state)
    g.react('load', 'Submit the selected library to the MiniSeq', S.GENERIC,
            ((b.x, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, 'load', lib.id), run_source)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        limitation='Published MiniSeq paired-end acquisition. The vendor xGen model places synthetic '
                   'Adaptase tail sequence at the start of raw Read 2. Historical indexes, exact '
                   'primer contacts and the molecular identity of discarded sequence remain open. The study '
                   'reports downstream CLC trimming of 25 nt from the 5′ end and 20 nt from the 3′ end '
                   'before length filtering. Those are processing offsets, not adapter boundaries.'))
    g.add_source_item(SourceItem('source_differences','Main200–300bp vsSI300–500bp; main1ul10ugulRNaseA vsSI.2mgml.','Sourcevariantsretained; historicalkitgeometry/proteinbranchdetailsunassembled. Noabsenceaudit.'));return g

def selftest():
    from checks import Check
    c=Check();g=protocol_graph();c('BisulfiteBEFOREproteinase',g.steps['bisulfite'].inputs[0].material,'ip_buffer_exchange_kept');c('RNaseAFTERconversionworkup',g.steps['rnase'].inputs[0].material,'post_naoh_kept');c('PKAFTERrnase',g.steps['reverse_crosslink'].inputs[0].material,'rnase_product');c('NoDNApurificationbeforebisulfite',g.steps['dna_column_bind'].inputs[0].material,'reverse_crosslink_product');c('Secondelutionusesretainedresin',g.steps['elute2'].inputs[0].material,'resin1');c('Pooltwoproducedeluates',len(g.steps['pool_eluates'].inputs),2);c('Kitonlyselected10ul',g.steps['adaptase'].inputs[0].material,'library_input_selected');c('Noautomatedsecondbisulfite',sum(s.kind==S.CHEMICAL_CONVERSION and s.id=='bisulfite'for s in g.steps.values()),1);c('PCRnucleotidesfrompreparedstock',g.producer_of('pcr_nt').id,'pcr_components');c('LibraryQCnotwholeproduction',g.steps['loading'].inputs[0].material,'library_qc_production');c('Antibodyaddedonce',sum(any(p.material=='antibody'for p in s.inputs)for s in g.steps.values()),1);c('Privatepartial',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
