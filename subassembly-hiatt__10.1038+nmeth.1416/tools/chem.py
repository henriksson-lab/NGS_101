"""Published Subassembly SI metagenomic route, with independent tag-pairing output."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
import illumina as il
from chemdraw import Scene,Construct,Segment,MolecularState,Workflow,feature,revcomp,panel,workflow_from_protocol_graph,workflow_panel
from protocol_graph import DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SourceCoverage,SequencingPlan
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from page import head,info
import seqprimers as sp
PAGE_FILE='chem.html'
TITLE='Subassembly — published metagenomic preparation'
SOURCE='Published NatureMethods DOI10.1038/nmeth.1416 SI MOESM439,Table4 printedp11 and Protocols1–3;final published Online Methods checked for the generic library and sequencing overview'
SI='nmeth.1416_41592_2010_BFnmeth1416_MOESM439_ESM.pdf.txt'
META_SUBASSEMBLY = DepositedReadLayout(
    'SRR032417', (('Read 1', 20), ('Read 2', 76)),
    'https://www.ncbi.nlm.nih.gov/sra/SRR032417')
META_PAIRING = DepositedReadLayout(
    'SRR032416', (('Read 1', 36), ('Read 2', 36)),
    'https://www.ncbi.nlm.nih.gov/sra/SRR032416')

LIMIT=('Native fragment-end tags are not synthetic random UMIs. The final libraries are assembled '
       'from the published Supplementary Table 4 orders and Protocol 2; insert lengths, neighbouring '
       'concatemer ends and the Ad1/Ad2 orientation mixture remain unassigned. The timing of pooling '
       'within each Step 14 branch is inferred.')
AD1='TCGCAATACAGAGTTTACCGCATT'
AD2='CTCTTCCGCATCTCACAACCTACT'
BP='CTCGGCATTCCTGCTGAACCGCTCTTCCGATCT'
SEQ1='CAATGGAGC'+AD1
SEQ2='ATCGAGAGC'+AD2
SEQBP='CGGT'+BP
F1=il.P5+SEQ1
F2=il.P5+SEQ2
RBP=il.P7+SEQBP
MERGE_R=il.P7+SEQ2

@dataclass(frozen=True)
class SourceOligo:
    name:str
    sequence:str
    phosphate5:bool=False
    ps_after:tuple[int,...]=()
    def ordering(self):
        return ('/5Phos/' if self.phosphate5 else '')+''.join(b+('*' if i in self.ps_after else '') for i,b in enumerate(self.sequence))
    def as_scene(self):
        sc=Scene();sc.strand('oligo',[Segment(self.name,self.sequence)],mod5='phosphate' if self.phosphate5 else '')
        if self.ps_after:sc.note('oligo','Source physical phosphorothioate bonds: '+self.ordering())
        sc.source_physical_oligo=self
        return sc
    def rows(self):return self.as_scene().rows()

OLIGOS={
 'ad1amp':SourceOligo('Ad1_amp',AD1,True),'ad2amp':SourceOligo('Ad2_amp',AD2,True),
 'f1':SourceOligo('Illum_amp_f_Ad1',F1),'f2':SourceOligo('Illum_amp_f_Ad2',F2),
 'rbp':SourceOligo('Illum_amp_r',RBP),'merge_r':SourceOligo('Illum_amp_r_Ad2',MERGE_R)}

@dataclass(frozen=True)
class AdapterMixture:
    components:tuple[SourceOligo,...]
    scenes:tuple[Scene,...]
    def as_scene(self):
        sc=Scene()
        for top,bottom in zip(self.components[::2],self.components[1::2]):adapter_scene(top.sequence,top.name,bool(top.ps_after),sc)
        sc.source_adapter_mixture=self
        return sc
    def rows(self):return self.as_scene().rows()

def adapter_scene(body,name,ps=False,scene=None):
    # Table4 source pairs have a 3′T extension on the top and5′P bottom.
    sc=scene if scene is not None else Scene();top=name+'_top';bottom=name+'_bottom'
    sc.strand(top,[Segment(name+' core',body[:-1]),Segment(name+' 3primeT',body[-1])])
    sc.anneal(bottom,[Segment(name+' bottom',revcomp(body[:-1]))],to=top,pair=(name+' bottom',name+' core'),mod5='phosphate')
    sc.ligation_end(top,name+' 3primeT',kind='cohesive',polarity='3-prime',owner='adapter')
    if ps:sc.note(top,'Source phosphorothioate bond immediately before terminal T;this modification is not assigned to polymerase-made copies.')
    return sc

def native_tag_segment(length=20):
    # The tag is the native end interval reported by the tag read: 20 bases (Step 16) or 36 (Step 8d).
    return Segment('native genomic end tag','N'*length,placeholder=True,feature=feature('subassembly.native_tag','linked_read_barcode','unknown',note='Native fragment-end sequence;not a synthesized random barcode.'))

def tag_adjacent_interval():
    # Representative Ad1 class: Ad1 top strand, including its 3′T, abuts the native fragment end.
    return (Segment('Ad1 tag-adjacent adaptor', AD1), native_tag_segment(),
            Segment('Genomic interval', 'X'*16, placeholder=True))

def resheared_body():
    return Construct((Segment('Neighbouring concatemer remnant', 'X'*8, placeholder=True),
                      *tag_adjacent_interval()))

def final_amplicon(key):
    # Table 4 primers: Illum_amp_f_Ad* = P5 + Ad*_seq; Illum_amp_r = P7 + Illum_seq_r.
    seq = SEQ1 if key == 'ad1' else SEQ2
    adaptor = AD1 if key == 'ad1' else AD2
    name = 'Ad1' if key == 'ad1' else 'Ad2'
    return Construct((
        Segment('P5', il.P5),
        Segment(name + '_seq tail', seq[:-len(adaptor)]),
        Segment(name + ' tag-adjacent adaptor', adaptor),
        native_tag_segment(),
        Segment('Genomic interval to the breakpoint', 'X'*16, placeholder=True),
        Segment('Breakpoint dA and Illum_rev_rc', revcomp(BP)),
        Segment('Illum_amp_r tail', revcomp(SEQBP[:-len(BP)])),
        Segment('P7', revcomp(il.P7)),
    ), name='INFERRED — ' + name + ' subassembly library')

def merging_amplicon():
    # Step 8d pairs Illum_amp_f_Ad1 with Illum_amp_r_Ad2 on Ad1...Ad2 bottleneck products.
    return Construct((
        Segment('P5', il.P5),
        Segment('Ad1_seq tail', SEQ1[:-len(AD1)]),
        Segment('Ad1 tag-adjacent adaptor', AD1),
        native_tag_segment(36),
        Segment('Fragment interior', 'X'*16, placeholder=True),
        Segment('opposite native end tag', 'N'*36, placeholder=True,
                feature=feature('subassembly.opposite_native_tag', 'linked_read_barcode', 'unknown',
                                note='Native sequence at the Ad2 end of the same fragment.')),
        Segment('Ad2 tag-adjacent adaptor (reverse complement)', revcomp(AD2)),
        Segment('Ad2_seq tail (reverse complement)', revcomp(SEQ2[:-len(AD2)])),
        Segment('P7', revcomp(il.P7)),
    ), name='INFERRED — Ad1/Ad2 tag-pairing library')

def native_tag_scene():
    sc=Scene();sc.strand('tag',[native_tag_segment()])
    sc.note('tag','Identifier component only;no arbitrary genomic sequence or full final library assembled.');return sc

def adapted_pool(*classes):
    scene = Scene()
    for label, region in classes:
        scene.strand(label, (
            Segment('incoming DNA region', region, placeholder=True),
            Segment('ligated adapter', '[adapter]', placeholder=True),
        ), label=label)
        scene.note(label, 'Local attachment view; opposite end, paired strand and junction register are unassigned.')
    return scene


def unknown_geometry(reason):
    sc=Scene();sc.strand('unknown',[Segment('unassembled strands','[unassembled heterogeneous molecular geometry]',placeholder=True)])
    return AdapterLigationGeometry('unavailable','unavailable',(sc,),reason)

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    def reagent(key,label,kind=K.CATALYST,state=None):return g.input(key,label,kind,state=state.as_scene() if hasattr(state,'as_scene') else state)
    def op(key,x,label,kind,reagents=(),geometry=None,*,state=None):
        y=g.product(key+'_product',label+';reaction species remain until workup',K.MOLECULAR,state=state)
        kw={} if geometry is None else {'geometry':geometry}
        g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(reagents),(y,),**kw);return y
    def clean(key,x,label,*,kind=K.MOLECULAR):
        sel=reagent(key+'_selection',label,K.SELECTION);y=g.product(key+'_kept','Retained DNA after '+label,kind,state=x.state);w=g.product(key+'_waste','Removed physical workup fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(sel,R.SELECTION)),(y,w));g.discard(w,'Physical column/gel workup;no quantitative purity/recovery assumed');return y
    def pcr(key, x, f, r, label, *, mix=None, contact=None, state=None, exact=None, primers=None):
        if mix is None:
            prefix = 'iproof' if key == 'merging_pcr' else key
            if key == 'merging_pcr':
                stock = reagent('iproof_stock', 'Actual iProof HF master mix', K.MOLECULAR)
                enzyme = g.product('iproof_polymerase', 'Polymerase component of iProof HF', K.CATALYST)
                dntps = g.product('iproof_dntps', 'dNTPs in the same iProof master mix', K.MOLECULAR)
                buffer = g.product('iproof_buffer', 'Buffer in the same iProof master mix', K.CONDITION)
                g.react('iproof_inventory', 'Components of the single iProof master mix', S.GENERIC,
                        ((stock, R.STRUCTURAL),), (enzyme, dntps, buffer), changes_molecule=False)
            else:
                enzyme = reagent(prefix + '_polymerase', 'Phusion Hot-Start polymerase')
                dntps = reagent(prefix + '_dntps', 'Source separately added dNTP mix', K.MOLECULAR)
                buffer = reagent(prefix + '_buffer', 'Source Phusion HF buffer', K.CONDITION)
            dye = reagent(prefix + '_sybr', 'Source SYBR Green I reporter', K.MOLECULAR)
            mix = ((enzyme, R.CATALYST), (dntps, R.STRUCTURAL), (buffer, R.CONDITION),
                   (dye, R.STRUCTURAL))
        geometry = (
            StrandPCRGeometry(
                x.state, (contact,),
                'Supplementary Protocol 2 Steps 13–14 and Table 4 assign the common reverse '
                'primer to the breakpoint adapter. The local 3′ footprint includes the dA '
                'from the insert and the complementary strand of Illum_rev. The distal '
                'tag-side contact and the full amplicon remain open.')
            if contact is not None else PCRGeometry.exact(
                exact, *primers,
                statement='INFERRED — Supplementary Table 4 primers flank the amplicon made in '
                          'the preceding PCR with the same pair. The insert interval is unknown.')
            if exact is not None else PCRGeometry.unavailable(
                x.state if x.state is not None else Scene(),
                reason='Source primers known; heterogeneous product and primer landing geometry unresolved.')
        )
        if contact is not None:
            extension, = geometry.bindings()
            local_copy = extension.product('Primer-initiated breakpoint-side copy')
            state = Scene()
            state.strand('local daughter', local_copy.segments, mod3='…',
                         label='INFERRED — daughter strand copied from the breakpoint-side contact')
        return op(key, x, label, S.PCR, ((f, R.STRUCTURAL), (r, R.STRUCTURAL), *mix),
                  geometry, state=state)
    def split(key,x,labels):
        ys=tuple(g.product(key+'_'+str(i),label,K.MOLECULAR,state=x.state) for i,label in enumerate(labels))
        g.react(key,'Take independent physical aliquots',S.SPLIT,((x,R.TEMPLATE),),ys);return ys
    def replicate_pcr(key, template, f, r, count, label, *, contact=None):
        aliquots = split(key + '_allocate', template, tuple(
            f'Separate source PCR input {i + 1}' for i in range(count)))
        mix = (
            (reagent(key + '_polymerase', 'Phusion Hot-Start polymerase'), R.CATALYST),
            (reagent(key + '_dntps', 'Source separately added dNTP mix', K.MOLECULAR), R.STRUCTURAL),
            (reagent(key + '_buffer', 'Source Phusion HF buffer', K.CONDITION), R.CONDITION),
            (reagent(key + '_sybr', 'Source SYBR Green I reporter', K.MOLECULAR), R.STRUCTURAL),
        )
        reactions = tuple(pcr(f'{key}_{i}', x, f, r, label, mix=mix, contact=contact)
                          for i, x in enumerate(aliquots))
        pooled = g.product(key + '_pooled', 'Actual pool of separate PCR reaction products',
                           K.MOLECULAR, state=reactions[0].state)
        pool_label = ('Pool the separate Step 8c PCR products' if count == 8 else
                      'INFERRED — group the four same-primer products for the branch workup')
        g.react(key + '_pool', pool_label, S.POOL,
                tuple((x, R.TEMPLATE) for x in reactions), (pooled,))
        return pooled

    dna=g.input('dna','Metagenomic source DNA;source extraction/enrichment outside graph',K.MOLECULAR,primary=True)
    shear=reagent('bioruptor','Source Bioruptor sonication',K.CONDITION);x=op('shear',dna,'Fragment source DNA',S.FRAGMENTATION,((shear,R.CONDITION),))
    x=clean('shear_cleanup',x,'QIAquick purification')
    repair=reagent('endit','Epicentre End-It DNA End Repair kit,source45min roomtemperature');x=op('repair1',x,'End repair',S.END_REPAIR,((repair,R.CATALYST),));x=clean('repair1_cleanup',x,'QIAquick purification')
    x=clean('input_size',x,'Metagenomic400–500bp6%TBE selection/ethanol recovery')
    taq=reagent('taq','Source Taq polymerase'); datp=reagent('datp','Source dATP for terminal A addition',K.MOLECULAR);x=op('atail1',x,'Add terminal3primeA',S.TAILING,((taq,R.CATALYST),(datp,R.STRUCTURAL)));x=clean('atail1_cleanup',x,'QIAquick purification')
    adapters=reagent('tag_adapters','Annealed Ad1/Ad1_rc andAd2/Ad2_rc;two source T-tailed adapters',K.ADAPTER,state=AdapterMixture((SourceOligo('Ad1',AD1),SourceOligo('Ad1_rc',revcomp(AD1[:-1]),True),SourceOligo('Ad2',AD2),SourceOligo('Ad2_rc',revcomp(AD2[:-1]),True)),(adapter_scene(AD1,'Ad1'),adapter_scene(AD2,'Ad2'))))
    ligase=reagent('quick_ligase','NEB Quick Ligase,roomtemperature15min')
    geom=AdapterLigationGeometry.known('cohesive',adapter_scene(AD1,'Ad1'),adapter_scene(AD2,'Ad2'),statement='Published Table4 exact paired cores,top3primeT andbottom5primeP;Protocol2step6 ligates to A-tailed DNA. Full source insert/product geometry unassembled.')
    x=op('tag_ligation',x,'Ligate tag-adjacent adaptors',S.LIGATION,((adapters,R.STRUCTURAL),(ligase,R.CATALYST)),geom,
         state=adapted_pool(('Ad1-bearing class', '[genomic fragment]'),
                            ('Ad2-bearing class', '[genomic fragment]')))
    x=clean('ligated_size',x,'400–800bp6%TBE selection/ethanol recovery')
    chosen,unused=split('bottleneck',x,('Dilution chosen for complexity bottleneck','Untransferred ligated material'))
    g.mark_terminal(Terminal(unused.id,Disposition.UNRESOLVED,'Untransferred material not assumed disposed;alternative dilution trials are not physically pooled.'))
    a=reagent('ad1_amp','Physical5primeP Ad1_amp',K.OLIGO,OLIGOS['ad1amp']);b=reagent('ad2_amp','Physical5primeP Ad2_amp',K.OLIGO,OLIGOS['ad2amp'])
    x=pcr('bottleneck_pcr',chosen,a,b,'Step8a log-phase-monitored bottleneck PCR');x=clean('bottleneck_cleanup',x,'QIAquick cleanup')
    x=clean('metagenomic_resizing',x,'Metagenomic-only500–600bp size selection')
    x=pcr('after_resizing_pcr',x,a,b,'Repeat8a after metagenomic resizing');x=clean('resized_pcr_cleanup',x,'QIAquick cleanup')
    bulk_input, bulk_rest = split('bulk_input', x, ('Metagenomic template taken for Step 8c',
                                                    'Untransferred resized PCR stock'))
    g.mark_terminal(Terminal(bulk_rest.id, Disposition.UNRESOLVED, 'Source remainder outside Step 8c.'))
    x = replicate_pcr('bulk_reamp', bulk_input, a, b, 8, 'Step 8c bulk real-time PCR')
    x = clean('bulk_cleanup', x, 'QIAquick purification after pooling')
    main,pair,rem=split('readout_split',x,('Recovered metagenomic stock taken for concatemerization',
                                         'Aliquot for the optional metagenomic TDRG merging reaction',
                                         'Unallocated amplified source material'))
    g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Source aliquot remainder not assigned a disposal fate.'))
    f1=reagent('f1','Source Illum_amp_f_Ad1',K.OLIGO,OLIGOS['f1']);f2=reagent('f2','Source Illum_amp_f_Ad2',K.OLIGO,OLIGOS['f2']);rm=reagent('merge_r','Source Illum_amp_r_Ad2',K.OLIGO,OLIGOS['merge_r']);reverse_state = OLIGOS['rbp'].as_scene()
    reverse_order = Construct(reverse_state.strands['oligo'].segs, name='Illum_amp_r')
    rbp = g.input('rbp', 'Source Illum_amp_r', K.OLIGO, state=reverse_state, chemical_state=reverse_order)
    merge_amp = merging_amplicon()
    pair=pcr('merging_pcr',pair,f1,rm,'INFERRED — Step 8d PCR adds P5 and P7 to Ad1/Ad2 fragments',
             exact=merge_amp,
             primers=(PCRPrimer('Illum_amp_f_Ad1', F1), PCRPrimer('Illum_amp_r_Ad2', MERGE_R)),
             state=Scene.duplex(list(merge_amp), label=merge_amp.name))
    pair_qc = g.product('merging_qc_sample', 'Step 8d PAGE analytical sample', K.QC)
    pair_stock = g.product('merging_qc_stock', 'Step 8d PCR stock for sequencing', K.MOLECULAR)
    g.react('merging_qc', 'Allocate Step 8d material for the reported PAGE check',
            S.SPLIT, ((pair, R.TEMPLATE),), (pair_qc, pair_stock))
    g.mark_terminal(Terminal(pair_qc.id, Disposition.QC, 'Source PAGE check aliquot.'))
    pair_library = g.product('merging_library', 'Step 8d merging library for sequencing', K.LIBRARY)
    merging_source = 'Published Supplementary Protocol 2, Step 8d and Supplementary Table 4'
    merging_read1 = g.input('merging_read1_primer', 'Ad1_seq for the first read', K.OLIGO,
                            state=SEQ1, source=merging_source)
    merging_read2 = g.input('merging_read2_primer', 'Ad2_seq for the second read', K.OLIGO,
                            state=SEQ2, source=merging_source)
    merging_instrument = g.input('merging_sequencer', 'Illumina Genome Analyzer II', K.CONDITION,
                                 source=merging_source)
    g.declare_reviewed_scope((merging_read1.id, merging_read2.id, merging_instrument.id),
                             merging_source)
    g.react('merging_handoff', 'Step 8d reported sequencing handoff', S.GENERIC,
            ((pair_stock, R.TEMPLATE), (merging_read1, R.STRUCTURAL),
             (merging_read2, R.STRUCTURAL), (merging_instrument, R.CONDITION)),
            (pair_library,), changes_molecule=False, source=merging_source,
            reason='The source reports sequencing after the gel check. Intervening cleanup and loading preparation remain unresolved.')
    g.sequence(pair_library, SequencingPlan(
        library=merge_amp,
        primers=(sp.custom('Read 1', 'Ad1_seq', SEQ1, merging_source),
                 sp.custom('Read 2', 'Ad2_seq', SEQ2, merging_source)),
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 36, 'Read 2': 36},
        read_uses={'Read 1': 'extract', 'Read 2': 'extract'},
        deposited_reads=(META_PAIRING,),
        limitation='Published Step 8d tag-pairing run, with Ad1_seq and Ad2_seq. Gel QC is reported; '
                   'any cleanup before loading is not described. Ad1/Ad1 and Ad2/Ad2 products cannot '
                   'be amplified by this primer pair.'))
    # The lake-sediment library forms an intermolecular blunt joint within its PCR pool.
    concatemer_buffer = reagent('concatemer_ligation_buffer', 'NEB Quick Ligation Buffer', K.CONDITION)
    left = Segment('Neighbouring PCR product', 'X' * 12, placeholder=True)
    right = tag_adjacent_interval()
    joined = Scene.duplex((left, *right), label='INFERRED — blunt joint to an Ad1-started PCR product')
    joined.junction('top', left.name, right[0].name, 'Blunt ligation')
    joined.junction('bottom', left.name + "'", right[0].name + "'", 'Opposite blunt ligation')
    joined.note('top', 'Ad1_amp copies carry a 5′ phosphate. The neighbouring product end, insert bases, '
                'orientation distribution and concatemer length are unassigned.')
    main = op('concatemerize', main,
              'Step 9: blunt-ligate products from the same PCR pool',
              S.LIGATION, ((main, R.STRUCTURAL), (ligase, R.CATALYST),
                           (concatemer_buffer, R.CONDITION)),
              unknown_geometry('The existing PCR-product pool supplies both partners. '
                               'The selected blunt junction does not assign individual inserts or ends.'),
              state=joined)
    g.declare_reviewed_scope((concatemer_buffer.id,), 'Published Supplementary Protocol 2, Step 9, lake-sediment reaction')
    main=op('reshear',main,'Step10 Bioruptor fragmentation of concatemers',S.FRAGMENTATION,((shear,R.CONDITION),));main=clean('reshear_cleanup',main,'QIAquick purification')
    breakpoint_body = resheared_body()
    main = op('repair2', main, 'Step11 End-It end repair', S.END_REPAIR,
              ((repair,R.CATALYST),), state=blunt_duplex_scene(breakpoint_body))
    main = clean('repair2_cleanup', main, 'QIAquick purification')
    breakpoint_tailed = dA_tailed_scene(
        EndPreparedDuplex(breakpoint_body, five_prime_phosphates=(None, None),
                         overhang_inferred=True),
        label='INFERRED — two 3′ dA ends on the repaired breakpoint duplex')
    main = op('atail2', main, 'Step12 Taq 3′ dA tailing', S.TAILING,
              ((taq, R.CATALYST), (datp, R.NUCLEOTIDES)), state=breakpoint_tailed)
    main = clean('atail2_cleanup', main, 'QIAquick purification')
    quant_source = 'Published Supplementary Protocol 2, Step 13, printed pp. 26–27'
    assay, retained = split('breakpoint_quant_allocation', main, (
        'Separate A-tailed DNA sample for the Qubit assay', 'A-tailed DNA retained for ligation'))
    kit = reagent('breakpoint_qubit_kit', 'Qubit with Quant-iT dsDNA HS kit', K.CONDITION)
    measurement = g.product('breakpoint_dna_concentration', 'Measured A-tailed fragment concentration',
                            K.CONDITION)
    analytical = g.product('breakpoint_qubit_sample', 'Qubit analytical material', K.QC)
    g.react('breakpoint_quant', 'Measure recovered A-tailed fragment concentration',
            S.GENERIC, ((assay, R.TEMPLATE), (kit, R.CONDITION)), (analytical, measurement),
            changes_molecule=False, source=quant_source)
    g.mark_terminal(Terminal(analytical.id, Disposition.QC, 'Outside the ligation preparation.'))
    main = g.product('breakpoint_ligation_input', 'Characterized metagenomic fragment stock taken for ligation',
                     K.MOLECULAR, state=retained.state)
    remainder = g.product('breakpoint_ligation_remainder', 'Untransferred A-tailed DNA',
                          K.MOLECULAR, state=retained.state)
    g.react('breakpoint_ligation_allocate', 'Allocate metagenomic DNA for breakpoint adapter ligation',
            S.SPLIT, ((retained, R.TEMPLATE), (measurement, R.CONDITION)), (main, remainder),
            source=quant_source)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, 'The source does not assign a fate.'))
    bp=reagent('breakpoint_adapter','Illum_rev/Illum_rev_rc;source terminalPS bond andbottom5primeP',K.ADAPTER,state=AdapterMixture((SourceOligo('Illum_rev',BP,ps_after=(len(BP)-2,)),SourceOligo('Illum_rev_rc',revcomp(BP[:-1]),True)),(adapter_scene(BP,'breakpoint',True),)))
    breakpoint_strand = Scene()
    adaptor_complement, = bp.state.strands['Illum_rev_bottom'].segs
    *insert, insert_tail = main.state.strands['top'].segs
    breakpoint_strand.strand(
        'retained breakpoint strand', (*insert, insert_tail, adaptor_complement),
        label='INFERRED — one ligated breakpoint-side strand')
    breakpoint_strand.junction('retained breakpoint strand', insert_tail.name, adaptor_complement.name,
                               'Insert 3′ dA to Illum_rev_rc 5′ phosphate')
    main=op('breakpoint_ligation',main,'Step13 breakpoint-adjacent adaptor ligation',S.LIGATION,((bp,R.STRUCTURAL),(ligase,R.CATALYST)),AdapterLigationGeometry.known('cohesive',adapter_scene(BP,'breakpoint',True),statement='Published source calls T-tailed adapter;Table4 two oligos pair with a3primeT overhang. The selected local join does not establish the opposing seal.'),
            state=breakpoint_strand)
    main=clean('breakpoint_cleanup',main,'QIAquick purification')
    left,right,unused=split('end_pcr_split',main,('Ad1-targeted PCR aliquot','Ad2-targeted PCR aliquot','Untransferred breakpoint-ligation preparation'))
    g.mark_terminal(Terminal(unused.id,Disposition.UNRESOLVED,'Untransferred source eluate not presumed discarded.'))
    breakpoint_run = 'Associated PMC2848820 Online Methods, Illumina sequencing'
    device = g.input('breakpoint_sequencer', 'Illumina Genome Analyzer II', K.CONDITION,
                     source=breakpoint_run)
    g.declare_reviewed_scope((device.id,), breakpoint_run)
    breakpoint_contact = PCRStrandContact('retained breakpoint strand', rbp.id, reverse_order, len(BP))
    for key,y,fp in (('ad1',left,f1),('ad2',right,f2)):
        y=replicate_pcr(key+'_readout_pcr', y, fp, rbp, 4,
                        'INFERRED local contact — Step 14 endpoint-specific PCR',
                        contact=breakpoint_contact)
        y=clean(key+'_pcr_cleanup',y,'QIAquick purification')
        y=clean(key+'_readout_size',y,'Step15 metagenomic300–450bp size selection')
        amplicon = final_amplicon(key)
        forward_order = OLIGOS['f1' if key == 'ad1' else 'f2']
        y = pcr(key+'_final_pcr', y, fp, rbp,
                'INFERRED — the size-selected copies are amplified between P5 and P7',
                exact=amplicon,
                primers=(PCRPrimer(forward_order.name, forward_order.sequence),
                         PCRPrimer('Illum_amp_r', RBP)),
                state=Scene.duplex(list(amplicon), label=amplicon.name))
        y = clean(key+'_final_cleanup', y, 'QIAquick purification', kind=K.LIBRARY)
        acquisition_source = 'Published Supplementary Protocol 2 step 16 and Supplementary Table 4'
        tag_primer = g.input(key+'_tag_read_primer', 'Ad1_seq' if key=='ad1' else 'Ad2_seq',
                             K.OLIGO, state=SEQ1 if key=='ad1' else SEQ2, source=acquisition_source)
        breakpoint_primer = g.input(key+'_breakpoint_read_primer', 'Illum_seq_r',
                                    K.OLIGO, state=SEQBP, source=acquisition_source)
        loaded = g.product(key+'_paired_acquisition', 'Library with separate tag and breakpoint primer inputs',
                           K.LIBRARY, state=y.state)
        handoff = key+'_acquisition'
        g.react(handoff, 'Submit size-selected library with the named paired-end sequencing primers',
                S.GENERIC, ((y, R.TEMPLATE), (tag_primer, R.STRUCTURAL),
                        (breakpoint_primer, R.STRUCTURAL), (device, R.CONDITION)),
                (loaded,), changes_molecule=False, source=acquisition_source)
        g.declare_reviewed_scope((tag_primer.id,breakpoint_primer.id,handoff,loaded.id),acquisition_source)
        g.sequence(loaded, SequencingPlan(
            library=amplicon,
            primers=(sp.custom('Read 1', tag_primer.label, SEQ1 if key == 'ad1' else SEQ2,
                               acquisition_source),
                     sp.custom('Read 2', 'Illum_seq_r', SEQBP, acquisition_source)),
            acquired_roles=('Read 1', 'Read 2'),
            read_lengths={'Read 1': 20, 'Read 2': 76},
            read_uses={'Read 1': 'extract', 'Read 2': 'include'},
            limitation='Published Supplementary Protocol 2, Step 16. Read 1 supplies the '
                       'native tag for computational grouping. Read 2 supplies the breakpoint '
                       'sequence assembled within those groups. The library is assembled from the '
                       'Table 4 orders; the tag-to-breakpoint distance varies within the size fraction.'))
    g.declare_reviewed_scope(REVIEWED_TARGETS, SOURCE)
    g.add_source_item(SourceItem('unassembled_source','Full molecular/read geometry and remaining original scope',LIMIT))
    g.cover_source_item(SourceCoverage(
        'unassembled_source', 'modelled', 'ad1_paired_acquisition',
        '2026-12-21 review of the published SI (Protocol 2 Steps 8d and 9–16, Table 4): the '
        'Ad1, Ad2 and tag-pairing libraries are drawn from the printed primer and sequencing-oligo '
        'orders. Native intervals stay placeholders; the PMC NIHMS copy of the SI is superseded.'))
    return g

# Protocol 2, Steps 1–8: source preparation, selection, and bottleneck.
REVIEWED_TARGETS = tuple("""
    dna bioruptor shear shear_cleanup_selection shear_cleanup endit repair1
    repair1_cleanup_selection repair1_cleanup input_size_selection input_size
    taq datp atail1 atail1_cleanup_selection atail1_cleanup tag_adapters
    quick_ligase tag_ligation ligated_size_selection ligated_size bottleneck
    ad1_amp ad2_amp bottleneck_pcr_polymerase bottleneck_pcr_dntps
    bottleneck_pcr_buffer bottleneck_pcr_sybr bottleneck_pcr
    bottleneck_cleanup_selection bottleneck_cleanup
    metagenomic_resizing metagenomic_resizing_selection
    after_resizing_pcr_polymerase after_resizing_pcr_dntps after_resizing_pcr_buffer
    after_resizing_pcr_sybr after_resizing_pcr resized_pcr_cleanup_selection resized_pcr_cleanup
    bulk_input bulk_reamp_allocate bulk_reamp_polymerase bulk_reamp_dntps
    bulk_reamp_buffer bulk_reamp_sybr bulk_reamp_pool bulk_cleanup_selection bulk_cleanup
    readout_split f1 f2 merge_r rbp iproof_stock iproof_inventory iproof_sybr
    merging_pcr merging_qc merging_handoff merging_library
    concatemerize reshear reshear_cleanup_selection reshear_cleanup repair2
    repair2_cleanup_selection repair2_cleanup atail2 atail2_cleanup_selection atail2_cleanup
    breakpoint_adapter breakpoint_ligation breakpoint_cleanup_selection breakpoint_cleanup
    breakpoint_quant_allocation breakpoint_qubit_kit breakpoint_quant breakpoint_ligation_allocate
    end_pcr_split
""".split())
# Fixed replicate counts from Steps 8c and 14; endpoint preparation from Steps 14–16.
REVIEWED_TARGETS += tuple(f'bulk_reamp_{i}' for i in range(8))
REVIEWED_TARGETS += tuple(
    f'{end}_{suffix}' for end in ('ad1', 'ad2')
    for suffix in (
        'readout_pcr_allocate', 'readout_pcr_polymerase', 'readout_pcr_dntps',
        'readout_pcr_buffer', 'readout_pcr_sybr', 'readout_pcr_0', 'readout_pcr_1',
        'readout_pcr_2', 'readout_pcr_3', 'readout_pcr_pool', 'pcr_cleanup_selection',
        'pcr_cleanup', 'readout_size_selection', 'readout_size', 'final_pcr_polymerase',
        'final_pcr_dntps', 'final_pcr_buffer', 'final_pcr_sybr', 'final_pcr',
        'final_cleanup_selection', 'final_cleanup', 'final_cleanup_kept',
    )
)


def render_page():
    from protocol_views import SequencingReadout

    graph = protocol_graph()
    ad1 = 'ad1_paired_acquisition'
    ad2 = 'ad2_paired_acquisition'
    start = workflow_from_protocol_graph(graph, 'readout_split_0',
                                         stop_steps={'readout_split'}).initial
    route = Workflow(MolecularState('Amplified tagged fragments from the lake-sediment library',
                                     start.rows), track_graph=False)
    for key, title, caption in (
        ('concatemerize_product', 'Tagged duplexes join end to end',
         'Blunt ligation puts amplified fragments into concatemers. The view follows one joint '
         'where an Ad1-started product meets a neighbouring product.'),
        ('repair2_product', 'Shearing places a new breakpoint downstream of the tag',
         'The resheared fragment keeps Ad1 and the native tag near one end. The bases at '
         'the new breakpoint remain open.'),
        ('atail2_product', 'Taq adds a 3′ dA to each end of the duplex',
         'The opposed overhangs prepare the fragment for the T-tailed breakpoint adapter.'),
        ('breakpoint_ligation_product', 'The breakpoint adapter joins the new end',
         'The ligated strand supplies the local contact for the common reverse PCR primer.'),
        ('ad1_readout_pcr_pooled', 'The Ad1-specific PCR copies the breakpoint region',
         'Illum_amp_f_Ad1 primes inside Ad1, so only tag-end fragments are amplified. '
         'The isolated view shows one breakpoint-side daughter.'),
        ('ad1_final_pcr_product', 'The size-selected library carries P5 and P7',
         'INFERRED — the 300–450 bp fraction is reamplified with the same primers. Each copy '
         'places the native tag after Ad1_seq and the breakpoint after Illum_seq_r.'),
    ):
        route.react(title, graph.materials[key].state.rows(), name=title, note=caption)
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    pairing = SequencingReadout(
        'merging_library', caption='INFERRED — tag-pairing library and sequencing primers')
    return '\n'.join((
        head(TITLE), f'<main class="wrap"{complete}><h1>'+TITLE+'</h1>',
        '<p><a href="01_subassembly.html">Research notes</a></p>',
        info('Subassembly groups short reads by the native end sequence (tag) of each long '
             'fragment, then assembles the long fragment from reads that start at random '
             'breakpoints. Read 1 reports the tag and Read 2 the breakpoint. '
             '<a href="#sequencing-readout">Sequencing readout</a>.'),
        info(LIMIT),
        '<h2>From the tagged stock to the Ad1 subassembly library</h2>',
        workflow_panel(route),
        '<details><summary>Full Ad1 preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, ad1)), '</details>',
        '<details><summary>Ad2 tag-end branch</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, ad2)), '</details>',
        '<details><summary>Independent tag-pairing preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'merging_library')), '</details>',
        SequencingReadout(
            ad1,
            note='Published Supplementary Protocol 2, Step 16, Ad1 branch of the lake-sediment '
                 'preparation. Primer orders come from Supplementary Table 4; the assembled '
                 'library is inferred from them. The Ad2 branch is read the same way with Ad2_seq.',
            caption='INFERRED — Ad1 subassembly library and sequencing primers',
            after_html=info(
                'The lake-sediment archive stores 20- and 76-base mates from an Illumina Genome '
                'Analyzer II and does not separate the Ad1 and Ad2 libraries. '
                f'<a href="{META_SUBASSEMBLY.source_url}">{META_SUBASSEMBLY.accession}</a>'),
        ).render(graph),
        '<details><summary>Tag-pairing library readout</summary>',
        info('This separate library reads a native end on each mate, so the two ends of '
             'one long fragment can be associated. Each mate is 36 bases.'),
        pairing.render_library(graph), '</details>',
        '<details><summary>Native tag placement</summary>',
        panel(native_tag_scene().rows(), caption='Native fragment-end identifier'), '</details></main>',
    ))

def selftest():
    import xml.etree.ElementTree as ET
    from checks import Check, Source, have
    from storage import sources_root
    c=Check();g=protocol_graph();c('Graph complete and page marked','data-protocol-complete="true"' in render_page(),g.publishable)
    c('Merging branch derives from preconcatemer aliquot',g.steps['merging_pcr'].inputs[0].material,'readout_split_1')
    c('ReadoutPCRs physically separate',[i.material for i in g.steps['end_pcr_split'].inputs],['breakpoint_cleanup_kept'])
    c('Bulk pool uses independently produced Step 8c reactions',
      len({g.producer_of(p.material).id for p in g.steps['bulk_reamp_pool'].inputs}), 8)
    c('Each endpoint pool uses four independent reactions',
      [len({g.producer_of(p.material).id for p in g.steps[key + '_readout_pcr_pool'].inputs})
       for key in ('ad1', 'ad2')], [4, 4])
    c('Native tag not marked random synthesis',native_tag_scene().strands['tag'].segs[0].feature.encoding,'unknown')
    repaired = g.materials['repair2_product'].state
    tailed = g.materials['atail2_product'].state
    c('Breakpoint repair precedes opposed 3′ dA tailing on the same duplex',
      (tuple(repaired.strands), tuple(tailed.strands),
       tuple(strand.segs[-1].top for strand in tailed.strands.values()),
       any(port.role is R.NUCLEOTIDES for port in g.steps['atail2'].inputs)),
      (('top', 'bottom'), ('top', 'bottom'), ('A', 'A'), True))

    p=sources_root()/Path(__file__).resolve().parents[1].name/SI
    if p.exists():
        source=''.join(p.read_text().split()).upper()
        for o in OLIGOS.values():c('PublishedTable4 '+o.name,o.ordering().upper() in source,True)
        c('Source breakpoint phosphorothioate',BP[:-1]+'*'+BP[-1] in source,True)
    else:c.skip('PublishedTable4 transcriptions','External original unavailable')
    archive = Source(sources_root() / Path(__file__).resolve().parents[1].name
                     / 'sra-SRA010316-packages.xml', 'https://www.ncbi.nlm.nih.gov/sra/SRA010316')
    if have(c, archive):
        packages = ET.parse(archive.path).findall('.//EXPERIMENT_PACKAGE')
        for layout, experiment, alias in (
            (META_SUBASSEMBLY, 'SRX015071', 'metaGSA'),
            (META_PAIRING, 'SRX015076', 'metaGSApairing'),
        ):
            package = next(package for package in packages
                           if package.find('./EXPERIMENT').get('accession') == experiment)
            run = package.find(f".//RUN[@accession='{layout.accession}']")
            c(f'{alias} archive matches the named preparation and stored mates',
              (package.findtext('.//LIBRARY_NAME'), package.findtext('.//INSTRUMENT_MODEL'),
               [(int(read.get('average')), float(read.get('stdev')))
                for read in run.findall('./Statistics/Read')]),
              (alias, 'Illumina Genome Analyzer II', [(length, 0) for _, length in layout.reads]))
    c.report()
