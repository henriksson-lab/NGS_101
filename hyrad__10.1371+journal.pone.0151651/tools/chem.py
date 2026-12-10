"""Private partial hyRAD donor-probe factory and butterfly target-library capture."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp, workflow_from_protocol_graph, workflow_panel
import seqprimers as sp
from illumina import P5,P7
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
from endprep import blunt_duplex_scene
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,DetailView,Terminal,Disposition,SourceItem,SequencingPlan
PAGE_FILE = 'hyrad.html'
AUTHORITY = ('Published PMC4801390 Methods and Table 3. References 15 and 24 reviewed '
             'for second-strand design and P1 adapter/primer architecture.')
ORDERS={'RAD-P1.1': 'ACACTCTTTCCCTACACGACGCTCTTCCGATCTxxxxxxCCTGCA', 'RAD-P1.2': 'GGxxxxxxAGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT', 'RAD-P2.1': 'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT', 'RAD-P2.2': 'TAAGATCGGAAGAGCGAGAACAA', 'P1.1': 'ACACTCTTTCCCTACACGACGCTCTTCCGATCTxxxxxx', 'P1.2': 'xxxxxxAGATCGGAAGAGC', 'P2': 'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTCCCCC', 'ILLPCR1': 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTT', 'ILLPCR2_01': 'CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCAGACGTGTGC', 'ILLPCR2_02': 'CAAGCAGAAGACGGCATACGAGATACATCGGTGACTGGAGTTCAGACGTGTGC', 'ILLPCR2_03': 'CAAGCAGAAGACGGCATACGAGATGCCTAAGTGACTGGAGTTCAGACGTGTGC', 'ILLPCR2_04': 'CAAGCAGAAGACGGCATACGAGATTGGTCAGTGACTGGAGTTCAGACGTGTGC', 'ILLPCR2_05': 'CAAGCAGAAGACGGCATACGAGATCACTGTGTGACTGGAGTTCAGACGTGTGC', 'ILLPCR2_06': 'CAAGCAGAAGACGGCATACGAGATATTGGCGTGACTGGAGTTCAGACGTGTGC', 'ILLPCR2_07': 'CAAGCAGAAGACGGCATACGAGATGATCTGGTGACTGGAGTTCAGACGTGTGC', 'ILLPCR2_08': 'CAAGCAGAAGACGGCATACGAGATTCAAGTGTGACTGGAGTTCAGACGTGTGC', 'ILLPCR2_09': 'CAAGCAGAAGACGGCATACGAGATCTGATCGTGACTGGAGTTCAGACGTGTGC', 'ILLPCR2_10': 'CAAGCAGAAGACGGCATACGAGATAAGCTAGTGACTGGAGTTCAGACGTGTGC', 'ILLPCR2_11': 'CAAGCAGAAGACGGCATACGAGATGTAGCCGTGACTGGAGTTCAGACGTGTGC', 'ILLPCR2_12': 'CAAGCAGAAGACGGCATACGAGATTACAAGGTGACTGGAGTTCAGACGTGTGC', 'BO1.P5.F': 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT', 'BO2.P5.R': 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT', 'BO3.P7.F': 'CAAGCAGAAGACGGCATACGAGATIIIIIIGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT', 'BO4.P7.R': 'AGATCGGAAGAGCACACGTCTGAACTCCAGTCACIIIIIIATCTCGTATGCCGTCTTCTGCTTG'}
SOURCE_OLIGO_EXCEPTIONS={k:'PublishedTable3actualPDFp7 prints six literalx positions for an unassigned inline samplebarcode; generic source guard normalizes modeled window toN6 but source parser doesnot retainx6. Whole printed sourceorder fixture plus actual Table3 originalimage verify allflanks/windowwidth. Narrow sourceformattingexception only; noselectedbarcode or molecularproduct asserted.'for k in ('rad_p1_a','rad_p1_b','target_p1_a','target_p1_b')}
INDEXES=tuple(ORDERS['ILLPCR2_'+str(i).zfill(2)][len(P7):len(P7)+6]for i in range(1,13))
def segments(name):
    text=ORDERS[name]
    if 'xxxxxx'in text:
        a,b=text.split('xxxxxx');return([Segment('source5arm',a)]if a else[])+[Segment('samplebarcode','xxxxxx',placeholder=True,feature=feature('hyrad.inline_sample','sample_index','unknown',note='SourceX6inlinebarcode, assignedsampleunknown; notUMI'))]+([Segment('source3arm',b)]if b else[])
    if name.startswith('ILLPCR2_'):
        return[Segment('canonicalP7',P7),Segment('PCRsampleindex',text[len(P7):len(P7)+6],feature=feature('hyrad.pcr_sample','sample_index','whitelist',whitelist='PublishedTable3ILLPCR2_01–12')),Segment('sourcePCR3body',text[len(P7)+6:])]
    if 'IIIIII'in text:
        a,b=text.split('IIIIII');return[Segment('source5body',a),Segment('sixphysicalinosines','IIIIII',placeholder=True,length_bp=6,note='SourceI=inosine nucleotide, notUMI/randomN'),Segment('source3body',b)]
    if text.startswith(P5):return[Segment('canonicalP5',P5),Segment('wholeprintedsource3body',text[len(P5):])]
    return[Segment('wholeprintedsourcebody',text)]
def oligo_scene(name):
    sc=Scene();sc.strand('oligo',segments(name));return sc
def seq(sc):return ''.join(s.top for st in sc.strands.values()for s in st.segs)
def adapter_scene(which='rad_p1'):
    sc=Scene()
    if which=='rad_p1':
        top=ORDERS['RAD-P1.1'];bot=ORDERS['RAD-P1.2'];n=len(top.split('xxxxxx')[0])
        sc.strand('top',[Segment('pairedprefix',top[:n]),Segment('barcode','xxxxxx',placeholder=True,feature=feature('hyrad.inline_sample','sample_index','unknown')),Segment('pairedCC','CC'),Segment('3TGCA','TGCA')])
        sc.anneal('bottom',[Segment('pairedGG','GG'),Segment('barcode','xxxxxx',placeholder=True,feature=feature('hyrad.inline_sample','sample_index','unknown')),Segment('prefixcomplement',bot[8:])],to='top',pair=('prefixcomplement','pairedprefix'))
        sc.ligation_end('top','3TGCA',kind='cohesive',polarity='3-prime',text='SourceSbfI-compatible terminal3TGCA; exactoccupiedDNA/adaptor5Pstatesunassembled')
    elif which=='rad_p2':
        top=ORDERS['RAD-P2.1'];bot=ORDERS['RAD-P2.2'];core=revcomp(bot[2:15])
        if not top.endswith(core):raise ValueError('SourceRADP2pairedcoredoesnotmatch')
        sc.strand('top',[Segment('Y5arm',top[:-13]),Segment('pairedcore',core)])
        sc.anneal('bottom',[Segment('5TA','TA'),Segment('corecomplement',bot[2:15]),Segment('Y3arm',bot[15:])],to='top',pair=('corecomplement','pairedcore'),unpaired=('Y3arm',))
        sc.ligation_end('bottom','5TA',kind='cohesive',polarity='5-prime',text='SourceMseI-compatible5TA; wholeligationproductunassembled')
    elif which=='shotgun_p1':
        top=ORDERS['P1.1'];bot=ORDERS['P1.2'];core=revcomp(bot[6:])
        sc.strand('top',[Segment('Y5arm',top[:-19]),Segment('pairedcore',core),Segment('barcode','xxxxxx',placeholder=True,feature=feature('hyrad.inline_sample','sample_index','unknown'))])
        sc.anneal('bottom',[Segment('barcode','xxxxxx',placeholder=True,feature=feature('hyrad.inline_sample','sample_index','unknown')),Segment('corecomplement',bot[6:])],to='top',pair=('corecomplement','pairedcore'))
        sc.ligation_end('top','barcode',kind='blunt',text='Sourceadapterpairedbluntclass; sourceDNA5P/bluntpreparationknown, wholeendmods/productunassembled')
    else:raise ValueError('Selectsourceadapter')
    return sc
def p2_tail_window(*, anneal_primer=True):
    body, footprint = ORDERS['P2'][:-5], ORDERS['P2'][-5:]
    scene = Scene()
    region = Segment('riboguanosine tail window', revcomp(footprint), inferred=True)
    scene.strand('target', [Segment('Genomic DNA', 'XXXXXXXX', placeholder=True), region],
                 label='INFERRED genomic strand with a regional rG tail')
    if anneal_primer:
        scene.anneal('P2', [Segment('P2 arm', body), Segment('P2 C footprint', footprint)],
                     to='target', pair=('P2 C footprint', region.name))
    scene.note('target', 'The cited Tin shotgun method assigns riboguanosine. '
                         'The five-base window reflects the P2 footprint. The full tail length is open.')
    return scene


def target_ligation_product(blunted):
    arm, barcode = segments('P1.1')
    genomic = blunted.strands["top"].segs
    scene = Scene()
    scene.strand('joined',[arm, barcode, *genomic],
                 label='INFERRED selected P1-to-target strand')
    scene.junction('joined',barcode.name, genomic[0].name, 'P1 3′ hydroxyl to target 5′ phosphate')
    return scene


def target_pcr_reference(ligated=None):
    """Conditional filled target with the two source-local adapter bodies."""
    if ligated is None:
        p1_body, barcode = segments('P1.1')
        insert = Segment('Target insert (symbolic length)', 'NNNNNNNN', placeholder=True)
    else:
        p1_body, barcode, insert = ligated.strands['joined'].segs
    p2_body = ORDERS['P2'][:-5]
    reverse = ORDERS['ILLPCR2_01']
    template = Construct([
        Segment(p1_body.name, p1_body.top, inferred=True),
        barcode,
        insert,
        Segment('Copied P2 body', revcomp(p2_body), inferred=True),
    ], name='Conditional filled target duplex')
    return PCRGeometry.exact(
        template, PCRPrimer('ILLPCR1', ORDERS['ILLPCR1'], anneal_nt=26),
        PCRPrimer('ILLPCR2_01 (reference member)', reverse, anneal_nt=len(reverse) - len(P7) - 6),
        statement='Conditioned on both P1 fill-in and P2 copying. The printed ILLPCR1 '
                  'and one source ILLPCR2 member have contiguous 3′ matches in this '
                  'reference geometry. Actual molecules and sample index are unassigned.')


def conditional_capture_amplicon():
    reference = target_pcr_reference()
    left, barcode, insert, right = reference.template.segments
    left_remainder = left.top[reference.forward_hit.end:]
    right_start = reference.template.span(right.name)[0]
    right_remainder = right.top[:reference.reverse_hit.start - right_start]
    return Construct((
        Segment('ILLPCR1 and retained P1 interval', ORDERS['ILLPCR1'] + left_remainder, inferred=True),
        barcode,
        insert,
        Segment('Retained P2 interval', right_remainder, inferred=True),
        *complement_segments(segments('ILLPCR2_01')),
    ), name='Conditional capture PCR product with the ILLPCR2_01 reference member')


def unknown_scene():
    sc=Scene();sc.strand('unassembled',[Segment('wholeoccupiedmolecules','[unassembled]',placeholder=True)]);return sc
def index_scene(index=None):
    if index is not None and index not in INDEXES:raise ValueError('Indexmustbesource-listed')
    sc=Scene();body=ORDERS['ILLPCR2_01'];sc.strand('oligo',[Segment('canonicalP7',P7),Segment('sampleindex',index or'NNNNNN',placeholder=index is None,feature=feature('hyrad.pcr_sample','sample_index','whitelist',whitelist='PublishedTable3ILLPCR2_01–12')),Segment('sourcePCR3body',body[len(P7)+6:])]);return sc

def protocol_graph():
    g=ProtocolGraph('hyRAD sourcebutterfly intacttarget/probefactory preparation',authority=AUTHORITY,representation='published_instance')
    x=g.input('fresh_donor','ActualfreshdonorgDNAforRADprobes; exactgenome/individualunassigned',K.BIOLOGICAL,primary=True)
    def inp(k,label,kind=K.CONDITION,role=R.CONDITION,**kw):return g.input(k,label,kind,**kw),role
    def op(k,label,ports=(),kind=S.MAGIC,product='Actualsourceheterogeneousmixture; wholeproducts/endclasses/occupancy/recoveryunassembled',state=None,**kw):
        nonlocal x
        y=g.product(k+'_product',product,K.MOLECULAR,state=state)
        if k in ('rad_pcr','rad_other_pcr','target_pcr','capture_pcr'):
            kind=S.PCR;kw['geometry']=PCRGeometry.unavailable(x.state if x.state is not None else unknown_scene(),reason='The actual occupied precursor molecules and their complete amplicons remain unassigned.')
        if kind==S.MAGIC:kw.setdefault('reason','Positive sourceoperation; fulloccupiedmolecularproducts/endchemistry/yieldsunassembled, noabsenceclaim.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        g.react(k,label,kind,((x,R.TEMPLATE),)+tuple(ports),(y,),**kw);x=y
    def clean(k,label,*,state=None):
        nonlocal x
        y=g.product(k+'_kept','Actualretainedphysicalfraction; recovery/carryoverunassigned',K.MOLECULAR,state=state);w=g.product(k+'_waste','Actualremovedworkupfraction',K.WASTE)
        g.react(k,label,S.CLEANUP,((x,R.TEMPLATE),inp(k+'_conditions',label)),(y,w));g.discard(w,'Actualworkupfractions; no perfectpurityclaim');x=y
    def alloc(k,label,rest='Untransferredstock; quantity/fateunassigned',qc=False):
        nonlocal x
        y=g.product(k+'_used',label,K.QC if qc else K.MOLECULAR,state=x.state);r=g.product(k+'_rest',rest,K.MOLECULAR,state=x.state)
        g.react(k,label,S.SPLIT,((x,R.TEMPLATE),),(y,r));g.mark_terminal(Terminal(y.id if qc else r.id,Disposition.QC if qc else Disposition.UNRESOLVED,label if qc else rest));x=r if qc else y
    def supplies(k,label,spec,prepared=False):
        st=g.input(k,label,K.MOLECULAR);out=[];ports=[]
        for item in spec:
            suffix,kind,role,text=item[:4];m=g.product(k+'_'+suffix,text,kind,state=item[4]if len(item)>4 else None);out.append(m);ports.append((m,role))
        g.react(k+'_components','CopresentcomponentsofONEactualpreparedstock'if prepared else'Actualrecipeinventorygrouping; packaging/stockcountunassigned',S.GENERIC,((st,R.TEMPLATE),),tuple(out),changes_molecule=False);return tuple(ports)
    def anneal(k,one,two,which):
        a=g.input(k+'_a','SourceTable3 '+one,K.OLIGO,state=oligo_scene(one));b=g.input(k+'_b','SourceTable3 '+two,K.OLIGO,state=oligo_scene(two));p=g.product(k+'_stock','Actualannealedsourceadapterstock; occupancynotperfect',K.ADAPTER,state=adapter_scene(which))
        g.react(k+'_anneal','Source95Cheat/gradualcoolannealing',S.HYBRIDIZATION,((a,R.TEMPLATE),(b,R.STRUCTURAL),inp(k+'_conditions','Sourceannealingconditions; amount/untransferredstockunassigned')),(p,))
        used=g.product(k+'_used','Actualadapterallocation; samestockcomponentclasses, amountperselectedreaction',K.ADAPTER,state=p.state);rest=g.product(k+'_rest','Unusedannealedadapterstock; amountunassigned',K.ADAPTER,state=p.state)
        g.react(k+'_split','Allocateactualannealedstock, notrepeatfreshstrands',S.SPLIT,((p,R.TEMPLATE),),(used,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Unusedannealedadapterstock'));return used
    def pcr_supplies(k,label,prepared=False):
        return supplies(k,label,[('f',K.OLIGO,R.STRUCTURAL,'ActualwholeprintedILLPCR1, no canonicalrepair',oligo_scene('ILLPCR1')),('r',K.OLIGO,R.STRUCTURAL,'ActualsourceILLPCR2family; studyindexunassigned',index_scene()),('enzyme',K.CATALYST,R.CATALYST,'ActualsourceQ5HotStartenzymecomponent'),('nts',K.MOLECULAR,R.STRUCTURAL,'ActualsourcedNTPcomponent'),('buffer',K.CONDITION,R.CONDITION,'ActualsourceQ5buffer/remainingconditions')],prepared)
    alloc('donor_input','Actual6uldonorgDNAfor9uldigest')
    op('donor_digest','Source9ul/1UMseI/2USbfI-HF/CutSmart37C3h',(inp('msei','Actual1UMseI',K.CATALYST,R.CATALYST),inp('sbfi','Actual2USbfI-HF',K.CATALYST,R.CATALYST),inp('donor_buffer','Actual1xCutSmart')))
    clean('donor_clean','Source2xAMPure/elute10ulTris')
    p1=anneal('rad_p1','RAD-P1.1','RAD-P1.2','rad_p1');p2=anneal('rad_p2','RAD-P2.1','RAD-P2.2','rad_p2')
    op('rad_ligate','Source20ul/10DNA/.5uMeachRADadapter/400UT4ligase16C3h',((p1,R.STRUCTURAL),(p2,R.STRUCTURAL),inp('rad_ligase','Actual400UT4DNAligase',K.CATALYST,R.CATALYST),inp('rad_lig_buffer','Actual1xT4ligasebuffer')),kind=S.LIGATION,geometry=AdapterLigationGeometry.known('cohesive',adapter_scene('rad_p1'),adapter_scene('rad_p2'),statement='Table3sourceSbfI3TGCA/MseI5TAadapterendclasses; fullrestrictionfragmentmolecules/barcoderegisters/5Pstates/sealedproductsunassembled.'))
    clean('rad_clean','Source1xAMPure/Triselution')
    clean('rad_size','SourcePippinPrep270bptightselection; noperfectsizepurity')
    first_template=g.product('rad_first_template','Actualtemplatealiquotforone10ulRADPCRreaction; volumeunassigned',K.MOLECULAR)
    other_templates=g.product('rad_other_templates','ActualtemplatealiquotsforOTHERseparateRADPCRreactions; number/volumesempiricalandunassigned',K.MOLECULAR)
    unused_template=g.product('rad_unused_template','AnyunallocatedRADtemplate stock; existence/amountunassigned',K.MOLECULAR)
    g.react('rad_template_split','AllocateactualdistincttemplatecontributionsBEFOREseparatePCRreactions; nofixedreplicatecount',S.SPLIT,((x,R.TEMPLATE),),(first_template,other_templates,unused_template));g.mark_terminal(Terminal(unused_template.id,Disposition.UNRESOLVED,'AnyunallocatedRADtemplateisnotautomaticallyamplified'));x=first_template
    op('rad_pcr','SourceONE10ultotalPCR/.2mMdNTP/.6uMeachprimer/.2UQ5/30cycles98C20s60C30s72C40s',pcr_supplies('rad_pcr_supplies','ActualsuppliesforONEfinal10ulPCRrecipe; packagingunassigned'))
    alloc('rad_qubit','ActualQubitQCaliquotfromfirstPCR; exactamountunassigned',qc=True)
    alloc('rad_fragment_qc','ActualFragmentAnalyzerQCaliquotfromfirstPCR; exactamountunassigned',qc=True)
    first_product=x;x=other_templates
    op('rad_other_pcr','SourceOTHERactualseparate10ulPCRreactions: each.2mMdNTP/.6uMprimers/.2UQ5/same30cycleprogramme; reactioncountempirical',pcr_supplies('rad_other_pcr_supplies','ActualsuppliesforOTHERseparatePCRreactionarray; exactnumber/totalstockquantitiesunassigned'),product='ActualOTHERindependentlyamplifiedRADPCRproducts fromtheirallocatedtemplates; count/yields/wholeproductsunassembled')
    alloc('rad_other_qubit','ActualQubitQCaliquotsfromotherPCRproducts; exactamounts/countunassigned',qc=True)
    alloc('rad_other_fragment_qc','ActualFragmentAnalyzerQCaliquotsfromotherPCRproducts; exactamounts/countunassigned',qc=True)
    other_product=x
    pool=g.product('rad_pooled','ActualpooledDISTINCTRADPCRreactionproducts',K.MOLECULAR);g.react('rad_pool','PhysicallypooldistinctPCRproductsAFTERtheiractualQCaliquots',S.POOL,((first_product,R.TEMPLATE),(other_product,R.TEMPLATE)),(pool,));x=pool
    clean('rad_pool_clean','Source1xAMPureafterreplicatepool')
    ref=g.product('rad_reference_aliquot','ActualRADlibraryaliquotforMiSeqSE300reference; amountunassigned',K.MOLECULAR);probe=g.product('rad_probe_rest','ActualremainingRADlibrarystockforprobefactory',K.MOLECULAR)
    g.react('rad_branches','Actualaliquotsequenced/restconvertedtoprobes',S.SPLIT,((x,R.TEMPLATE),),(ref,probe));ref_lib=g.product('rad_reference_library','ActualsourceRADreferenceNGSlibrary; wholemoleculesunassembled',K.LIBRARY);g.react('rad_reference_load','SourcebutterflyRADreferenceMiSeqSE300',S.GENERIC,((ref,R.TEMPLATE),),(ref_lib,),changes_molecule=False);g.sequence(ref_lib,SequencingPlan(acquired_roles=('Read 1',), read_lengths={'Read 1': 300}, limitation='Butterfly RAD reference MiSeq branch; sequencing primer placement remains open.'));x=probe
    alloc('probe_redigest_input','Actual30ulofremainingRADstockper50ulredigest; replicatecountunassigned')
    op('adapter_strip', 'Digest the RAD library to remove adapter-bearing ends',
       (inp('strip_msei', '5 U MseI', K.CATALYST, R.CATALYST),
        inp('strip_sbfi', '10 U SbfI-HF', K.CATALYST, R.CATALYST),
        inp('strip_conditions', '50 µL in CutSmart, 37 °C for 3 h')),
       kind=S.DIGESTION,
       product='Redigested bait fragments, adapter-bearing fragments and carryover before cleanup')
    op('strip_heat', 'Heat-inactivate the restriction digest before bead cleanup',
       (inp('strip_heat_conditions', '65 °C for 20 min'),),
       kind=S.THERMAL_TREATMENT)
    clean('strip_clean','Source1.5xAMPure')
    bionick_source = ("Thermo Fisher BioNick Labeling System part 18247015, "
                      "revision 02/10/03, component table")
    enzyme_mix = inp('bionick_enzyme_mix', 'BioNick DNase I and DNA Polymerase I enzyme mix',
                     K.CATALYST, R.CATALYST, source=bionick_source)
    nucleotide_mix = inp('bionick_nt_mix', 'BioNick nucleotide mix including biotin-14-dATP',
                         K.MOLECULAR, R.STRUCTURAL, source=bionick_source)
    op('bionick', 'Nick-translate donor DNA into biotinylated DNA probes',
       (enzyme_mix, nucleotide_mix), kind=S.EXTENSION, source=bionick_source,
       product='Donor DNA probe preparation with biotinylated DNA; label positions unassigned')
    g.declare_reviewed_scope(('bionick_enzyme_mix', 'bionick_nt_mix', 'bionick'),
                             bionick_source)
    clean('probe_clean', 'Recover biotinylated DNA probes with the reported AMPure cleanup')
    alloc('probe_capture_allocation','Actual500–1000ngbiotinDNAprobesforcapture');bait=x
    target=g.input('target_gdna','SeparatesourcemuseumbutterflygDNA; exactDNAenddamages/identityunassigned',K.BIOLOGICAL,primary=True)
    intact=g.product('target_intact','Actualsourceintact/nonsonicatedaliquotselected',K.MOLECULAR);sonic=g.product('target_sonication_input','ActualotheraliquotforparallelCovaris300bpbranch',K.MOLECULAR)
    g.react('target_split','SourcesplitsindividualDNAintointactandsonicatedparallelpreparations',S.SPLIT,((target,R.TEMPLATE),),(intact,sonic));sonicated=g.product('other_sonicated','ActualotherCovaris~300bpaliquot; parallelfinishingoutside selectedtrace',K.MOLECULAR);g.react('other_sonication','SourceCovaris300bpbranch',S.FRAGMENTATION,((sonic,R.TEMPLATE),inp('covaris','Actualmechanicalsonicationconditions')),(sonicated,),reason='Positiveparallelbranch, exactendstates/otherlibraryconstructionoutside selectedintacttrace.');g.mark_terminal(Terminal(sonicated.id,Disposition.UNRESOLVED,'OtheractualsonicatedDNAstocknotmergedintoselectedintactlibrary'));x=intact
    alloc('target_input','Actual8ulDNAforPNK')
    op('target_denature', 'Denature the selected target DNA and chill it before PNK',
       (inp('target_denaturation_conditions', 'Source 95 °C for 10 min followed by ice'),),
       kind=S.THERMAL_TREATMENT, product='Denatured target DNA entering phosphorylation')
    op('target_pnk','Phosphorylate the denatured target DNA in the reported PNK reaction',(inp('pnk','Actual10UT4PNK',K.CATALYST,R.CATALYST),inp('pnk_conditions','Actual1xPNKbuffer; sourceexplicitly5primephosphorylatesDNA')),kind=S.PHOSPHORYLATION,product='Source5P-treatedDNAclassplusunreactedclasses; exactoccupiedendsunassembled')
    op('target_pnk_stop', 'Heat-inactivate PNK before cleanup',
       (inp('target_pnk_stop_conditions', 'Source 65 °C treatment for 20 min'),),
       kind=S.THERMAL_TREATMENT, product='Heat-stopped mixture retaining phosphorylated DNA')
    clean('pnk_clean','Source2xAMPure/elute10ulTris')
    op('tail','Source95C10minice/20ulTdT10U/4mMGTP/.25mMCoCl2/NEB4/37C30min70C10min',(inp('tdt','Actual10UTdT',K.CATALYST,R.CATALYST),inp('gtp','INFERRED riboguanosine triphosphate (GTP), following the cited Tin shotgun method',K.MOLECULAR,R.STRUCTURAL),inp('tail_conditions','ActualNEB4/cobaltconditions')),kind=S.TAILING,product='Inferred rG-tailed genomic strand class in the retained mixture; tail length and occupancy open',state=p2_tail_window(anneal_primer=False))
    g.annotate(DetailView(x.id,'INFERRED — P2 on the guanine-tail window',
                          'The five 3′ cytosines in the ordered P2 primer pair to a representative local window.',
                          state=p2_tail_window()))
    second=supplies('second_mix','ONEactual10ulsecondstrandmixaddedtoENTIRE20ulTdTmix',[('primer',K.OLIGO,R.STRUCTURAL,'Actual1ulP2atprinted15mM',oligo_scene('P2')),('polymerase',K.CATALYST,R.CATALYST,'Actual2ul5UulKlenowexo-minus'),('nts',K.MOLECULAR,R.STRUCTURAL,'Actual.6ul25mMeachdNTP'),('buffer',K.CONDITION,R.CONDITION,'Actual1ul10xNEB4/5.4ulwater')],prepared=True)
    op('second_strand','Sourcecarry20ulTdTmix+10ulsecondmix/23C3h75C20min',second,kind=S.EXTENSION)
    blunt=supplies('blunt_mix','Actual5ulbluntingmixaddedtocarriedsecondstrandreaction',[('polymerase',K.CATALYST,R.CATALYST,'Actual.2ul3UulT4DNApolymerase'),('bsa',K.MOLECULAR,R.STRUCTURAL,'Actual.35ul10mgmlBSAcarrier'),('conditions',K.CONDITION,R.CONDITION,'Actual.5ul10xNEB4/3.95ulwater')],prepared=True)
    blunt_target = blunt_duplex_scene(
        Construct([Segment('Selected copied museum DNA fragment', 'X' * 24,
                           placeholder=True, note='Variable genomic coordinates and length')]),
        label='Selected blunt target-library substrate',
        five_prime_phosphates=(True, None),
    )
    blunt_target.note('top', 'The original DNA strand supplies the phosphorylated P1-facing end. '
                      'The end chemistry of the copied strand remains unassigned.')
    op('blunt','SourceT4polymeraseblunting12C15min',blunt,kind=S.END_REPAIR,product='Source5P/blunt-treatedDNAclassplusotherclasses; whole5Pdistribution/productstrandsunassembled',state=blunt_target)
    clean('blunt_clean','Source2xAMPure/elute10ulTris',state=x.state)
    tp1=anneal('target_p1','P1.1','P1.2','shotgun_p1')
    op('target_ligate','Source20ul/10DNA/1ul25uMP1/400UT4ligase16Covernight',((tp1,R.STRUCTURAL),inp('target_ligase','Actualfresh400UT4DNAligase',K.CATALYST,R.CATALYST),inp('target_lig_buffer','Actual1xT4ligasebuffer')),kind=S.LIGATION,state=target_ligation_product(x.state),geometry=AdapterLigationGeometry.known('blunt',x.state,tp1.state,statement='Source5P-treatedbluntDNArecipientandlocallypairedP1endclass; adapterchemicalendmods/fullsealedproductunassembled.'))
    clean('target_lig_clean', 'Purify ligated target DNA with 1× AMPure', state=x.state)
    reference = target_pcr_reference(x.state)
    filled = Scene.duplex(list(reference.template),
                          label='INFERRED — conditional filled target duplex')
    filled.note('top', 'Selected reference after P1 fill-in and P2 copying. The native insert and product population remain unresolved.')
    op('bst_fill','Source40ul/20DNA/12UBst/.25mMdNTPeach/ThermoPol37C20min',(inp('bst','Actual12UBstpolymerase',K.CATALYST,R.CATALYST),inp('bst_nts','Actual.25mMdNTPeach',K.MOLECULAR,R.STRUCTURAL),inp('bst_conditions','Actual1xThermoPolbuffer')),kind=S.EXTENSION,state=filled)
    alloc('target_pcr_input','Actual10ulof40ulBstfillstock','Actualnominal30ulBstfillstocknottransferred; fateunassigned')
    carried_p1, target_barcode, target_insert, _ = x.state.strands['top'].segs
    left_remainder = carried_p1.top[reference.forward_hit.end:]
    representative_product = Scene.duplex([
        Segment('ILLPCR1 and retained P1 interval', ORDERS['ILLPCR1'] + left_remainder, inferred=True),
        target_barcode, target_insert,
    ], label='INFERRED — ILLPCR1-derived end and copied butterfly target')
    representative_product.note('top', 'The indexed opposite arm and whole native template class remain open.')
    op('target_pcr', 'Source10ultemplate+15ulpreparedmix:5buffer/.2dNTP/2.5primerpair/.5UQ5;25cycles98C10s60C20s72C25s',
       pcr_supplies('target_pcr_mix','ONEactual15ulpreparedQ5PCRmix; exactlistedcomponentvolumes/balanceunassigned',True),
       state=representative_product)
    g.annotate(DetailView('target_pcr', 'INFERRED — conditional target PCR contacts',
                          reference.statement, state=reference))
    alloc('target_gel_qc','ActualgelQCaliquotofPCR; amountunassigned',qc=True)
    clean('target_pcr_clean','Source.7xAMPure',state=x.state)
    alloc('target_pool_allocation','Actualequimolarsamplelibrarycontribution; amountunassigned')
    otherlibs=g.input('other_sample_libraries','Otheractualindependentlypreparedshotgunlibrarycontributions; quantities/identitiesunassigned',K.MOLECULAR)
    lp=g.product('shotgun_pool','Actualequimolarshotgunlibrarypool',K.MOLECULAR);g.react('shotgun_pooling','Physicallypoolactualsamplelibrarycontributions',S.POOL,((x,R.TEMPLATE),(otherlibs,R.TEMPLATE)),(lp,));x=lp
    alloc('capture_library_allocation','Actual500–1000ngshotgunlibrarypoolforcapture')
    blocks=[]
    for n in ('BO1.P5.F','BO2.P5.R','BO3.P7.F','BO4.P7.R'):
        blocks.append(inp(n.lower().replace('.','_'),'Actualsource2uM '+n,K.OLIGO,R.STRUCTURAL,state=oligo_scene(n),chemical_state={'source_ordering':ORDERS[n],'physical_inosine_positions':tuple(i for i,b in enumerate(ORDERS[n])if b=='I'),'I_meaning':'Sourcephysicalinosinenucleotide; Sceneplaceholderflagpermitsunsupportedletterdisplay, notuncertainsequence/randomUMI'}))
    op('hybridize','Source40ul6xSSC/50mMEDTA/1percentSDS/2xDenhardt/2uMeachBO/500–1000ngbaits+library/95C10min65C48h',((bait,R.STRUCTURAL),)+tuple(blocks)+(inp('hybridization_conditions','Actualbutterflycaptureconditions; grasshopperCot1notselected'),),kind=S.HYBRIDIZATION)
    bound=g.product('capture_bound','ActualM280-boundbiotinDNAprobe/librarycomplexes; incomplete/offtargetclassesunassigned',K.MOLECULAR);free=g.product('capture_supernatant','Actualremovedhybridizationsupernatant',K.WASTE)
    bead_stock = g.input('m280_stock', '10 µL Dynabeads M-280 suspension', K.MOLECULAR)
    washed_beads = g.product('m280_washed', 'TEN-washed M-280 beads', K.MOLECULAR)
    prewash_waste = g.product('m280_prewash_waste', 'Separated prewash solutions', K.WASTE)
    g.react('m280_prewash', 'Wash M-280 bead stock three times on a magnet', S.CLEANUP,
            ((bead_stock, R.TEMPLATE), inp('m280_ten', '200 µL TEN per wash')),
            (washed_beads, prewash_waste))
    g.discard(prewash_waste, 'Separated reagent prewash solutions.')
    beads = g.product('m280', 'M-280 beads resuspended in TEN', K.SELECTION)
    g.react('m280_resuspend', 'Resuspend washed beads in 200 µL TEN', S.GENERIC,
            ((washed_beads, R.TEMPLATE), inp('m280_resuspension', '200 µL TEN')),
            (beads,), changes_molecule=False)
    g.react('capture', 'Incubate hybridization mix with prepared beads for 30 min at room temperature',
            S.AFFINITY_CAPTURE, ((x, R.TEMPLATE), (beads, R.SELECTION)), (bound, free))
    g.discard(free, 'Separated capture supernatant.')
    x = bound
    for key, buffer in (('capture_wash_1x', '1× SSC twice'),
                        ('capture_wash_half', '0.5× SSC once'),
                        ('capture_wash', '0.1× SSC once')):
        clean(key, f'Wash with {buffer}, 200 µL per wash with 0.1% SDS, 15 min at 65 °C')
    eluate=g.product('target_eluate','Actual30ul80CwatereluatecontainsTARGETLIBRARYwashedOFFprobes',K.MOLECULAR);resid=g.product('probe_bead_residue','Actualprobe/beadresidue; laterfateunassigned',K.MOLECULAR)
    g.react('elute','Source30ul80Cwater10min targetlibraryrelease',S.EXTRACTION,((x,R.TEMPLATE),inp('elution_conditions','Actualsourcehotwaterelution')),(eluate,resid),reason='Sourcetargetlibraryelutesoffprobes; notclaimedbiotin-streptavidinbondcleavage, wholehybrid/offproductfatesunassembled.');g.mark_terminal(Terminal(resid.id,Disposition.UNRESOLVED,'Residualprobe/beadstocknotcapturePCRinput'));x=eluate
    alloc('capture_pcr_input','Actual15ulof30ulcaptureeluate','Actualremainingnominal15ulcaptureeluate; fateunassigned')
    op('capture_pcr','Source50ulPCR/15template/1UQ5/.2mMdNTP/.5uMeachprimer/25cycles98C10s60C20s72C25s',pcr_supplies('capture_pcr_supplies','Actualfinal50ulQ5PCRrecipeinventory; packagingunassigned'))
    clean('capture_pcr_clean','Source1xAMPure')
    alloc('final_pool_allocation','Actualequimolarcapture-librarycontribution; amountunassigned')
    others=g.input('other_capture_libraries','Otheractualcapture-enrichedlibrarycontributions; identities/amountsunassigned',K.MOLECULAR);fp=g.product('final_pool','Actualequimolarcapture-librarysequencingpool',K.MOLECULAR);g.react('final_pooling','Sourceequimolarlibrarypoolforsequencing',S.POOL,((x,R.TEMPLATE),(others,R.TEMPLATE)),(fp,));x=fp
    run_source = 'Published PMC4801390, Library sequencing, line 248, butterfly capture library'
    instrument = g.input('miseq', 'Illumina MiSeq, one lane for the butterfly capture libraries',
                         K.CONDITION, source=run_source)
    lib = g.product('captured_library', 'Butterfly hyRAD capture library at acquisition',
                    K.LIBRARY, state=x.state)
    g.react('load', 'Submit the pooled butterfly capture libraries to the MiSeq',
            S.GENERIC, ((x, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, 'load', lib.id), run_source)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 150, 'Read 2': 150},
        limitation='Butterfly capture MiSeq paired-end acquisition. The Methods distinguish '
                   'the capture libraries from the single-end RAD probe-precursor runs. '
                   'They describe demultiplexing and downstream deduplication, and specifically '
                   'describe adapter trimming for the RAD precursor reads. This does not '
                   'establish whether an untrimmed capture-library deposit is available. '
                   'Exact occupied amplicons, sequencing primers and separate index acquisition remain open.'))
    g.declare_reviewed_scope(
        ('fresh_donor', 'donor_input', 'msei', 'sbfi', 'donor_buffer', 'donor_digest',
         'donor_clean_conditions', 'donor_clean', 'rad_p1_a', 'rad_p1_b',
         'rad_p1_conditions', 'rad_p1_anneal', 'rad_p1_split',
         'rad_p2_a', 'rad_p2_b', 'rad_p2_conditions', 'rad_p2_anneal', 'rad_p2_split',
         'rad_ligase', 'rad_lig_buffer', 'rad_ligate', 'rad_clean_conditions',
         'rad_clean', 'rad_size_conditions', 'rad_size'),
        'Published hyRAD Methods, PMC4801390 lines 149–153 and Table 3. Donor digest, '
        'exact adapter orders, documented local workup and size selection. This assigns '
        'the selected study’s local operations; the precedent RAD methods remain to be checked.')
    g.declare_reviewed_scope(
        ('rad_template_split', 'rad_pcr_supplies', 'rad_pcr_supplies_components',
         'rad_pcr', 'rad_qubit', 'rad_fragment_qc', 'rad_other_pcr_supplies',
         'rad_other_pcr_supplies_components', 'rad_other_pcr', 'rad_other_qubit',
         'rad_other_fragment_qc', 'rad_pool', 'rad_pool_clean_conditions', 'rad_pool_clean',
         'rad_branches', 'rad_reference_load', 'rad_reference_library'),
        'Published hyRAD Methods, PMC4801390 lines 221–223 and 248. Separately amplified '
        'RAD products are checked and pooled before allocating distinct material to sequencing and probe production.')
    g.declare_reviewed_scope(
        ('probe_redigest_input', 'strip_msei', 'strip_sbfi', 'strip_conditions',
         'adapter_strip', 'strip_heat_conditions', 'strip_heat', 'strip_clean_conditions',
         'strip_clean', 'probe_clean_conditions', 'probe_clean', 'probe_capture_allocation'),
        'Published hyRAD Methods, PMC4801390 lines 223 and 244. The remaining RAD '
        'library is redigested for the probe route, recovered and allocated to capture.')
    g.declare_reviewed_scope(
        ('target_gdna', 'target_split', 'covaris', 'other_sonication'),
        'Published hyRAD Methods, PMC4801390 lines 228–230, selected intact butterfly target.')
    g.declare_reviewed_scope(
        ('target_input', 'target_denaturation_conditions', 'target_denature', 'pnk', 'pnk_conditions',
         'target_pnk', 'target_pnk_stop_conditions', 'target_pnk_stop', 'pnk_clean_conditions', 'pnk_clean'),
        'Published hyRAD Methods, PMC4801390 line 232, target phosphorylation and recovery.')
    g.declare_reviewed_scope(
        ('tdt', 'gtp', 'tail_conditions', 'tail', 'second_mix', 'second_mix_components', 'second_strand',
         'blunt_mix', 'blunt_mix_components', 'blunt', 'blunt_clean_conditions', 'blunt_clean'),
        'Published hyRAD Methods, PMC4801390 lines 234–236 and Table 3, '
        'tailing, second-strand reaction and blunt-end workup. Tin et al. 2014, Genomic shotgun '
        'library preparation and Second strand synthesis, support inferred riboguanosine.')
    g.declare_reviewed_scope(
        ('target_p1_a', 'target_p1_b', 'target_p1_conditions', 'target_p1_anneal', 'target_p1_split',
         'target_ligase', 'target_lig_buffer', 'target_ligate',
         'target_lig_clean_conditions', 'target_lig_clean', 'bst', 'bst_nts', 'bst_conditions', 'bst_fill'),
        'Published hyRAD Methods, PMC4801390 line 238 and Table 3, target P1 ligation and Bst fill-in. '
        'The source directs target P1 adapter annealing to its local RAD-probe protocol; '
        'complete duplex geometry and occupied contacts stay open.')
    g.declare_reviewed_scope(
        ('target_pcr_input', 'target_pcr_mix', 'target_pcr_mix_components', 'target_pcr',
         'target_gel_qc', 'target_pcr_clean_conditions', 'target_pcr_clean', 'target_pool_allocation',
         'other_sample_libraries', 'shotgun_pooling'),
        'Published hyRAD Methods, PMC4801390 line 240, target amplification, gel check, '
        'cleanup and equimolar combination.')
    g.declare_reviewed_scope(
        ('capture_library_allocation', 'bo1_p5_f', 'bo2_p5_r', 'bo3_p7_f', 'bo4_p7_r',
         'hybridization_conditions', 'hybridize', 'm280_stock', 'm280_ten', 'm280_prewash',
         'm280_resuspension', 'm280_resuspend', 'capture', 'capture_wash_1x_conditions',
         'capture_wash_1x', 'capture_wash_half_conditions', 'capture_wash_half',
         'capture_wash_conditions', 'capture_wash', 'elution_conditions', 'elute'),
        'Published hyRAD Methods, PMC4801390 line 244 and Table 3, selected butterfly '
        'hybridization, probe-bead capture and target eluate.')
    g.declare_reviewed_scope(
        ('capture_pcr_input', 'capture_pcr_supplies', 'capture_pcr_supplies_components',
         'capture_pcr', 'capture_pcr_clean_conditions', 'capture_pcr_clean',
         'final_pool_allocation', 'other_capture_libraries', 'final_pooling'),
        'Published hyRAD Methods, PMC4801390 line 246, post-capture Q5 amplification and pooling.')
    g.add_source_item(SourceItem('source_literals', 'P2 concentration, tail distribution and native primer landing',
                                 'The 2016 Methods print GTP and 15 mM P2. The directly cited Tin shotgun '
                                 'method supports a riboguanosine tail and prints 15 µM P2 at its own '
                                 'shotgun handoff. The actual hyRAD tail distribution, P2 concentration '
                                 'interpretation and full primer landing remain open.'))
    g.add_source_item(SourceItem('scope','Published2016selectedbutterflyintacttarget+RADprobefactory;twoactualsequencingbranches.','No2016equivalencetoupdatedGitHubchiasto/hyRAD; BioNick reagent classes are documented. Other RAD and capture procedural predecessors remain open. X6/indexessamplemeaning, BOsixIphysicalinosinesnotUMI.'))
    return g

def render_page():
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations, sequencing_limitation

    title = 'hyRAD'
    graph = protocol_graph()
    capture = graph.sequencing['captured_library']
    reference = graph.sequencing['rad_reference_library']
    return '\n'.join((
        head(title),
        '<main class="wrap"><h1>hyRAD</h1>',
        '<p><a href="01_hyrad.html">Research notes</a></p>',
        info('Private preview of the selected intact butterfly target library. '
             'Inferred diagrams show local geometry and a conditional filled PCR template. '
             'The occupied products and full read geometry remain unresolved.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The butterfly capture library uses two 150-base reads. On the '
        'conditional reference, Read 1 begins at the inline sample barcode '
        'and Read 2 begins in the genomic insert. The separate RAD library '
        'uses one 300-base read to provide reference sequences. The capture '
        'primer stocks and actual sample index acquisition remain open.</p>',
        sp.diagram(conditional_capture_amplicon(), (sp.TRUSEQ['R1'], sp.TRUSEQ['R2']),
                   caption='INFERRED — candidate Read 1 and Read 2 sites on the butterfly capture product.'),
        '<h2>From the butterfly library to the retained capture fraction</h2>',
        '<p>The target-library copy receives its barcode and copied P2 arm. '
        'The RAD-probe capture keeps complementary molecules. Target DNA '
        'is released from the probes, amplified, cleaned and pooled for sequencing.</p>',
        info('The hyRAD paper prints 15 mM for the P2 stock. The cited Tin shotgun '
             'method prints 15 µM for its own stock. The concentration used in hyRAD remains open.'),
        workflow_panel(workflow_from_protocol_graph(
            graph, 'target_ligate_product', stop_steps={'blunt_clean'})),
        workflow_panel(workflow_from_protocol_graph(
            graph, 'target_eluate', stop_steps={'capture_wash'})),
        workflow_panel(workflow_from_protocol_graph(
            graph, 'capture_pcr_clean_kept', stop_steps={'capture_pcr_input'})),
        '<details><summary>Capture and RAD reference read tables</summary>',
        sequencing_limitation(capture),
        sp.unresolved_read_content_table(
            capture.library, capture.limitation, capture.read_lengths, capture.acquired_roles,
            declared_only=True, read_uses=capture.read_uses),
        '<h3>Separate butterfly RAD reference acquisition</h3>',
        '<p>The RAD pool contributes a separate reference sequencing aliquot. '
        'The retained portion supplies the capture probes.</p>',
        sequencing_limitation(reference),
        sp.unresolved_read_content_table(
            reference.library, reference.limitation, reference.read_lengths, reference.acquired_roles,
            declared_only=True, read_uses=reference.read_uses),
        '</details>',
        '<details><summary>Full butterfly preparation and separate RAD aliquot</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'captured_library')),
        workflow_panel(workflow_from_protocol_graph(
            graph, 'rad_reference_library', stop_steps={'rad_branches'})),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();p=sources_root()/HERE.parent.name/'journal.pone.0151651_PMC4801390.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1371/journal.pone.0151651')):
        text=p.read_text();t=''.join(text.split())
        for name,order in ORDERS.items():c('WholeTable3ordering '+name,order in t,True)
        c('SourceGTPnotnormalized','4 mM GTP'in text,True)
        c('SourceP2literal15mM','P2 oligonucleotide (15 mM)'in text,True)
        c('SourceIphysicalinosine','I = inosine'in text,True)
    for which,top,bottom in [('rad_p1','RAD-P1.1','RAD-P1.2'),('rad_p2','RAD-P2.1','RAD-P2.2'),('shotgun_p1','P1.1','P1.2')]:
        sc=adapter_scene(which);c('Adapterwholeorders '+which,tuple(''.join(s.top for s in st.segs)for st in sc.strands.values()),(ORDERS[top],ORDERS[bottom]))
    try:index_scene('AAAAAA');bad=False
    except ValueError:bad=True
    c('Rejectunlistedindex',bad,True)
    c('Unknownstudyindexnotdegeneratesynthesis',index_scene().strands['oligo'].segs[1].placeholder,True)
    c('SecondstrandcarriesTdTmixture',g.steps['second_strand'].inputs[0].material,'tail_product')
    c('Secondstrandprimerfromsame10ulmix',g.producer_of('second_mix_primer').id,'second_mix_components')
    c('BluntBSAfromsameactualmix',g.producer_of('blunt_mix_bsa').id,'blunt_mix_components')
    c('TargetPCRuses10of40allocation',g.steps['target_pcr'].inputs[0].material,'target_pcr_input_used')
    c('Bstremainingstockretained',g.terminals['target_pcr_input_rest'].disposition,Disposition.UNRESOLVED)
    c('Probeconversionusesrestnotreference',g.steps['probe_redigest_input'].inputs[0].material,'rad_probe_rest')
    c('OtherPCRhasdistinctallocatedtemplate',g.steps['rad_other_pcr'].inputs[0].material,'rad_other_templates')
    c('FirstPCRhasdistinctallocatedtemplate',g.steps['rad_pcr'].inputs[0].material,'rad_first_template')
    c('PooltakesdistinctPCRproductsafterQC',set(p.material for p in g.steps['rad_pool'].inputs),{'rad_fragment_qc_rest','rad_other_fragment_qc_rest'})
    c('Actualreplicatesphysicallypooled',g.steps['rad_pool'].kind,S.POOL)
    c('CapturePCRuses15of30allocation',g.steps['capture_pcr'].inputs[0].material,'capture_pcr_input_used')
    c('Targetelutesoffbeadsnotprobesubstitution',g.steps['capture_pcr_input'].inputs[0].material,'target_eluate')
    c('ResidualprobesnotPCRinput',g.terminals['probe_bead_residue'].disposition,Disposition.UNRESOLVED)
    c('Parallelsonicatedbranchseparate',g.terminals['other_sonicated'].disposition,Disposition.UNRESOLVED)
    c('TwoactualNGSbranches',set(g.sequencing),{'rad_reference_library','captured_library'})
    c('Blockerinosinehasnomoleculeidentifier',next(s for s in oligo_scene('BO3.P7.F').strands['oligo'].segs if s.name=='sixphysicalinosines').feature,None)
    c('ActualI6physicaldescriptor',len(g.materials['bo3_p7_f'].chemical_state['physical_inosine_positions']),6)
    c('Wholecapturelibraryunassembled',g.materials['captured_library'].state,None)
    c('Privatepartial',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
