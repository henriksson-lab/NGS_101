"""Vendor-revision-owned native molecular declaration."""
from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo, revcomp
from illumina import P5, P7
import nextera as nx
from seqprimers import NEXTERA, custom, read_spec
from protocol_model import role
from protocol_graph import ProtocolGraph, MaterialKind as M, InputRole as I, StepKind as K, SequencingPlan, Disposition, Terminal
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
def recover(g,key,template,label,state=None,kind=M.MOLECULAR):
 reagent=g.input(key+'_selection',label,M.SELECTION)
 kept=g.product(key+'_retained','recovered '+template.label,kind,state=template.state if state is None else state)
 waste=g.product(key+'_waste','physically removed supernatant/washes or excluded bead fraction',M.WASTE)
 g.react(key,label,K.CLEANUP,((template,I.TEMPLATE),(reagent,I.SELECTION)),(kept,waste),changes_molecule=False)
 g.discard(waste,'Physical non-retained fraction; complete species-specific depletion is not inferred.')
 return kept

def pcr(g,key,template,state,label,forward,reverse,polymerase,geometry=None):
 product=g.product(key+'_product',label+' product',M.MOLECULAR,state=state)
 residual=g.product(key+'_residual','original-template and other co-carried molecular classes; recovery unassigned',M.MOLECULAR,state=template.state)
 inputs=[(template,I.TEMPLATE),(forward,I.STRUCTURAL),(polymerase,I.CATALYST)]
 if reverse is not None:inputs.insert(2,(reverse,I.STRUCTURAL))
 if geometry is None:
  geometry=PCRGeometry.unavailable(template.state,reason='Actual incoming native precursor is shown. First-cycle contacts and end geometry remain open.')
 g.react(key,label,K.PCR,inputs,(product,residual),geometry=geometry)
 g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'PCR does not chemically erase original templates or physically purify co-carried polymers; later recovery is unassigned.'))
 return product


def population(*rows):
 sc=Scene()
 for key,parts,label in rows:sc.strand(key,tuple(parts),label=label)
 return sc
def mol(label,*parts):return population(('molecule',parts,label))
def op(g,key,label,kind,x,state,catalyst=None,condition=None):
 inputs=[(x,I.TEMPLATE)]
 if catalyst:inputs.append((catalyst,I.CATALYST))
 if condition:inputs.append((condition,I.CONDITION))
 out=g.product(key+'_out',label,M.MOLECULAR,state=state)
 g.react(key,label,kind,inputs,(out,),**({'changes_molecule':False} if kind==K.GENERIC else {}))
 return out
def unresolved(g,x,reason):g.mark_terminal(Terminal(x.id,Disposition.UNRESOLVED,reason))
def finish(g,x,key,label,reads):
 lib=g.product(key,label,M.LIBRARY,state=x.state)
 g.react(key+'_retain','Retain '+label,K.GENERIC,((x,I.TEMPLATE),),(lib,),changes_molecule=False)
 g.sequence(lib,SequencingPlan(**reads))
 return lib
def manual_scope(g):
 # This protocol-owned graph explicitly enumerates the inspected native stages.
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
SOURCE_OLIGO_EXCEPTIONS={'dt':'Native DT is exactly the lowercase IUPAC-VN string in publishedKeyResources; whole-strand source transcription test verifies it. Sourceguard does not match this bundle extraction; no absence inference.'}
TITLE='TARGET-seq — full-length transcriptome and targeted genotype'
NOTES='01_target-seq.html'
SOURCE='Rodriguez-Meira et al. MolecularCell2019 doi:10.1016/j.molcel.2019.01.009; publishedPMC6436961 STARMethods/keyresources; originalmmc1 full-length96well protocol; mmc3TableS2.'
DT_HEAD='AAGCAGTGGTATCAACGCAGAGTAC'
DT=(Segment('OligodT ISPCR handle',DT_HEAD),Segment('oligo dT','T'*30),Segment('VNanchor','VN',placeholder=True))
TSO_BASES='AAGCAGTGGTATCAACGCAGAGTACATGGG'
ISPCR='AAGCAGTGGTATCAACGCAGAGT'
CS1='ACACTGACGACATGGTTCTACA'
CS2='TACGGTAGCAGAGACTTGGTCT'
JAK2_PREAMP_FWD = 'CCAAAGCACATTGTATCCTCATCT'
JAK2_PREAMP_REV = 'CACTGACACCTAGCTGTGATCCT'
JAK2_NESTED_FWD = 'TTATGGACAACAGTCAAACAACAA'
JAK2_NESTED_REV = 'AAAGGCATTAGAAAGCCTGTAGT'
CELL=feature('target_cell_barcode','cell_barcode','unknown',
             note='10-base Access Array cell index; CS2 side inferred from the same kit')
SAMPLE=feature('transcriptome_i5','sample_index','unknown')
SAMPLE7=feature('transcriptome_i7','sample_index','unknown')
PE_REFERENCE_SOURCE = (
    'Rodriguez-Meira et al., 2019, Targeted NGS Single-Cell Genotyping and Key Resources. '
    'STAR Protocols PMC10641301 Part 5 confirms the same single-direction kit placement. '
    'The compatible PE arms are printed in Scientific Data 2017, DOI 10.1038/sdata.2017.120, p. 3.'
)
XT_REFERENCE = (
    '2019 TARGET-seq, STAR Methods and Supplemental Experimental Procedures steps 25–35; '
    'Illumina Adapter Sequences #1000000002694 v11, Nextera transfer arms and index primers.'
)
XT_I5 = Construct((Segment('P5', P5, 'p5', inferred=True),
                   Segment('i5', 'N' * 8, 'idx', placeholder=True, feature=SAMPLE),
                   Segment('S5', nx.S5, 'r1', inferred=True)), name='Nextera i5 primer family')
XT_I7 = Construct((Segment('P7', P7, 'p7', inferred=True),
                   Segment('i7', 'N' * 8, 'idx', placeholder=True, feature=SAMPLE7),
                   Segment('S7', nx.S7, 'r2', inferred=True)), name='Nextera i7 primer family')
GENOTYPE_PRIMERS = (
    custom('Read 1', 'CS1-seq', CS1, SOURCE, 'Key Resources prints the LNA modifications.'),
    custom('Read 2', 'CS2-seq', CS2, SOURCE, 'Key Resources prints the LNA modifications.'),
)


def access_array_primers():
    """Conditional PE1 and PE2 family orders, leaving the study barcode open."""
    pe1 = Construct([
        Segment("PE1 5′ tail", P5[:-4], inferred=True),
        Segment("CS1-facing 3′ arm", CS1, inferred=True),
    ], name="INFERRED PE1–CS1 primer")
    pe2 = Construct([
        Segment("PE2 5′ tail", P7, inferred=True),
        Segment("Well-index interval", "N" * 10, "cbc", placeholder=True, inferred=True, feature=CELL),
        Segment("CS2-facing 3′ arm", CS2, inferred=True),
    ], name="INFERRED PE2–index–CS2 primer")
    return pe1, pe2
def mixed(stage='native input'):
 sc=population(('gDNA',(role('original genomicDNA and genomic target copies; '+stage),),'independent genomic population'),('RNA',(role('original endogenousRNA and ERCC; processing/retention unassigned'),),'independent RNA populations'))
 if stage!='native input':
  parts=(*DT,role('normal first-strand cDNA; sourceRNA complement'))
  if 'switched' in stage:parts=(*parts,Segment('normalDNA copiedTSO',revcomp(TSO_BASES)))
  sc.strand('cDNA',parts,label='actual ss oligo(dT)-derived cDNA; '+stage)
  sc.strand('target_cDNA',(role('independent mRNA-target-primer ss cDNA and targeted daughters; native ends sample-dependent'),),label='targeted RNA-derived copies')
 return sc
def preamp_state():
 sc=mixed('switched original remains; amplified copies present')
 sc.strand('amplicons',(role('paired genomic/cDNA target amplicons and transcriptome daughters; exact strand inventory source-target-dependent'),),label='independent source preamp daughter classes')
 return sc
def xt_fragment():
    return (
        Segment('S5', nx.S5, 'r1', inferred=True),
        Segment('S5 mosaic end', nx.ME, 'me', inferred=True),
        role('cDNA fragment'),
        Segment('S7 mosaic end reverse complement', revcomp(nx.ME), 'me', inferred=True),
        Segment('S7 reverse complement', revcomp(nx.S7), 'r2', inferred=True),
    )


def xt_tagged():
    left = (*xt_fragment()[:2], role('fragment strand before fill'))
    right = (XT_I7.segments[-1], Segment('S7 mosaic end', nx.ME, 'me', inferred=True),
             role('opposite fragment strand before fill'))
    return population(('s5', left, '5′ S5 transfer strand'),
                      ('s7', right, '5′ S7 transfer strand on the opposite side'))


def xt_filled():
    top = xt_fragment()
    bottom = complement_segments(top)
    scene = Scene()
    scene.strand('fragment', top, label='Filled Nextera fragment')
    scene.anneal('fragment_complement', bottom, to='fragment', pair=(bottom[-1].name, top[0].name),
                 unpaired=tuple(segment.name for segment in bottom if segment.is_role_token()),
                 label='Complementary strand')
    return scene


def xt_indexed():
    return Construct((*XT_I5.segments[:-1], *xt_fragment(),
                      *complement_segments(XT_I7.segments[:-1])),
                     name='Representative Nextera XT transcriptome fragment')
def genotype_amplicon(indexed=False):
    parts = (
        Segment("CS1 tag", CS1),
        Segment("JAK2 nested forward arm", JAK2_NESTED_FWD),
        role("JAK2 genomic insert"),
        Segment("JAK2 nested reverse arm reverse complement", revcomp(JAK2_NESTED_REV)),
        Segment("CS2 tag reverse complement", revcomp(CS2)),
    )
    if indexed:
        pe1, pe2 = access_array_primers()
        parts = (*list(pe1)[:-1], *parts, *complement_segments(list(pe2)[:-1]))
    scene = Scene()
    scene.strand("amplicon", parts, label="One genotype amplicon")
    complement = complement_segments(parts)
    scene.anneal(
        "amplicon_complement", complement, to="amplicon",
        pair=("CS1 tag'", "CS1 tag"),
        unpaired=tuple(segment.name for segment in complement if segment.is_role_token()),
        label="Complementary strand",
    )
    if not indexed:
        scene.mark("amplicon_complement", "CS1 tag'", "CS1-facing PCR2 binding region")
        scene.mark("amplicon", "CS2 tag reverse complement", "CS2-facing PCR2 binding region")
    return scene


def genotype_state(indexed=False):
    scene = genotype_amplicon(indexed)
    scene.strand(
        "residual",
        (role("possible original DNA, RNA, ss cDNA and prior amplicons"),),
        label="Independent populations with unresolved recovery",
    )
    return scene
def oligos():
 yield oligo('OligodT-ISPCR',DT)
 yield oligo('TSO-LNA',[Segment('TSO',TSO_BASES)],mods='source …ACATrGrG+G;2RNA G then LNA G, not plainDNA reagent')
 yield oligo('ISPCR',[Segment('ISPCR',ISPCR)])
 for label,modified in [('CS1-seq','A+CA+CTG+ACGACATGGTTCTACA'),('CS2-seq','T+AC+GGT+AGCAGAGACTTGGTCT'),('CS1rc-seq','T+GT+AG+AACCATGTCGTCAGTGT'),('CS2rc-seq','A+GAC+CA+AGTCTCTGCTACCGTA')]:
  yield '<b>'+label+'</b>:5′-'+modified+'-3′; source+ denotes LNA; not unmodified PCRtag.'
def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 cell=g.input('cell','one sortedHSPC; selected full-length96well route',M.BIOLOGICAL,state=mixed(),primary=True)
 ercc=g.input('ercc','independentERCC RNA spike-in',M.MOLECULAR,state=mol('ERCC',role('ERCCRNA')))
 dt=g.input('dt','sourceOligodT-ISPCR in lysisbuffer',M.OLIGO,state=''.join(p.top for p in DT))
 lysis = g.input('lysis', 'Triton, protease and RNase inhibitor', M.CONDITION)
 lysate = g.product('lysate', 'Lysed DNA and RNA, ERCC and oligo(dT) in the same well',
                    M.MOLECULAR, state=mixed())
 g.react('lyse', 'Lyse sorted cells in the oligo(dT)-containing buffer', K.GENERIC,
         ((cell, I.TEMPLATE), (ercc, I.TEMPLATE), (dt, I.STRUCTURAL), (lysis, I.CONDITION)),
         (lysate,), changes_molecule=False)
 heat = g.input('lysis_heat', '72 °C for 15 min', M.CONDITION)
 x = g.product('heated_lysate', 'Lysate after protease heat inactivation',
               M.MOLECULAR, state=lysate.state)
 carried_dt = g.product('carried_dt', 'Co-present oligo(dT) from the lysis buffer',
                        M.OLIGO, state=dt.state)
 g.react('inactivate_protease', 'Heat-inactivate protease before adding RT enzymes',
         K.THERMAL_TREATMENT, ((lysate, I.TEMPLATE), (heat, I.CONDITION)),
         (x, carried_dt), changes_molecule=False)
 target_rt=g.input('mrna_targets','source sample-specificmRNA-target primerpool TableS2a',M.OLIGO)
 rt=g.input('rt','SMARTScribe42C90min;10×50C2min/42C2min;70C15min',M.CATALYST)
 first=g.product('first','actualss firststrand copies plusnative originals',M.MOLECULAR,state=mixed('firstcopy'))
 g.react('rt_copy','Copy endogenous/ERCCRNA withDT andtargetRTprimers',K.REVERSE_TRANSCRIPTION,((x,I.TEMPLATE),(carried_dt,I.STRUCTURAL),(target_rt,I.STRUCTURAL),(rt,I.CATALYST)),(first,))
 tso=g.input('tso','nativeTSO-LNA …ACATrGrG+G',M.OLIGO,state=mol('physicalTSO',Segment('nativeTSO',TSO_BASES,note='terminal rGrG+G; RNA/RNA/LNA')))
 switched=g.product('switched','actual switchedssDNA and independently targeted material',M.MOLECULAR,state=mixed('switched'))
 g.react('switch','Native template switching during RTprogram',K.TEMPLATE_SWITCHING,((first,I.TEMPLATE),(tso,I.STRUCTURAL),(rt,I.CATALYST)),(switched,))
 isp=g.input('ispcr','Source ISPCR',M.OLIGO,state=Construct([Segment('ISPCR', ISPCR)]))
 targets=g.input('targets','Sample-specific target primers, shown with the shared JAK2 genomic pair',M.OLIGO,
                 state=population(('jak2_fwd',(Segment('JAK2 preamp forward',JAK2_PREAMP_FWD),),'JAK2 forward'),
                                  ('jak2_rev',(Segment('JAK2 preamp reverse',JAK2_PREAMP_REV),),'JAK2 reverse')),
                 source=SOURCE+' Table S2a, JAK2, all patient samples and normal donors.')
 seqamp=g.input('seqamp','SeqAmp DNA polymerase',M.CATALYST)
 pcr_program=g.input('preamp_program','Selected full-length HSPC program: 22 cycles',
                     M.CONDITION, source='Rodriguez-Meira et al., cDNA Synthesis (RT-PCR), Table S1B')
 g.declare_reviewed_scope((pcr_program.id,), 'Rodriguez-Meira et al., full-length HSPC RT-PCR')
 pre=g.product('preamp_material','native mixed transcriptome/target preamp daughters+originals',M.MOLECULAR,state=preamp_state())
 residual=g.product('preamp_residual','originalRNA/gDNA/ssDNA andnontarget products; recovery unassigned',M.MOLECULAR,state=switched.state)
 g.react('preamp','Amplify actual mixed genomicDNA andss cDNA withISPCR andnative targetpairs',K.PCR,((switched,I.TEMPLATE),(isp,I.STRUCTURAL),(targets,I.STRUCTURAL),(seqamp,I.CATALYST),(pcr_program,I.CONDITION)),(pre,residual),geometry=StrandPCRGeometry(
       switched.state,
       (PCRStrandContact('cDNA', isp.id, isp.state, len(ISPCR)),),
       'The printed ISPCR anneals to the copied switch sequence of the selected '
       'oligo(dT)-primed cDNA in the actual mixed input. The heterogeneous genomic '
       'and targeted cDNA pool and subsequent primer contacts remain open.',
   ))
 unresolved(g,residual,'PCR does not erase original templates; partition through source aliquots and later beads remains unassigned.')
 tx=g.product('tx_aliquot','Transcriptome preamplification aliquot',M.MOLECULAR,state=pre.state)
 geno=g.product('geno_aliquot','Unpurified genotype preamplification aliquot',M.MOLECULAR,state=pre.state)
 remain=g.product('remaining','remaining unallocated preamp mixture',M.MOLECULAR,state=pre.state)
 g.react('allocate','Physically take mixed aliquots; no molecular-type purification',K.SPLIT,((pre,I.TEMPLATE),),(tx,geno,remain));unresolved(g,remain,'Remaining mix may be stored; no physical destruction assigned.')
 tx=recover(g,'tx_cleanup',tx,'DetailedStep17–23:14µl+11µlwater+16µlbeads labelled0.6X;twoEtOH;elute8µlEB transfer7.5µl')
 adapters=g.input('xt_adapters','Nextera XT S5 and S7 transfer arms in ATM',M.ADAPTER,
                  inferred=True,source=XT_REFERENCE)
 tn5=g.input('xt_tn5','source700pg DNA/ATM;55C6min;quartervolume',M.CATALYST)
 tagged=g.product('tagged','One product with opposite S5 and S7 transfer arms',M.MOLECULAR,state=xt_tagged())
 other=g.product('nonproductive','otherTn5 molecular products',M.MOLECULAR)
 g.react('tagment','Tn5 fragments transcriptome DNA and adds partial adapter ends',K.TAGMENTATION,((tx,I.TEMPLATE),(adapters,I.STRUCTURAL),(tn5,I.CATALYST)),(tagged,other));unresolved(g,other,'Nonproductive ends do not physically remove molecules; bead recovery unassigned.')
 nt=g.input('nt','1.25µlNT neutralization',M.CONDITION)
 tagged=op(g,'neutralize','SourceNT treatment',K.GENERIC,tagged,tagged.state,condition=nt)
 npm=g.input('npm','NPM;sourceinitial72C3min',M.CATALYST)
 i5=g.input('i5',XT_I5.name,M.OLIGO,state=XT_I5,inferred=True,source=XT_REFERENCE)
 i7=g.input('i7',XT_I7.name,M.OLIGO,state=XT_I7,inferred=True,source=XT_REFERENCE)
 extended=g.product('initial_extension_out','Filled fragment in the Nextera indexing mix',M.MOLECULAR,state=xt_filled())
 g.react('initial_extension','Initial extension copies both transferred ends in the assembled PCR mix',
         K.EXTENSION,((tagged,I.TEMPLATE),(i5,I.STRUCTURAL),(i7,I.STRUCTURAL),(npm,I.CATALYST)),(extended,))
 xt_contacts = StrandPCRGeometry(
     extended.state,
     (PCRStrandContact('fragment_complement', i5.id, XT_I5, len(nx.S5)),
      PCRStrandContact('fragment', i7.id, XT_I7, len(nx.S7))),
     'Both listed kit families prime through S5 and S7. The 5′ primer tails supply P5, P7 and both indexes.',
 )
 tx=pcr(g,'tx_pcr',extended,xt_indexed(),'Index PCR adds the full sequencing arms',i5,i7,npm,geometry=xt_contacts)
 tx=recover(g,'tx_final_cleanup',tx,'Bead cleanup retains the indexed transcriptome library')
 peers=g.input('tx_peers','independently prepared othercell transcriptome libraries;equalmolarpooling',M.MOLECULAR,state=tx.state)
 pooled=g.product('tx_pooled','physical transcriptome library pool',M.MOLECULAR,state=tx.state)
 g.react('tx_pool','Equimolarpool independently prepared celllibraries',K.POOL,((tx,I.TEMPLATE),(peers,I.TEMPLATE)),(pooled,))
 finish(g,pooled,'transcriptome_library','native full-length transcriptome library',
        dict(library=pooled.state, primers=(NEXTERA['R1'],), acquired_roles=('Read 1',),
             read_lengths={'Read 1': 75}, read_uses={'Read 1': 'include'},
             limitation='The fixed arms are inferred from the Nextera XT families named in the paper. '
                        'The historical index members and NextSeq index-read cycle program remain open.'))
 p1f=g.input('pcr1f','CS1-tailed nested forward pool, represented by JAK2',M.OLIGO,
              state=CS1+JAK2_NESTED_FWD,source=SOURCE+' Table S2b, JAK2.')
 p1r=g.input('pcr1r','CS2-tailed nested reverse pool, represented by JAK2',M.OLIGO,
              state=CS2+JAK2_NESTED_REV,source=SOURCE+' Table S2b, JAK2.')
 kapa=g.input('kapa','KAPA2GRobustHS;20cycles60Cannealing',M.CATALYST)
 nested=pcr(g,'pcr1',geno,genotype_state(),'Nested PCR adds CS1 and CS2 to the target duplex',p1f,p1r,kapa)
 pe1, pe2 = access_array_primers()
 p2f = g.input('pcr2f', 'INFERRED — Access Array CS1-facing primer', M.OLIGO,
               state=pe1, inferred=True, source=PE_REFERENCE_SOURCE)
 p2r = g.input('pcr2r', 'INFERRED — Access Array CS2-facing indexed primer', M.OLIGO,
               state=pe2, inferred=True, source=PE_REFERENCE_SOURCE)
 fast=g.input('fast','FastStartHighFidelity;10cycles60Cannealing',M.CATALYST)
 pcr1_aliquot=g.product('pcr1_aliquot','Aliquot of the CS1/CS2-tagged amplicons',M.MOLECULAR,state=nested.state)
 pcr1_remaining=g.product('pcr1_remaining','unallocatedPCR1remainder',M.MOLECULAR,state=nested.state)
 transfer=g.input('pcr1_transfer','source2.5µlPCR1 aliquot for10µlPCR2',M.CONDITION)
 g.react('sample_pcr1','An aliquot of the tagged amplicons enters index PCR',K.SAMPLING,((nested,I.TEMPLATE),(transfer,I.CONDITION)),(pcr1_aliquot,pcr1_remaining))
 unresolved(g,pcr1_remaining,'SourceunallocatedPCR1 material is not physically destroyed by taking an aliquot.')
 pcr2_contacts = StrandPCRGeometry(
     pcr1_aliquot.state,
     (PCRStrandContact('amplicon_complement', p2f.id, pe1, len(CS1)),
      PCRStrandContact('amplicon', p2r.id, pe2, len(CS2))),
     'Both local contacts lie on the representative CS1/CS2-tagged PCR1 product. '
     'The primer tails are compatible family sequences. The historical well-index member remains open.',
 )
 nested=pcr(g,'pcr2',pcr1_aliquot,genotype_state(True),
            'INFERRED — CS2-side cell index added during barcoding PCR',p2f,p2r,fast,
            geometry=pcr2_contacts)
 peers=g.input('genotype_peers','independently barcoded othercell targetlibraries',M.MOLECULAR,state=nested.state)
 pool=g.product('genotype_pool','pooled independently barcoded cellamplicons',M.MOLECULAR,state=nested.state)
 g.react('pool_genotype','Pool the independently barcoded amplicons',K.POOL,((nested,I.TEMPLATE),(peers,I.TEMPLATE)),(pool,))
 pool=recover(g,'geno_cleanup',pool,'Bead cleanup retains the pooled genotype library')
 genotype_library = Construct(pool.state.strands['amplicon'].segs, name='Representative JAK2 genotype amplicon')
 finish(g,pool,'genotype_library','native TARGETgenotype library',dict(library=genotype_library, primers=GENOTYPE_PRIMERS,
             acquired_roles=('Read 1', 'Index 1 (i7)', 'Read 2'),
             read_lengths={'Read 1': 151, 'Read 2': 151},
             read_uses={'Read 1': 'include', 'Read 2': 'include'},
             unplaced_reads=(read_spec('Index 1 (i7)', 10, 'Well-specific cell barcode', 'demultiplex'),),
             limitation='The inferred PE arms and checked CS1/CS2 contacts describe a representative amplicon. '
                        'The historical barcode member and engagement of the index sequencing primer mix remain open.'))
 return manual_scope(g)
REVIEWED=('cell','ercc','dt','lysis','lyse','lysis_heat','inactivate_protease','mrna_targets','rt','rt_copy','tso','switch','ispcr','targets','seqamp','preamp','allocate','tx_cleanup_selection','tx_cleanup','xt_adapters','xt_tn5','tagment','nt','neutralize','npm','initial_extension','i5','i7','tx_pcr','tx_final_cleanup_selection','tx_final_cleanup','tx_peers','tx_pool','transcriptome_library_retain','transcriptome_library','pcr1f','pcr1r','kapa','pcr1','pcr2f','pcr2r','fast','pcr1_transfer','sample_pcr1','pcr2','genotype_peers','pool_genotype','geno_cleanup_selection','geno_cleanup','genotype_library_retain','genotype_library')
