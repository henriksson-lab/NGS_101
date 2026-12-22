"""Protocol-owned source-qualified incomplete graph; no publication marker."""
from dataclasses import dataclass
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene, Segment, complement_segments, panel, workflow_from_protocol_graph, workflow_panel
from page import head, info
import seqprimers as sp
from protocol_graph import DepositedReadLayout, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceCoverage,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry

def scene(label):
    sc=Scene();sc.strand('preparation',[Segment('population','['+label+']',placeholder=True)]);return sc

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,catalyst=False):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)),(out,),**kw);return out

def cleanup(g,key,x,label,*,state=None):
    stock=g.input(key+'_condition',label,K.CONDITION)
    out=g.product(key+'_kept','Source recovered preparation; recovery and carryover unquantified',K.MOLECULAR,state=x.state if state is None else state)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out




from chemdraw import Construct, revcomp
from endprep import blunt_duplex_scene
from illumina import P5,TRUSEQ_READ1
SOURCE='Published2010GenomeBiologyPMC2884539 Methods103–111/Results37–51/Fig1;publishedAdditionalfile1TableS9 originalp218rendered/source107474–107501. Historicalkit/fullgenomicjunction/RTgeometryunassembled.'
T7='cagtaatacgactcactatagggagaaggct'
PE='CAAGCAGAAGACGGCATACGACAGCAG'
AE1='A'+T7.upper()+PE
AE2='CG'+revcomp(AE1[1:])
AS1=TRUSEQ_READ1
AS2=revcomp(AS1[:-1])
PS=P5+TRUSEQ_READ1[4:]
TAG_BP=27
# Standard class III T7 promoter TAATACGACTCACTATA|G: transcription starts at the G after TATA.
T7_START=T7[T7.index('cactata')+len('cactata'):]
if T7_START!='gggagaaggct':raise ValueError('AE1 T7 promoter start no longer at the printed GGG')
@dataclass(frozen=True)
class OligoInventory:
    sequence:str
    five_prime:str='unassigned'
    ps_after:tuple=()
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGT') or self.five_prime not in {'P','unassigned'} or any(type(i)is not int or not 0<=i<len(self.sequence)-1 for i in self.ps_after):raise ValueError('ActualorderedDNA/endandPSbondpositionsrequired')
    def scene(self,name):
        sc=Scene();sc.strand(name,[Segment(name,self.sequence)],mod5='P' if self.five_prime=='P' else '',mod3='sourcePSbondbeforeterminalT' if self.ps_after else '');return sc

def source_oligo(name):
    return {'ae1':OligoInventory(AE1),'ae2':OligoInventory(AE2,'P'),'as1':OligoInventory(AS1,ps_after=(len(AS1)-2,)),'as2':OligoInventory(AS2,'P'),'ps':OligoInventory(PS),'pe':OligoInventory(PE),'pseq':OligoInventory(TRUSEQ_READ1)}[name]
@dataclass(frozen=True)
class SelectedIVTReference:
    template_5to3:str
    begin:int
    end:int
    inferred:bool=True
    def __post_init__(self):
        if not self.template_5to3 or set(self.template_5to3)-set('ACGT') or any(type(i)is not int for i in (self.begin,self.end)) or not 0<=self.begin<self.end<=len(self.template_5to3):raise ValueError('CallerexplicitDNATEMPLATEandtranscribedintervalrequired;noT7startdefaults')
    @property
    def new_rna(self):return revcomp(self.template_5to3[self.begin:self.end]).replace('T','U')
    def selected_first_cdna(self,primer,covered):
        if not primer or set(primer)-set('ACGT') or type(covered)is not int or not 0<covered<=len(self.new_rna) or not primer.endswith(revcomp(self.new_rna[-covered:].replace('U','T'))):raise ValueError('CallerexplicitvalidRNAprimerregisterrequired,notanoperationalRTassignment')
        return primer+revcomp(self.new_rna[:-covered].replace('U','T'))

def adapter(g,name):
    names=('ae1','ae2') if name=='ae' else ('as1','as2');xs=[]
    for n in names:
        inv=source_oligo(n);xs.append(g.input(n,'PublishedTableS9 '+n+' actualDNA/end/modification inventory',K.OLIGO,state=inv.scene(n),chemical_state=inv))
    view = None
    if name == 'as':
        view = Scene()
        core = Segment('AS1 paired core', AS1[:-1])
        tip = Segment('AS1 terminal dT', AS1[-1])
        view.strand('as1', (core, tip), mod3='phosphorothioate bond preceding dT')
        view.anneal('as2', (Segment('AS2 paired strand', AS2),), to='as1',
                    pair=('AS2 paired strand', core.name), mod5='P')
        view.ligation_end('as1', tip.name, kind='cohesive', polarity='3-prime', owner='adapter')
    else:
        view = Scene()
        core = Segment('AE1 paired core', AE1[1:])
        tip = Segment('AE2 5′ CG', AE2[:2])
        view.strand('ae1', (Segment('AE1 5′ terminal A', AE1[0]), core))
        view.anneal('ae2', (tip, Segment('AE2 paired core', AE2[2:])), to='ae1',
                    pair=('AE2 paired core', core.name), unpaired=(tip.name,), mod5='P')
        view.ligation_end('ae2', tip.name, kind='cohesive', polarity='5-prime', owner='adapter')
    a=g.product(name+'_adapter','Sourcecustom'+name.upper()+'two-oligoadapterinventory;annealingprogramme/fullmoleculargeometryunassembled',K.ADAPTER,state=view);cond=g.input(name+'_assembly','Sourceadapterduplexpreparation; exacttemperatureprogrammeunreviewed',K.CONDITION);g.react(name+'_assemble','Sourcecustomtwo-oligoadapterpreparation',S.HYBRIDIZATION,((xs[0],R.TEMPLATE),(xs[1],R.STRUCTURAL),(cond,R.CONDITION)),(a,));return a


def ae_ligation_substrate():
    view = Scene()
    tip = Segment('Restriction-site 5′ CG', 'CG')
    anchor = Segment('Adjacent base at the CCGG site', 'G')
    view.strand('restriction fragment', (tip, anchor), label='Selected CCGG restriction end')
    view.anneal('opposite', (Segment('Complementary anchor', 'C'),),
                to='restriction fragment', pair=('Complementary anchor', anchor.name))
    view.ligation_end('restriction fragment', tip.name, kind='cohesive',
                      polarity='5-prime', owner='substrate')
    return view


def as_ligation_substrate(repaired):
    view = Scene()
    insert, = repaired.strands['top'].segs
    opposite, = repaired.strands['bottom'].segs
    tail = Segment('Source 3′ dA tail', 'A')
    view.strand('tag', (insert, tail), label='Selected insert end')
    view.anneal('opposite', (opposite,), to='tag', pair=(opposite.name, insert.name))
    view.ligation_end('tag', tail.name, kind='cohesive', polarity='3-prime', owner='substrate')
    return view


def _dna_copy(segment, name):
    return Segment(name, revcomp(segment.top.replace('U', 'T')),
                   placeholder=segment.placeholder, inferred=True)


def first_cdna_reference(rna_segments):
    """PS-primed cDNA hybridized to the AE–tag–AS transcript (inferred RT primer)."""
    start, ae, tag, adenylate, as_arm = rna_segments
    contact = Segment('PS 3′ contact (AS1 sequence)', PS[-(len(AS2) + 1):])
    if contact.top != revcomp((adenylate.top + as_arm.top).replace('U', 'T')):
        raise ValueError('PS must pair across the AS-side RNA interval')
    handle = Segment('PS 5′ P5 handle', PS[:-len(contact.top)])
    cdna = [handle, contact, _dna_copy(tag, 'Copy of the genomic tag'),
            _dna_copy(ae, 'PE template interval'), _dna_copy(start, 'Copy of the T7 transcript start')]
    sc = Scene()
    sc.strand('T7 RNA', rna_segments, label='INFERRED — AE–tag–AS transcript')
    sc.anneal('cDNA', cdna, to='T7 RNA', pair=(contact.name, adenylate.name), shift=0,
              unpaired=(handle.name,), label='INFERRED — PS-primed first-strand cDNA')
    return sc


def library_duplex():
    """PS/PE amplicon: PE–tag–AS ends, with the P5 handle from PS."""
    top = [Segment('PE primer', PE), Segment('Genomic tag', 'N' * TAG_BP, placeholder=True),
           Segment('dA-derived base', 'A', inferred=True),
           Segment('AS2-derived interval (Read 1 site complement)', AS2, inferred=True),
           Segment('P5 complement from PS', revcomp(PS[:-len(AS1)]), inferred=True)]
    sc = Scene.duplex(top, label='INFERRED — PE/PS amplicon of the HELP-tagging library')
    return sc


def opposite_pcr_contact_reference():
    """Check the PS contact on a deliberately selected full AS-side copy."""
    selected_cDNA = Construct((
        Segment("AS-side interval if retained through RT", revcomp("A" + AS2), inferred=True),
        Segment("Copied genomic tag", "N" * 27, placeholder=True),
        Segment("PE template interval", revcomp(PE), inferred=True),
    ), name="Conditional full AS-side first strand")
    pe = Construct((Segment("PE primer", PE),), name="Table S9 PE primer")
    ps = Construct((Segment("PS primer", PS),), name="Table S9 PS primer")
    first = PrimerExtension(selected_cDNA, pe, len(PE),
                            "PE binds the copied AE interval of the selected first strand.")
    return PrimerExtension(
        first.product("Conditional first PCR copy from PE"), ps, len(AS1),
        "PS pairs across the copied AS-side interval, including the base opposite "
        "the added dA. The actual RT primer and its retained AS-side endpoint remain open.")


def conditional_as_rt_contact(recovered_rna):
    """Check an AS-specific RT candidate on the graph's retained RNA intervals."""
    *upstream, adenylate, as_arm = recovered_rna.strands['T7 RNA'].segs
    site = Segment('AS-side RNA contact', adenylate.top + as_arm.top, inferred=True)
    matched_ps = Segment('PS terminal contact', PS[-len(site):])
    ps_handle = Segment('PS unpaired 5′ handle', PS[:-len(site)])
    reference = Scene()
    reference.strand('T7 RNA', (*upstream, site), label='Conditional AS-bearing transcript')
    reference.anneal('PS', (ps_handle, matched_ps), to='T7 RNA', pair=(matched_ps.name, site.name),
                     unpaired=(ps_handle.name,), label='Table S9 PS as a possible RT primer')
    return reference


def conditional_pseq_contact(pcr_copy):
    """Check PSeq's placement on the complement of the conditional PS copy."""
    template = Construct(complement_segments(pcr_copy.segments),
                         name='Conditional strand complementary to the PS-founded copy')
    pseq = source_oligo('pseq').sequence
    return PrimerExtension(template, Construct([Segment('Table S9 PSeq', pseq)]), len(pseq),
                           'PSeq pairs across the terminal PS interval and points into the genomic tag.')


HELP_ARCHIVE = {
    'hpaii': DepositedReadLayout(
        'SRR039197', (('Read 1', 35),), 'https://www.ncbi.nlm.nih.gov/sra/SRX018701'),
    'mspi': DepositedReadLayout(
        'SRR039194', (('Read 1', 34),), 'https://www.ncbi.nlm.nih.gov/sra/SRX018698'),
}


def conditional_read_boundary(contact):
    """Project the reported terminal signature on the 27-base tag reference."""
    _, tag, distal = contact.product().segments
    junction = AE2[:2]
    recognition = distal.top[:6]
    return len(tag) - len(junction) + 1, junction + recognition


def graph_for_channel(channel='hpaii'):
    if channel not in {'hpaii','mspi'}:raise ValueError('SourceindependentHpaIIorMspIchannelrequired')
    g=ProtocolGraph('HELP-tagging — '+channel+'sourcechannel',authority=SOURCE,representation='published_instance')
    x=g.input('genomic','SourceH1WA01genomicDNA;unboundednativeCpG/methylationstatesnotassigned',K.MOLECULAR,primary=True)
    x=op(g,'digest',x,'Source5ugDNA/'+('HpaII' if channel=='hpaii' else 'MspI')+'in200ul;time/bufferunreviewed',S.DIGESTION,reagent='Source'+('HpaII' if channel=='hpaii' else 'MspI'),catalyst=True,product='CutanduncutnativeDNA/fragments/nucleasemixture;nocytosineconversionorfaultlessspecificityassumed')
    source = 'Published HELP-tagging Materials and methods, Sample preparation (JATS line 111).'
    solvent = g.input('digest_extraction_solvent', 'Phenol/chloroform', K.CONDITION, source=source)
    aqueous = g.product('digest_aqueous', 'Aqueous phase containing digested DNA', K.MOLECULAR)
    excluded = g.product('digest_excluded', 'Separated extraction fractions', K.WASTE)
    g.react('extract_digest', 'Extract the restriction digest and recover the aqueous phase',
            S.EXTRACTION, ((x, R.TEMPLATE), (solvent, R.CONDITION)), (aqueous, excluded),
            changes_molecule=False, source=source)
    g.discard(excluded, 'Separated physical fractions; carryover remains unquantified.')
    x = cleanup(g, 'digest_workup', aqueous, 'Recover the digested DNA by ethanol precipitation')
    used=g.product('ligation_input','Source'+('3ugHpaII' if channel=='hpaii' else '1ugMspI')+'digestallocationtoAEligation',K.MOLECULAR,state=ae_ligation_substrate());rest=g.product('digest_remainder','Independentunuseddigest;mass/fateunassigned',K.MOLECULAR);g.react('allocate','SourceactualAEligationmassallocation',S.SPLIT,((x,R.TEMPLATE),),(used,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Noimplicitlydiscarded/storedDNA.'))
    g.declare_reviewed_scope((
        'genomic', 'digest_stock', 'digest', solvent.id, 'extract_digest',
        'digest_workup_condition', 'digest_workup', 'allocate',
    ), source)
    ae=adapter(g,'ae')
    ae_joined = Scene()
    ae_core = ae.state.strands['ae2'].segs[1]
    ae_tip = ae.state.strands['ae2'].segs[0]
    genomic_c = used.state.strands['opposite'].segs[0]
    ae_joined.strand('Selected joined AE2 backbone', [genomic_c, ae_tip, ae_core],
                     label='INFERRED — selected AE2 restriction-end seal')
    ae_fragment = used.state.strands['restriction fragment'].segs
    ae_joined.anneal('Restriction-tag partner', ae_fragment, to='Selected joined AE2 backbone',
                     pair=('Restriction-site 5′ CG', ae_tip.name))
    ae_joined.junction('Selected joined AE2 backbone', genomic_c.name, ae_tip.name,
                       'Restriction-fragment 3′ hydroxyl to AE2 5′ phosphate')
    ae_joined.note('Restriction-tag partner', 'The other seal and the full AE1 arm are outside this view.')
    cat=g.input('quick_ae','SourceQuickLigase3ul/2xQuickbuffer',K.CATALYST);y=g.product('ae_ligated','AE-genomicclasseswithsourceT7/EcoP15Isequenceplusfreeadapters/otherDNA/ligationremnants;wholejunctionunassembled',K.MOLECULAR,state=ae_joined,inferred=True);g.react('ae_ligate','SourceAEQuickligation50ul;temperature/timeunreviewed',S.LIGATION,((used,R.TEMPLATE),(ae,R.STRUCTURAL),(cat,R.CATALYST)),(y,),geometry=AdapterLigationGeometry.known(
        'cohesive', used.state, ae.state,
        statement='Published Figure 1 and Table S9 identify the compatible 5′ CG restriction '
                  'and AE adapter ends. The seal and whole product ensemble remain unresolved.'))
    x=cleanup(g,'ae_cleanup',y,'SourceAMPurecleanup')
    x=op(g,'ecop15i',x,'SourceEcoP15Idigestion',S.DIGESTION,reagent='SourceEcoP15I',catalyst=True,product='SelectedAE-bearingflankingtagDNAplusotherEcoP15Idaughters/uncutDNAandadapters/remnants;nosilentdistaldiscard')
    selected_tag_end = Construct([Segment(
        'Symbolic interval of the repaired tag end', 'N' * 12, placeholder=True)])
    repaired_end = blunt_duplex_scene(selected_tag_end,
        label='INFERRED — flush local end before terminal dA addition')
    x=op(g,'repair',x,'Sourcefragmentend-repair,sourceantiadapterdimerizationpurpose',S.END_REPAIR,reagent='Sourceend-repaircatalyticcomponentidentity/geometryunreviewed',catalyst=True,product='SelectedrepairedDNAendsandallDNA/offproducts/remnants;exactrepairchemistryunassembled',state=repaired_end)
    x=op(g,'a_tail',x,'Sourcesingle3dAtailing',S.TAILING,reagent='SourcedA-tailingcatalyticcomponentidentityunreviewed',catalyst=True,product='Selected3dA-endedDNAplusunprocessedDNA/remnants',state=as_ligation_substrate(x.state))
    a=adapter(g,'as')
    as_joined = Scene()
    as_core = a.state.strands['as2'].segs[0]
    tag = x.state.strands['tag'].segs
    as_joined.strand('Selected joined AS2 backbone', [*tag, as_core],
                     label='INFERRED — selected AS2 seal on an AE-bearing tag')
    as_joined.anneal('Retained AS1', a.state.strands['as1'].segs, to='Selected joined AS2 backbone',
                     pair=('AS1 paired core', as_core.name))
    as_joined.junction('Selected joined AS2 backbone', tag[-1].name, as_core.name,
                       'Tag 3′ hydroxyl to AS2 5′ phosphate')
    as_joined.note('Retained AS1', 'The opposite genomic backbone and full AE-side ends are outside this view.')
    cat=g.input('quick_as','SourceQuickLigase2.5ul/2xQuickbuffer',K.CATALYST);y=g.product('as_ligated','AE-insert-AS andAS-insert-AS/otherDNAclasseswithactualsourcePSterminalT/phosphatesplusfreeadapters/reagents',K.MOLECULAR,state=as_joined,inferred=True);g.react('as_ligate','SourceASQuickligation50ul',S.LIGATION,((x,R.TEMPLATE),(a,R.STRUCTURAL),(cat,R.CATALYST)),(y,),geometry=AdapterLigationGeometry.known(
        'cohesive', x.state, a.state, statement='Published Methods and Table S9 support the compatible '
        '3′ dA/dT end pair. The exact sealed junction and ensemble remain unresolved.'))
    x=cleanup(g,'minelute',y,'SourceMinElutePCRpurification')
    g.declare_reviewed_scope(
        ('ae1', 'ae2', 'ae_assembly', 'ae_assemble', 'quick_ae', 'ae_ligate',
         'ae_cleanup_condition', 'ae_cleanup', 'ecop15i_stock', 'ecop15i',
         'repair_stock', 'repair', 'a_tail_stock', 'a_tail', 'as1', 'as2',
         'as_assembly', 'as_assemble', 'quick_as', 'as_ligate', 'minelute_condition', 'minelute'),
        source + ' Figure 1 and Additional file 1, Table S9 give the route and oligo orders. '
        'The source does not assign the end-repair or dA-tailing stocks or adapter annealing conditions.')
    ivt_source = ('Published HELP-tagging Sample preparation; Ambion AM1354 protocol '
                  '1354M Rev. E §§I.B and III.B as kit-family reference')
    t7 = g.input('ivt_reagent', 'MEGAshortscript T7 enzyme mix', K.CATALYST, source=ivt_source)
    ntp = g.input('ivt_nucleotides', 'Kit ATP, CTP, GTP and UTP contributions',
                  K.MOLECULAR, source=ivt_source)
    buffer = g.input('ivt_buffer', 'Separate kit transcription buffer', K.CONDITION, source=ivt_source)
    rna_segments = (
        Segment('T7 transcript start', T7_START.upper().replace('T', 'U'), inferred=True),
        Segment('Copied AE interval', PE.replace('T', 'U'), inferred=True),
        Segment('Transcribed genomic tag', 'N' * TAG_BP, placeholder=True),
        Segment('RNA base corresponding to the added dA', 'A', inferred=True),
        Segment('Copied AS interval', AS2.replace('T', 'U'), inferred=True),
    )
    ivt_view = deepcopy(x.state)
    ivt_view.strand('T7 RNA', rna_segments, label='INFERRED — independent AE–tag–AS transcript')
    transcribed = g.product('ivt_product',
                            'AE-promoter-derived RNA with input DNA and reaction companions',
                            K.MOLECULAR, state=ivt_view)
    g.react('ivt', 'INFERRED — T7 makes RNA carrying the AE, genomic tag and AS intervals',
            S.TRANSCRIPTION, ((x, R.TEMPLATE), (t7, R.CATALYST), (ntp, R.NUCLEOTIDES),
                              (buffer, R.CONDITION)), (transcribed,), source=ivt_source)
    g.declare_reviewed_scope((t7.id, ntp.id, buffer.id, 'ivt'), ivt_source)
    rna_recovery = Scene()
    rna_recovery.strand('T7 RNA', rna_segments, label='INFERRED — retained AE–tag–AS transcript')
    rna_recovery.strand('carryover', [Segment('Cleanup companions', '[carryover unresolved]', placeholder=True)],
                        label='Independent unassigned material after RNA cleanup')
    x = cleanup(g, 'rneasy', transcribed, 'Recover transcribed RNA with RNeasy', state=rna_recovery)
    rt_source = ('Published Methods line 111 (SuperScript III first-strand cDNA) and Table S9; '
                 'Invitrogen 18080051 sequence-specific priming option')
    primer = g.input('rt_primer', 'INFERRED — Table S9 PS used as the AS-side RT primer', K.OLIGO,
                     state=Construct([Segment('PS primer', PS)], name='Table S9 PS'),
                     inferred=True, source=rt_source)
    cat = g.input('ssiii', 'SuperScript III reverse transcriptase', K.CATALYST, source=rt_source)
    y = g.product('cdna', 'First-strand cDNA on the transcript with reaction companions',
                  K.MOLECULAR, state=first_cdna_reference(rna_segments), inferred=True)
    g.react('rt', 'INFERRED — PS primes first-strand cDNA on the AS end of the transcript',
            S.REVERSE_TRANSCRIPTION, ((x, R.TEMPLATE), (primer, R.STRUCTURAL), (cat, R.CATALYST)),
            (y,), source=rt_source)
    pcr_source = 'Published HELP-tagging Illumina library preparation and supplementary Table S9'
    ps = g.input('primer_ps', 'Table S9 PS library PCR primer', K.OLIGO,
                 state=Construct([Segment('PS primer', PS)], name='Table S9 PS'),
                 source=pcr_source)
    pe = g.input('primer_pe', 'Table S9 PE library PCR primer', K.OLIGO,
                 state=Construct([Segment('PE primer', PE)], name='Table S9 PE'),
                 source=pcr_source)
    cat = g.input('pcr_enzyme', 'PCR catalyst identity unassigned', K.CATALYST)
    pcr_geometry = StrandPCRGeometry(
        y.state, (PCRStrandContact('cDNA', pe.id, pe.state, len(PE)),),
        'PE pairs with the copied AE interval of the PS-primed cDNA. PS then pairs with the '
        'AS-derived end of the PE copy, so the amplicon spans PE to PS.')
    founder, = pcr_geometry.bindings()
    z = g.product('pcr_product', 'PE/PS amplicons with reaction companions',
                  K.MOLECULAR, state=library_duplex(), inferred=True)
    g.react('pcr', 'INFERRED — amplify the cDNA between the PE and PS primers', S.PCR,
            ((y, R.TEMPLATE), (ps, R.STRUCTURAL), (pe, R.STRUCTURAL), (cat, R.CATALYST)),
            (z,), geometry=pcr_geometry,
            source=pcr_source)
    g.declare_reviewed_scope((ps.id, pe.id, cat.id, 'pcr'), pcr_source + '; PCR polymerase unassigned.')
    x=cleanup(g,'qiaquick',z,'SourceQIAquickPCRcleanup')
    g.declare_reviewed_scope(
        ('rneasy_condition', 'rneasy', 'rt_primer', 'ssiii', 'rt', 'qiaquick_condition', 'qiaquick'),
        source + ' The named reverse transcriptase is known; the RT primer is inferred to be PS.')
    run_source = 'Published HELP-tagging Bioinformatic analysis, PMC2884539 line 119'
    ga2x = g.input('ga2x', 'Illumina Genome Analyzer IIx', K.CONDITION, source=run_source)
    pseq = g.input('sequencing_primer', 'Table S9 PSeq sequencing primer', K.OLIGO,
                   state=source_oligo('pseq').scene('PSeq'), source=pcr_source)
    lib = g.product('library', 'Recovered HELP-tagging DNA for sequencing', K.LIBRARY,
                    state=x.state, source=run_source)
    g.react('identity', 'Present the retained library and the named PSeq primer for sequencing',
            S.GENERIC, ((x, R.TEMPLATE), (pseq, R.STRUCTURAL), (ga2x, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((ga2x.id, 'identity', lib.id), run_source)
    g.declare_reviewed_scope((pseq.id,), pcr_source)
    g.sequence(lib, SequencingPlan(
        library=Construct(lib.state.strands['top'].segs, name='HELP-tagging library'),
        primers=(sp.custom('Read 1', 'Table S9 PSeq', TRUSEQ_READ1,
                           'Published Additional file 1, Table S9'),),
        acquired_roles=('Read 1',), read_lengths={'Read 1': 36},
        deposited_reads=(HELP_ARCHIVE[channel],),
        read_uses={'Read 1': 'include'},
        limitation='The Results report a 36-base single-end Illumina read. Bioinformatic analysis '
                   'identifies four GA IIx lanes, three for MspI technical replicates, and '
                   'describes a 27-base realignment window for affected reads. '
                   'The selected archive records say Genome Analyzer II and store 35 bases '
                   'for HpaII or 34 for MspI replicate 1. No index read is reported.'))
    g.add_source_item(SourceItem(
        'help_rt_and_library_geometry', 'Native HELP-tagging cDNA priming and library assembly',
        'The published Methods do not identify the SuperScript III kit catalog or the RT primer. '
        'The period Invitrogen 18080051.pps guide leaves multiple priming modes. The native '
        'AS-side initiation, end-preparation stocks and occupied PCR and PSeq placements remain open. '
        'Conditional PS priming and PSeq contacts do not establish the structure of the reported 125-bp band.'))
    g.cover_source_item(SourceCoverage(
        'help_rt_and_library_geometry', 'modelled', 'library',
        reason='Reviewed 2026-12-21: published Methods line 111, Figure 1 and Table S9; Ambion '
               'MEGAshortscript 1354M Rev. E; Invitrogen SuperScript III 18080051 (2003). The study does '
               'not name its RT primer. The only Table S9 oligos complementary to the transcript 3′ end '
               'are PS and PSeq (both end in the AS1 sequence); PS is drawn as the inferred '
               'sequence-specific RT primer, and either choice gives the same PE/PS amplicon after PCR. '
               'The T7 start follows the standard class III promoter in the printed AE1 (GGG start); '
               'run-off ends at the AS2 3′ end. End repair and dA tailing follow the printed operations; '
               'their reagent stocks are not named and do not change the drawn ends. The amplicon is '
               '112 bp with a 27-bp tag versus a reported ~125-bp band; the page states this.'))
    return g


PAGE_FILE = 'help-tagging.html'


def render_page():
    from chemdraw import MolecularState, Workflow
    from protocol_views import SequencingReadout, assemble_page
    hpaii = graph_for_channel('hpaii').require_publishable()
    mspi = graph_for_channel('mspi')
    plan = hpaii.sequencing['library']
    ps_copy = opposite_pcr_contact_reference().product()
    pseq = conditional_pseq_contact(ps_copy)
    motif_start, motif = conditional_read_boundary(pseq)
    states = hpaii.materials
    start = states['a_tail_product']
    route = Workflow(MolecularState('dA-tailed AE-bearing genomic tag after EcoP15I cleavage and end repair',
                                    tuple(start.state.rows())), track_graph=False)
    for key, title, note in (
        ('as_ligated', 'Ligate the AS adapter to the dA-tailed tag',
         'The AS1 3′ dT pairs with the added dA; AS2 seals to the tag 3′ end.'),
        ('ivt_product', 'INFERRED — T7 transcribes from the AE promoter through the tag into AS',
         'Only molecules with an AE end carry the promoter, which selects against AS–AS products.'),
        ('rneasy_kept', 'Recover the transcribed RNA', 'The original DNA is left behind in the cleanup.'),
        ('cdna', 'INFERRED — PS primes first-strand cDNA on the AS end of the transcript',
         'The PS 3′ end pairs with the AS-derived RNA; the cDNA copies the tag and the PE interval.'),
        ('pcr_product', 'INFERRED — PE and PS amplify the cDNA',
         'PE pairs with the copied AE interval; PS adds the P5 end to the opposite end.'),
    ):
        output = states[key]
        route.react(title, output.state.rows(), name=output.label, note=note)
    return assemble_page(hpaii, (
        head('HELP-tagging'),
        '<main class="wrap" data-protocol-complete="true"><h1>HELP-tagging</h1>',
        '<p>HELP-tagging counts EcoP15I tags next to HpaII sites to measure CpG methylation; MspI '
        'libraries give methylation-insensitive reference counts. A T7 promoter in the AE adapter '
        'lets in vitro transcription select AE–tag–AS molecules. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p><a href="https://doi.org/10.1186/gb-2010-11-4-r36">Suzuki et al. 2010, Genome Biology</a></p>',
        info('INFERRED — the study does not name its RT primer. PS, the only listed PCR primer that '
             'pairs with the transcript 3′ end, is drawn as the RT primer; PSeq would give the same '
             'amplicon. The T7 start follows the printed promoter.'),
        '<details><summary>HpaII digest, AE ligation, EcoP15I cleavage and end preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(hpaii, 'a_tail_product', stop_steps={'allocate'})),
        '</details>',
        '<h2>From the AE-bearing tag to the sequencing library</h2>',
        workflow_panel(route),
        SequencingReadout('library', caption='INFERRED — PE/PS library with the PSeq Read 1 contact.',
                          note='Read 1 starts at the genomic tag next to the CCGG site. Tags are counted '
                               'per site; detected 3′ adapter bases are masked and bases 2–28 realigned.'),
        info(f'The authors report a 125-bp library band. The PE/PS amplicon with a 27-bp tag spans '
             f'{len(ps_copy)} bases; the gel size does not locate the difference. '
             f'The reported terminal signature <code>{motif}</code> starts at base {motif_start} of this '
             'reference; the reported motif starts cluster at positions 25 and 26.'),
        '<details><summary>Independent HpaII and MspI archive records</summary>',
        '<p>The reported instrument is GA IIx. Both archive records name Genome Analyzer II. '
        'The stored lengths do not specify the run program.</p>',
        '<ul><li>HpaII GSM498221: fixed 35 bases. '
        f'<a href="{HELP_ARCHIVE["hpaii"].source_url}">SRR039197</a></li>',
        '<li>MspI replicate 1 GSM498218: fixed 34 bases. '
        f'<a href="{HELP_ARCHIVE["mspi"].source_url}">SRR039194</a></li></ul>',
        '</details>',
        '<details><summary>Full HpaII channel preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(hpaii, 'library'), caption='HpaII channel preparation'),
        '</details>',
        '<details><summary>Full MspI channel preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(mspi, 'library'), caption='MspI channel preparation'),
        '</details>',
        '<p class="research-notes"><a href="01_chemistry.html">Research notes</a></p></main>',
    ))


def protocol_graph():return graph_for_channel()
def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=source_oligo('as1');c('TerminalPSbondretainsactualTnucleotide',(a.sequence[-1],a.ps_after),('T',(len(a.sequence)-2,)))
    c('AEsource5CGoverhangandcomplementbody',AE2, 'CG'+revcomp(AE1[1:]))
    r=SelectedIVTReference('ACGTTCAG',1,7);c('IVTcreatesRNAcomplementwithoutrewritingDNA',(r.new_rna,r.template_5to3),('UGAACG','ACGTTCAG'))
    c('ExplicitRTregisterextendsrealprimeronly',r.selected_first_cdna('CG',2),'CGTTCA')
    try:r.selected_first_cdna('AA',2);bad=False
    except ValueError:bad=True
    c('InvalidRTregisterrejected',bad,True)
    g=protocol_graph();h=graph_for_channel('mspi');c('Unuseddigestremainsphysical',g.terminals['digest_remainder'].disposition,Disposition.UNRESOLVED)
    c('IVTRNAiscreatedfromretainedDNAproduct',g.steps['ivt'].inputs[0].material,'minelute_kept')
    c('RT receives the retained AS-bearing RNA after the cleanup',
      (g.steps['rt'].inputs[0].material, g.materials['rneasy_kept'].state.strands['T7 RNA'].segs[-1].top),
      ('rneasy_kept', AS2.replace('T', 'U')))
    rt_contact = conditional_as_rt_contact(g.materials['rneasy_kept'].state)
    seq_contact = conditional_pseq_contact(opposite_pcr_contact_reference().product())
    c('The conditional PS and PSeq contacts span the expected AS-derived tract',
      (rt_contact.strands['PS'].segs[-1].top, seq_contact.anneal_nt, seq_contact.product().segments[1].placeholder),
      (AS1, len(AS1), True))
    c('Conditional read projection recovers the reported digest and restriction-site signature',
      conditional_read_boundary(seq_contact), (26, 'CGCTGCTG'))
    c('NoRNAhydrolysisinvented','rnase_h' not in g.steps,True)
    c('BothsourcechannelsretainIVTselection','ivt' in h.steps,True)
    c('Archive evidence is attached to its own restriction channel',
      (g.sequencing['library'].deposited_reads, h.sequencing['library'].deposited_reads),
      ((HELP_ARCHIVE['hpaii'],), (HELP_ARCHIVE['mspi'],)))
    c('HpaII route is publishable',g.publication_problems(),[])
    src=Source(sources_root()/'help-tagging__10.1186+gb-2010-11-4-r36'/'gb-2010-11-4-r36_supp_gb-2010-11-4-r36-S1.PDF.txt','get_sources --slugs help-tagging__10.1186+gb-2010-11-4-r36;TableS9originalp218rendered')
    if have(c,src,label='PublishedTableS9'):
        text=''.join(src.path.read_text().split());c('WholemodifiedAS1sourceverified',AS1[:-1]+'-x-T' in text,True);c('WholeAE1caseandAE2modificationpreserved',('A'+T7+PE) in text and ('p-'+AE2[:2]+AE2[2:-len(T7)]+T7.translate(str.maketrans('acgt','tgca'))[::-1]) in text,True)
    c.report()
if __name__=='__main__':selftest()
