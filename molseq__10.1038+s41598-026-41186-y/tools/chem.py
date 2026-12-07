"""Published MOLseq: source-owned photocleavable letters and partial RNA library.

The local linker descriptor preserves a non-nucleotide boundary. It is not an
atomic photolysis model or a claim of quantitative cleavage/ligation in cells.
"""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene,Segment,Construct,revcomp,feature,MolecularState,Workflow,workflow_panel
from protocol_model import role
from nextera import ADAPTOR_S5,ADAPTOR_S7
from protocol_graph import (ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,
                            SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition)
from pcr import PCRGeometry,PCRPrimer
from adapter_ligation import AdapterLigationGeometry
HANDLE='AGAGAATGGATAGGTTGTGT'
LETTERS={'L1':HANDLE,'L2':'ATGGAAGAGATGTGTTAGGT','L3':'TAGGTTGTGTAGAGAATGGA','L4':'TGTGTTAGGTATGGAAGAGA'}
SPLINTS={'12':'TCTCTTCCATACACA','21':'TCCATTCTCTACCTA','31':'TCCATTCTCTTCCAT','42':'TCTCTTCCATTCTCT'}
SMART3='ACGAGCATCAGCAGCATACGA'
LD_REVERSE='AAGCAGTGGTATCAACGCAGAGT'
TSO='AAGCAGTGGTATCAACGCAGAGTACATrGrG+G'
ENRICH_FORWARD=ADAPTOR_S5+SMART3
ENRICH_REVERSE=ADAPTOR_S7
RT_PRIMER='/5Phos/'+HANDLE+'N'*20+'T'*30
AUTHORITY='Published PMC13136315 main46–70/100–110/124–168, actual MethodsPDFp9; published SI Figs1/2/4 and Table1 actualp6–8. Two originals; preprint and AIP excluded.'

@dataclass(frozen=True)
class PhotoLetter:
    """Ordered DNA cap / non-nucleotide iSpPC / retained letter, from SI Table1."""
    name: str
    cap: str
    body: str
    linker: str='/iSpPC/'
    def __post_init__(self):
        if not self.cap or not self.body or set(self.cap+self.body)-set('ACGT'):
            raise ValueError('Explicit DNA parts required on either side of PC')
        if self.linker!='/iSpPC/':
            raise ValueError('This source-owned descriptor only covers the cited iSpPC reagent')
    @property
    def ordering(self):
        return self.cap+self.linker+self.body
    @property
    def nucleotide_count(self):
        return len(self.cap)+len(self.body)
    @property
    def identifier_feature(self):
        return feature('molseq.'+self.name.lower(),'spatial_barcode','fixed',group='molseq.spatial',part=self.name.lower())
    def cleaved_class(self):
        return {'identifier_feature':self.identifier_feature,'retained_DNA':self.body,'retained_5prime':'P',
                'separated_cap_DNA':self.cap,'linker_fragment_chemistry':'unassembled',
                'scope':'Source SI Fig2 cleaved class only; intact/off-target/damaged classes and yields unassigned'}

def letter(name):
    return PhotoLetter(name,'T'*20,LETTERS[name])

def letter_scene(name):
    reagent = letter(name)
    scene = Scene()
    scene.strand(name, [Segment('T20 cap', reagent.cap),
                        role('iSpPC photocleavable spacer'),
                        Segment(name+' body', reagent.body, feature=reagent.identifier_feature)],
                 mod3='OH')
    return scene


def literal_scene(seq,mod5='',mod3=''):
    s=Scene();s.strand('oligo',[Segment('source ordering',seq)],mod5=mod5,mod3=mod3);return s

def primer_scene():
    s=Scene();s.strand('primer',[Segment('source handle',HANDLE),
        Segment('source random window','N'*20,placeholder=True,note='Purpose unassigned, not automatically UMI'),
        Segment('polyT','T'*30)],mod5='P');return s

def local_interface(incoming,prior,splint):
    """Exact declared local nick geometry; upstream PC/full cDNA remain outside view."""
    if revcomp(splint)!=incoming[-5:]+prior[:10]:
        raise ValueError('Source splint does not bridge supplied incoming3end and prior5end')
    names=[name for name,seq in LETTERS.items() if seq==incoming]
    if len(names)!=1:raise ValueError('Local incoming letter must identify one source-written MOLseq letter')
    identifier=letter(names[0]).identifier_feature
    s=Scene();s.strand('incoming',[Segment('incoming head',incoming[:-5],feature=identifier),
        Segment('incoming tail',incoming[-5:],feature=identifier)],
        mod5='T20/iSpPC/ cap (not drawn)',mod3='OH')
    s.anneal('splint',[Segment('prior complement',splint[:10]),Segment('incoming complement',splint[10:])],
             to='incoming',pair=('incoming complement','incoming tail'),unpaired=('prior complement',))
    s.anneal('prior',[Segment('prior head',prior[:10]),Segment('prior remainder',prior[10:])],
             to='splint',pair=('prior head','prior complement'),unpaired=('prior remainder',),mod5='P')
    s.ligation_end('incoming','incoming tail',kind='splinted',polarity='3-prime',owner='adapter')
    s.ligation_end('prior','prior head',kind='splinted',polarity='5-prime',owner='substrate')
    return s

def unknown_template(label):
    scene = Scene()
    scene.strand('template', [role('Molecular structure unresolved')], label=label)
    return scene

def protocol_graph():
    g=ProtocolGraph('MOLseq published spatial transcriptome preparation',authority=AUTHORITY,representation='published_instance')
    x=g.input('cells','Source plated adjacent U2OS/MEF regions; plating/precoating outside selected graph',K.BIOLOGICAL,primary=True)
    def inp(key,label,kind=K.CONDITION,role=R.CONDITION,**kw):
        return(g.input(key,label,kind,**kw),role)
    def op(key,label,kind,inputs=(),product='Source reaction mixture retaining incomplete substrates and free reagents until workup',
           *, state=None, **kw):
        nonlocal x
        if kind==S.GENERIC:kw['changes_molecule']=False
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);x=y
    def clean(key,label,*,state=None):
        nonlocal x
        y=g.product(key+'_kept','Physically retained source preparation; recovery/carryover unassigned',K.MOLECULAR, state=x.state if state is None else state, inferred=x.inferred)
        w=g.product(key+'_waste','Source removed wash/cleanup fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),inp(key+'_condition',label)),(y,w));g.discard(w,'Source physical separation, not perfect molecular specificity.');x=y
    def pcr(key,label,forward=None,reverse=None,enzyme='Source catalyst component; historical identity unassembled',
            *, state=None):
        bulk=g.input(key+'_stock','Aggregate actual source PCR supplies; packaging/stockcount/quantities/internal historical formulation unassigned',K.MOLECULAR)
        e=g.product(key+'_enzyme',enzyme,K.CATALYST);n=g.product(key+'_nts','Nucleotide component of aggregate actual PCR supplies; packaging unassigned; pool/dose unassigned',K.MOLECULAR)
        f=g.product(key+'_forward','Forward-primer component of aggregate actual PCR supplies; packaging unassigned',K.OLIGO,state=literal_scene(forward)if forward else None)
        r=g.product(key+'_reverse','Reverse-primer component of aggregate actual PCR supplies; packaging unassigned',K.OLIGO,state=literal_scene(reverse)if reverse else None)
        b=g.product(key+'_buffer','Condition component of aggregate actual PCR supplies; packaging unassigned',K.CONDITION)
        g.react(key+'_components','Expose aggregate actual PCR supplies; packaging/stockcount unassigned, not an asserted prepared premix',S.GENERIC,((bulk,R.TEMPLATE),),(e,n,f,r,b),changes_molecule=False)
        op(key,label,S.PCR,((e,R.CATALYST),(n,R.STRUCTURAL),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(b,R.CONDITION)),
           state=state,
           geometry=PCRGeometry.unavailable(
               x.state if x.state is not None else unknown_template(x.label),
               reason='Complete incoming molecules, occupied primer sites and native PCR products remain unresolved.'))
    op('fix','Source4percentPFAin1xDPBS; duration unassigned',S.CROSS_LINKING,(inp('pfa','SourceDPBS/fixation environment; duration unassigned'),inp('pfa_reagent','Actual source4percentPFA molecular contribution',K.MOLECULAR,R.STRUCTURAL)))
    primer=g.input('rt_primer','Source1uM '+RT_PRIMER,K.OLIGO,state=primer_scene(),chemical_state={'source_ordering':RT_PRIMER,'N20_purpose':'unassigned'})
    op('hybridize','SourcepolyTprimer1uM/2xSSC37Covernight',S.HYBRIDIZATION,((primer,R.STRUCTURAL),inp('hybridization','SourceSSC/temperature')))
    clean('primer_wash','Source2x30percentformamide/2xSSC47C30min,2xDPBS,2xwater,2xSSC; remove unbound/non-specific primer')
    template=g.product('rt_template','Same retained cellularRNA component',K.MOLECULAR);p=g.product('retained_primer','Co-retained sourcepolyTprimer component; occupancy unassigned, no fresh addition',K.OLIGO,state=primer_scene())
    g.react('retained_components','Same-tube components, no physical separation',S.GENERIC,((x,R.TEMPLATE),),(template,p),changes_molecule=False);x=template
    tso=g.input('tso','Source2.5uM '+TSO,K.OLIGO,chemical_state={'source_ordering':TSO,'terminal_modifications':'rG/rG/LNA-G'})
    op('rt','SourceMaximaHMinus10Uul37Covernight withTSO, two distinct RNase inhibitors600Uml each',S.REVERSE_TRANSCRIPTION,
       ((p,R.STRUCTURAL),(tso,R.STRUCTURAL),inp('rt_nts','Source1.875mMdNTPmix(25mMeachstock); convention unassigned',K.MOLECULAR,R.STRUCTURAL),
        inp('maxima','SourceMaximaHMinus',K.CATALYST,R.CATALYST),inp('rt_conditions','Source1xMaximaRTbuffer'),inp('murine_inhibitor','Actual source murineRNaseinhibitor600Uml contribution',K.MOLECULAR,R.STRUCTURAL),inp('rnasin_plus','Actual source RNasinPlus600Uml contribution, distinct from murine inhibitor',K.MOLECULAR,R.STRUCTURAL)),product='SourcecDNA/RNA/template-switch classes and residual reagents; complete products unassembled',
       state=chain_scene())
    clean('rt_wash','Source2xSSCtwice/PBStwice afterRT')
    def letter_step(name, chain, key):
        previous = LETTERS[chain[-1]] if chain else HANDLE
        incoming = LETTERS[name]
        splint = checked_splint(incoming, previous)
        geometry = AdapterLigationGeometry.known(
            'splinted', x.state, local_interface(incoming, previous, splint),
            statement='Supplementary Table 1 splint pairs to the incoming 3′ end '
                      'and the retained 5′ end across the nick.')
        adapter = g.input(key+'_letter', name+' in a separate capped-letter aliquot',
                          K.ADAPTER, state=letter_scene(name),
                          chemical_state={'source_ordering': letter(name).ordering})
        bridge = g.input(key+'_splint', 'Selected source splint for '+name,
                         K.OLIGO, state=literal_scene(splint))
        product_view = chain_scene((*chain, name), uncaged=False)
        product_view.strand('independent source splint', [Segment('Source splint', splint)],
                            label='Separate splint in the same reaction before washing')
        product_view.note('independent source splint',
                          'The splint is not incorporated into the capped chain. '
                          'Post-ligation wash recovery and exact association remain open.')
        result = g.product(key+'_product',
                           'Capped '+name+' chain; separate splint and other cellular classes co-carried',
                           K.MOLECULAR, state=product_view, inferred=True)
        g.react(key, 'INFERRED representative ligation of '+name, S.LIGATION,
                ((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(bridge,R.STRUCTURAL),*supplies),
                (result,), geometry=geometry)
        return result

    supplies = (inp('barcoding_atp','Actual source ATP2mM supplementation; stock-versus-final convention unassigned',K.MOLECULAR,R.STRUCTURAL),
                inp('barcoding_dtt','Actual source DTT2mM supplementation; stock-versus-final convention unassigned',K.MOLECULAR,R.STRUCTURAL),
                inp('quickligase','SourceQuickLigase40Uul',K.CATALYST,R.CATALYST),
                inp('barcoding_conditions','Source per-ligation conditions; staged aliquots, literal 132nM Tris stock'))
    def uncage_letter(chain, prefix, output_key):
        name = chain[-1]
        light = g.input(prefix+'_light', 'Patterned 365 nm light for the selected region', K.CONDITION)
        uncaged = g.product(prefix+'_uncaged_chain', 'Representative exposed '+name+' 5′ phosphate',
                            K.MOLECULAR, state=chain_scene(chain), inferred=True)
        cap = g.product(prefix+'_cap', 'Released T20 cap and linker-derived material',
                        K.MOLECULAR, state=separated_cap_scene(name), inferred=True)
        g.react(prefix+'_photocleave', 'Expose the retained '+name+' 5′ phosphate', S.CHEMICAL_CONVERSION,
                ((x,R.TEMPLATE),(light,R.CONDITION)), (uncaged,cap))
        kept = g.product(output_key, 'Washed preparation with the representative uncaged chain',
                         K.MOLECULAR, state=uncaged.state, inferred=True)
        wash = g.product(prefix+'_wash_product', 'Source post-cleavage wash fractions', K.WASTE)
        g.react(prefix+'_wash', 'Wash after irradiation', S.CLEANUP,
                ((uncaged,R.TEMPLATE),(cap,R.TEMPLATE),
                 inp(prefix+'_wash_condition','Source PBS then water washes')), (kept,wash))
        g.discard(wash, 'Removed wash fractions; cap clearance and co-carried classes remain unassigned.')
        return kept

    x = letter_step('L2', (), 'first_letter')
    clean('first_letter_wash', 'Wash after representative L2 ligation',
          state=chain_scene(('L2',), uncaged=False))
    x = uncage_letter(('L2',), 'first_uncage', 'uncaged_l2_kept')
    x = letter_step('L4', ('L2',), 'next_letter')
    clean('next_letter_wash', 'Wash after representative L4 ligation',
          state=chain_scene(('L2','L4'), uncaged=False))
    x = uncage_letter(('L2','L4'), 'spatial_barcoding', 'spatial_barcoding_product')
    tag=g.input('smart3_tag','Source finalSmartSeq3sequence '+SMART3,K.OLIGO,state=literal_scene(SMART3))
    ordered_tag = tag.state.strands['oligo'].segs[0]
    barcoded_chain = x.state.strands['chain']
    tag_product = Scene()
    tag_product.strand('chain', [
        replace(ordered_tag, name='SmartSeq3 region', inferred=True),
        role('unassigned tag junction', inferred=True),
        *barcoded_chain.segs,
    ], label='INFERRED — source-ordered SmartSeq3–barcode–cDNA region')
    tag_product.note('chain', 'Supplementary Figure 1 places SmartSeq3 before the barcode. '
                     'Exact attachment and terminal chemistry remain unresolved.')
    for left, right in zip(barcoded_chain.segs, barcoded_chain.segs[1:3]):
        tag_product.junction('chain', left.name, right.name, 'retained letter ligation junction')
    op('final_tag', 'Ligate the SmartSeq3 tag to barcoded cDNA', S.LIGATION,
       ((tag, R.STRUCTURAL),
        inp('final_tag_preparation', 'Final ligation supplies; historical stock and splint unresolved',
            K.MOLECULAR, R.STRUCTURAL)),
       geometry=AdapterLigationGeometry.unavailable(
           'The representative barcoded cDNA carries its previously exposed 5′ phosphate. '
           'The SmartSeq3 strand ends, splint and exact sealed junction remain unresolved.',
           x.state, tag.state),
       product='SmartSeq3-tagged barcoded cDNA preparation; exact attachment unresolved',
       state=tag_product, source='Published Methods, PMC13136315 line 168; Supplementary Figure 1 and Table 1')
    solution = g.product('extracted_solution',
                         'Aspirated DNA-containing solution after extraction',
                         K.MOLECULAR, state=x.state)
    residual=g.product('cell_residual','Unaspiratedfixedcell/surfacefraction; laterfateunassigned',K.MOLECULAR)
    extraction_source = 'Published MOLseq Methods, PMC13136315 lines 164–168'
    extraction = g.input('extraction_condition', '50 µL water with 0.1% Triton X-100',
                         K.CONDITION, source=extraction_source)
    g.react('extract', 'Extract DNA at 93 °C for 4 min and aspirate the solution',
            S.EXTRACTION, ((x, R.TEMPLATE), (extraction, R.CONDITION)),
            (solution, residual), source=extraction_source)
    g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'Sourceaspiratessolution; cell/surfaceresidualnotimplicitlysequenced.'));x=solution
    cooling = g.input('cool_extract_condition', 'Room-temperature hold of the transferred solution',
                      K.CONDITION, source=extraction_source)
    op('cool_extract', 'Cool the transferred DNA-containing solution before LD-PCR',
       S.THERMAL_TREATMENT, ((cooling, R.CONDITION),), state=solution.state,
       product='Cooled aspirated barcoded cDNA preparation', source=extraction_source)
    g.declare_reviewed_scope((cooling.id, 'cool_extract'), extraction_source)
    pcr('ld_pcr','SourceLD-PCR perTakaraSmartseqV4 instructions; exact cycle count unassembled',SMART3,LD_REVERSE,'SourceSeqAmpDNApolymerase from same preparedPCRstock', state=reference_scene('ld'))
    clean('ld_clean','Source0.8xAMPureXP')
    xt_stock = g.input('xt_preparation', 'Source Nextera XT tagmentation preparation', K.MOLECULAR)
    xt_enzyme = g.product('xt_transposase', 'Transposase component of the loaded stock', K.CATALYST)
    xt_adapter = g.product('xt_adapter', 'Loaded adapter DNA component; whole strands unresolved', K.ADAPTER)
    g.react('xt_components', 'Identify the co-present transposase and adapter components',
            S.GENERIC, ((xt_stock, R.TEMPLATE),), (xt_enzyme, xt_adapter), changes_molecule=False)
    tag_parts = x.state.strands['top'].segs
    insert_index = next(i for i, segment in enumerate(tag_parts) if segment.name == 'RNA-derived cDNA / switch')
    retained_parts = [*tag_parts[:insert_index],
                      role('Retained RNA-derived fragment; endpoint open', inferred=True),
                      role('Tn5-derived end; strand and junction open', inferred=True)]
    tagged_view = Scene.duplex(
        retained_parts, unpaired=tuple(seg.name + "'" for seg in retained_parts if seg.is_role_token()),
        label='INFERRED — tag-retaining fragment class selected for 5′ enrichment',
    )
    tagged_view.note('top', 'MOLseq explicitly enriches tag-bearing 5′ fragments. This view follows '
                            'that class and leaves the tagmentation junction unassigned.')
    op('tagment', 'INFERRED — follow a tag-retaining fragment after Nextera XT', S.TAGMENTATION,
       ((xt_enzyme, R.CATALYST), (xt_adapter, R.STRUCTURAL)),
       state=tagged_view, product='Tagmented cDNA preparation; occupied adapter junctions remain open')
    pcr('enrich','Source5primeenrichmentPCR, not unbiased wholetranscriptome molecule recovery',ENRICH_FORWARD,ENRICH_REVERSE,
        state=reference_scene('enriched'))
    clean('enrich_clean','Source0.8xAMPureXP')
    pcr('index_pcr','Source furtherPCR addsP5/i5/P7/i7; actual index identities/wholeprimers unassembled', state=indexed_library_reference())
    clean('index_clean','Source0.8xAMPureXP')
    used=g.product('load_selected','Actual selected libraryloading contribution; amountunassigned',K.MOLECULAR,state=x.state)
    rest=g.product('load_remainder','Untransferred preparedlibrary stock; amountunassigned',K.MOLECULAR,state=x.state)
    g.react('loading_allocation','Select physical sequencing contribution without whole-stock assumption',S.SPLIT,((x,R.TEMPLATE),),(used,rest),changes_molecule=False)
    g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Untransferred productionstock'));x=used
    lib=g.product('library','SourceMOLseqsequencingpreparation; full molecules/read cycle mapping unassembled',K.LIBRARY,state=x.state)
    g.react('load','SourceMiSeqloading',S.GENERIC,((x,R.TEMPLATE),),(lib,),changes_molecule=False)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_uses={'Read 1': 'Spatial barcode filtering', 'Read 2': 'Transcriptome alignment'},
        limitation='The published Methods report a MiSeq v3 150-cycle kit and paired-end reads. '
                   'Exact read and index cycle allocations and native primer contacts remain open.',
    ))
    g.add_source_item(SourceItem('selected',AUTHORITY,'Literal132nMTris confirmed in mainXML+originalPDFp9; intended concentration unresolved. Source run-description statements not silently repaired.'))
    return _publication_scope(g)

def rt_binding():
    sc=Scene();sc.strand('rna',[role('mRNA body; sequence unassigned',inferred=True),Segment('minimum polyA site','A'*30,inferred=True)],label='INFERRED — minimal poly(A) binding reference')
    parts=primer_scene().strands['primer'].segs
    sc.anneal('primer',list(parts),to='rna',pair=('polyT','minimum polyA site'),mod5='P',label='Source polyT RT primer; N20 purpose unassigned')
    sc.arrow('primer','RT extends into RNA body')
    return sc


def checked_splint(incoming,prior):
    matches=[seq for seq in SPLINTS.values() if revcomp(seq)==incoming[-5:]+prior[:10]]
    if len(matches)!=1:raise ValueError('No unique source-written splint for this supplied local interface')
    return matches[0]


def separated_cap_scene(name):
    scene = Scene()
    scene.strand('released cap', [Segment('T20 cap', letter(name).cap, inferred=True),
                 role('linker-derived material; exact chemistry unassigned', inferred=True)],
                 label='INFERRED — released classes')
    return scene


def chain_scene(names=(),*,uncaged=True):
    prior=HANDLE
    for name in names:
        local_interface(LETTERS[name],prior,checked_splint(LETTERS[name],prior))
        prior=LETTERS[name]
    sc=Scene();parts=[Segment(name,LETTERS[name],inferred=True,feature=letter(name).identifier_feature)for name in reversed(names)]
    parts += [Segment('prior RT capture handle',HANDLE,inferred=True),role('continuing cDNA; omitted',inferred=True)]
    outer_end = 'P' if uncaged else 'T20/iSpPC/ cap (not drawn)'
    sc.strand('chain', parts, label='INFERRED — retained local DNA chain', mod5=outer_end)
    for left, right in zip(parts, parts[1:len(names)+1]):
        sc.junction('chain', left.name, right.name, 'letter ligation junction')
    if names and not uncaged:sc.note('chain','The retained DNA body remains attached to its source T20/iSpPC cap.')
    return sc


def local_ligation_trace():
    w=Workflow(MolecularState('INFERRED — local component example; not a reconstructed ROI schedule',tuple(chain_scene().rows())),track_graph=False)
    w.react('Splint21 aligns incoming L2 3′OH with the prior handle 5′P',local_interface(LETTERS['L2'],HANDLE,SPLINTS['21']).rows(),
            name='Known local complementary interface; upstream cap/cDNA outside this window',
            note='The splint bridges five incoming3′bases and ten prior5′bases. Scene checks both antiparallel pairs. The whole source letter is T20/iSpPC/L2, not an uncapped20-mer; the local interface does not draw the upstream cap or full cDNA.')
    w.react('Ligase joins L2 to the prior handle',chain_scene(('L2',),uncaged=False).rows(),
            name='INFERRED — one capped letter body added to the retained chain',
            note='Incoming3′OH joins prior5′P. The newly outer letter retains its T20/photocleavable cap, preventing a free outer5′phosphate until light cleavage. This is a conditional product order, not a quantitative cellular ligation result.')
    w.react('365 nm light exposes the retained L2 5′phosphate',
            [*chain_scene(('L2',)).rows(), *separated_cap_scene('L2').rows()],
            name='INFERRED — retained L2 body is ready for another supplied letter',
            note='The separated T20cap/linker-derived material is not the retained barcode and is not silently converted to DNA bases. Physical washing follows light; intact/off-target/damaged classes and clearance yields remain unassigned.')
    w.react('Splint42 aligns incoming L4 with retained L2',local_interface(LETTERS['L4'],LETTERS['L2'],SPLINTS['42']).rows(),
            name='Known second local nick; the rest of the prior chain is outside this window',
            note='The prior capture handle and downstream cDNA remain in the molecule even though this binding-site window shows only the two source letter bodies and splint.')
    w.react('Ligase extends the local chain with L4',chain_scene(('L2','L4'),uncaged=False).rows(),
            name='INFERRED — 5′L4–L2–prior handle3′, with a new outer cap',
            note='Incoming letters prepend at the5′end; addition chronology and displayed5′to3′sequence order differ. These two interfaces alone do not establish the full co-culture illumination, splint-pool or cap history.')
    w.react('Wash and expose the retained L4 end for a possible next join',
            [*chain_scene(('L2','L4')).rows(), *separated_cap_scene('L4').rows()],
            name='INFERRED — exposed local L4–L2 chain in the retained preparation',
            note='The demonstrated photocleavage mechanism is applied to the representative L4 end. The final adapter attachment remains a separate source-limited step.')
    return w


def primer_reference(stage='ld'):
    barcode=role('spatial barcode',inferred=True,
                 molecular_feature=feature('molseq.reference.spatial','spatial_barcode','unknown'))
    prefix=[Segment('SmartSeq3 tag',SMART3,inferred=True),barcode,
            Segment('RT capture handle',HANDLE,inferred=True),Segment('N20; purpose unassigned','N'*20,placeholder=True,length_bp=20,inferred=True),
            Segment('polyT primer-derived region','T'*30,inferred=True)]
    if stage=='ld':
        body=role('RNA-derived cDNA / switch',inferred=True)
        end=Segment('copied TSO DNA',revcomp(TSO.split('r')[0]),inferred=True)
        template=Construct([*prefix,body,end])
        geom=PCRGeometry.exact(template,PCRPrimer('SmartSeq3',SMART3,len(SMART3)),PCRPrimer('LD reverse',LD_REVERSE,len(LD_REVERSE)),
            statement='Conditional source-ended cDNA reference only; actual complete spatial schedule and tissue RT/switch occupancy remain unassembled.')
        result=template
    elif stage=='enriched':
        body=role('retained RNA-derived fragment',inferred=True)
        end=Segment('copied opposite Nextera arm',revcomp(ENRICH_REVERSE),inferred=True)
        template=Construct([*prefix,body,end])
        geom=PCRGeometry.exact(template,PCRPrimer('5prime forward',ENRICH_FORWARD,len(SMART3)),PCRPrimer('5prime reverse',ENRICH_REVERSE,len(ENRICH_REVERSE)),
            statement='Conditional later copied-end reference for a tag-retaining fragment; actual Tn5 integration/gap-fill products and occupied genomic sites are not reconstructed.')
        result=Construct([Segment('forward Nextera arm',ADAPTOR_S5,inferred=True),*prefix,body,end])
    else:raise ValueError('unknown MOLseq primer reference')
    expected=geom.forward.sequence+template.top()[geom.forward_hit.end:geom.reverse_hit.start]+revcomp(geom.reverse.sequence)
    if result.top()!=expected:raise ValueError('MOLseq reference loses a source primer or template contribution')
    return result


def reference_scene(stage):
    con=primer_reference(stage)
    return Scene.duplex(list(con),unpaired=tuple(seg.name+"'" for seg in con if seg.is_role_token()),label='INFERRED — '+stage+' primer-arm reference')


def indexed_library_reference():
    final_parts=[role('P5-side junction',inferred=True),role('unassigned i5 index',inferred=True,molecular_feature=feature('molseq.reference.i5','sample_index','unknown')),*list(primer_reference('enriched')),role('unassigned i7 index',inferred=True,molecular_feature=feature('molseq.reference.i7','sample_index','unknown')),role('P7-side junction',inferred=True)]
    return Scene.duplex(final_parts,unpaired=tuple(seg.name+"'" for seg in final_parts if seg.is_role_token()),label='INFERRED — indexed DNA-library reference')

def walkthrough(graph):
    initial=Scene();initial.strand('rna',[role('RNA in plated U2OS/MEF cells; sequence unassigned')],label='Fixed adjacent cell populations')
    w=Workflow(MolecularState('0 · Source U2OS/MEF preparation',tuple(initial.rows())),track_graph=False)
    def add(action,sc,name,note):w.react(action,sc.rows(),name=name,note=note)
    add('1 · Hybridize the phosphorylated polyT primer and wash',rt_binding(),
        'INFERRED — minimum binding-site reference, not a complete cellular RNA',
        'Fix cells with4%PFA/DPBS. Hybridize the source5′phosphorylated primer at1 µM in2×SSC,37°C overnight; wash twice in30%formamide/2×SSC at47°C30 min, then DPBS/water/SSC. Only the polyT binding portion pairs to poly(A); the capture handle and N20 window are nonbinding5′parts in this reference. N20 is not automatically a UMI.')
    add('2 · Reverse transcribe with Maxima H Minus and the source TSO',graph.materials['rt_product'].state,
        'INFERRED — root-bearing cDNA prefix; full RNA/switch product unassembled',
        'RT is37°C overnight with10 U/µl MaximaHMinus, source2.5 µM TSO, dNTP mix and two distinct RNase inhibitors at600 U/ml each. The retained primer is not added a second time after washing. TSO ends rGrG+G; the terminal+G is LNA-G. RNA/cDNA occupancy and the complete switched junction remain unassembled; no RNA-removal step is inferred from this focused cDNA view.')
    barcoded=Scene();barcoded.strand('cdna',[role('spatial letter chain; complete schedule unassembled',inferred=True,molecular_feature=feature('molseq.reference.spatial','spatial_barcode','unknown')),Segment('prior capture handle',HANDLE,inferred=True),role('continuing cDNA',inferred=True)],label='INFERRED — spatially written cDNA class')
    add('3 · Write spatial letters with splints, ligase, light and washes',barcoded,
        'INFERRED — reported barcode classes; detailed ROI history remains compound',
        'Per source round:0.4 µM letters and splints,40 U/µl QuickLigase,1×buffer/0.1%Triton,1 h at room temperature in dark. Wash, then selected365 nm DMD exposure3 mW/mm² for30 s and wash again. The source names co-culture codesL1L3/L2L4; the complete chronological ROI/splint history is not inferred from those names. The separate21/42 local trace below explains the chemistry without claiming that full schedule.')
    add('4 · Ligate the final SmartSeq3 tag and extract',graph.materials['extracted_solution'].state,
        'INFERRED — recovered barcoded cDNA; final tag junction unresolved',
        'The source adds the SmartSeq3 sequence after barcode writing, then extracts with50 µl water/0.1%Triton at93°C for4 min. Aspirate the DNA-containing solution and cool to room temperature; remaining cell/surface material is not implicitly sequenced. Exact final-tag splint/occupied junctions remain unassembled. The reference uses known primer ends and an unassigned barcode/RNA/switch interval.')
    add('5 · LD-PCR with SmartSeq3 forward and TSO-related reverse primer',graph.materials['ld_pcr_product'].state,
        'INFERRED — both source primer footprints checked on the reference',
        'Use source SeqAmp and the cited TakaraSmartseqV4 instructions; exact historical programme/cycle count remains unassembled. SmartSeq3 primes the barcode side; LD reverse binds the copied TSO side. Source-source compatibility is checked on the declared conditional end reference, not a fabricated complete cellular transcript. Purify with0.8×AMPureXP.')
    add('6 · Tagment; select barcode-side molecules by custom 5′enrichment PCR',graph.materials['enrich_product'].state,
        'INFERRED — one tag-retaining copied-end reference; cut sites unassigned',
        'The source names NexteraXT FC-131-1024, followed by a custom forward primer composed of the exact Nextera Read1 arm plus SmartSeq3 and a Nextera Read2 reverse primer. The3′SmartSeq3 portion selects tag-bearing material; its5′Nextera arm is initially an overhang. The reference shows a later bounded product class, not a complete first Tn5 integration/gap-fill reaction or all fragment fates. Purify again with0.8×AMPureXP.')
    final=graph.materials['index_clean_kept'].state
    add('7 · Add P5/i5/P7/i7 by a further source PCR; clean',final,
        'INFERRED — final index-primer bodies and members remain unassigned',
        'The main reports index-adding PCR after enrichment and another0.8×AMPure cleanup. Exact loaded index-primer polymers, members and run masks are not filled from a current Nextera kit. Those unassembled outer arms do not turn the N20 RT window into a sample index or UMI.')
    add('8 · Select a loading contribution and sequence',final,
        'INFERRED — same prepared DNA library; computational filtering follows acquisition',
        'The source names MiSeqv3/MS-102-3001 as150-cycle and also says150paired-end reads. Both statements are retained; the exact mask is unassigned. Read1 is filtered for barcode content and the corresponding Read2 maps separately to mouse/human references. Barcode filtering and mapping are computation, not physical removal or degradation of library molecules.')
    return w


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    primer_reference('ld');primer_reference('enriched')  # Constructor checks source-primer/template contributions.
    try:checked_splint(LETTERS['L4'],HANDLE);bad_splint_accepted=True
    except ValueError:bad_splint_accepted=False
    c('Cannot substitute a nonmatching source splint for a local transition',bad_splint_accepted,False)
    c('PC is non-nucleotide, not added to DNA length',letter('L2').nucleotide_count,40)
    c('Cleaved class retains downstream DNA with5P',letter('L2').cleaved_class()['retained_DNA'],LETTERS['L2'])
    c('Separated cap persists as a distinct class',letter('L2').cleaved_class()['separated_cap_DNA'],'T'*20)
    c('The next letter consumes the washed, exposed L2 chain',
      g.steps['next_letter'].inputs[0].material, 'uncaged_l2_kept')
    c('Photocleavage separates the cap from the retained chain',
      g.steps['first_uncage_photocleave'].outputs, ('first_uncage_uncaged_chain','first_uncage_cap'))
    c('RT uses retained primer',g.steps['rt'].inputs[0].material,'rt_template')
    c('FinalTag follows actualbarcodingboundary',g.steps['final_tag'].inputs[0].material,'spatial_barcoding_product')
    root=sources_root()/Path(__file__).resolve().parents[1].name
    source=Source(root/'s41598-026-41186-y_supp_41598_2026_41186_MOESM1_ESM.pdf.txt','https://doi.org/10.1038/s41598-026-41186-y')
    if have(c,source):
        text=''.join(source.path.read_text().split())
        for index,name in enumerate(LETTERS,1):
            following=('Letter'+str(index+1)+'(L'+str(index+1)+')')if index<4 else'Letter1(L1)forfluorescentdetection'
            row=text.split('Letter'+str(index)+'('+name+')',1)[1].split(following,1)[0]
            c('Whole modified sourceletter row '+name,letter(name).ordering,row)
        rtrow=text.split('poly-Tprimerforreverse',1)[1].split('poly-Tprimerforbarcodesize',1)[0].replace('transcription','')
        c('Whole sourceRT row with interleaved column label removed',RT_PRIMER,rtrow)
        c('Whole sourceTSO',TSO in text,True)
        for name,seq in SPLINTS.items():c('Whole source splint '+name,seq in text,True)
        for name,seq in [('SmartSeq3',SMART3),('LDreverse',LD_REVERSE),('enrichForward',ENRICH_FORWARD),('enrichReverse',ENRICH_REVERSE)]:c('Whole sourceprimer '+name,seq in text,True)
    c('Loading uses selected contribution',g.steps['load'].inputs[0].material,'load_selected')
    c('Distinct actual RT inhibitor proteins contribute to RT',all(k in {i.material for i in g.steps['rt'].inputs} for k in ('murine_inhibitor','rnasin_plus')),True)
    c('Source-qualified publication gate',g.publishable,True);c.report()



PAGE_FILE='molseq.html'
REVIEWED_TARGETS=(
 'cells','pfa','pfa_reagent','fix','rt_primer','hybridization','hybridize','primer_wash_condition','primer_wash','retained_components','tso','rt_nts','maxima','rt_conditions','murine_inhibitor','rnasin_plus','rt','rt_wash_condition','rt_wash',
 'barcoding_atp','barcoding_dtt','quickligase','barcoding_conditions','first_letter_letter','first_letter_splint','first_letter',
 'first_letter_wash','first_letter_wash_condition','first_uncage_light','first_uncage_photocleave','first_uncage_wash','first_uncage_wash_condition',
 'next_letter_letter','next_letter_splint','next_letter','next_letter_wash','next_letter_wash_condition',
 'spatial_barcoding_light','spatial_barcoding_photocleave','spatial_barcoding_wash','spatial_barcoding_wash_condition','smart3_tag','final_tag_preparation','final_tag','extraction_condition','extract',
 'ld_pcr_stock','ld_pcr_components','ld_pcr','ld_clean_condition','ld_clean','xt_preparation','xt_components','xt_transposase','xt_adapter','tagment',
 'enrich_stock','enrich_components','enrich','enrich_clean_condition','enrich_clean','index_pcr_stock','index_pcr_components','index_pcr','index_clean_condition','index_clean','loading_allocation','load','library')
def _publication_scope(g):
    g.cover_source_item(SourceCoverage('selected','modelled','spatial_barcoding_wash'))
    g.declare_reviewed_scope(REVIEWED_TARGETS,AUTHORITY)
    return g.require_publishable()

def render_page():
    from page import head,caveat,table
    from chemdraw import panel
    from protocol_views import assemble_page,WorkflowSection,PlanLimitationSection
    g=protocol_graph()
    return assemble_page(g,[head('MOLseq'),'<main class="wrap" data-protocol-complete="true"><h1>MOLseq</h1><p>Light-controlled DNA-letter ligation records spatial selections on cDNA before transcriptome library preparation.</p><p><a href="https://doi.org/10.1038/s41598-026-41186-y">Defining published article</a> · <a href="01_molseq.html">Research note</a></p>',
      caveat('Selected published U2OS/MEF spatial-transcriptome preparation. Whole occupied cellular RNA/cDNA, chronological letter/splint/ROI schedule, complete photocleavage byproducts, final PCR molecules and sequencing-primer landings remain unassembled. The L2-to-L4 trace follows a representative retained chain through the source-supported local joins and cleavage. The full spatial schedule remains unresolved.'),
      caveat('INFERRED — the walkthrough uses source-derived molecular classes and conditional primer/local-interface references. It does not invent a full co-culture barcode schedule, cellular transcript, historical Tn5 reaction or exact final index recipe.'),
      '<h2 id="preparation">Preparation, molecule by molecule</h2>',workflow_panel(walkthrough(g)),
      '<h2>How one local letter extension works</h2>',workflow_panel(local_ligation_trace()),
      '<h2>Known molecular parts</h2>',panel(primer_scene().rows(),caption='Whole source poly(T) primer; N20 purpose unassigned, not automatically a UMI'),
      table(('Source part','Chemical scope'),tuple((k,letter(k).ordering)for k in ('L1','L2','L3','L4'))),
      table(('Source splint','5′→3′ order'),[(name,'<code>'+seq+'</code>') for name,seq in SPLINTS.items()]),
      table(('Source primer','5′→3′ whole ordering'),[(name,'<code>'+seq+'</code>')for name,seq in [('RT primer',RT_PRIMER),('TSO',TSO),('LD forward / SmartSeq3',SMART3),('LD reverse',LD_REVERSE),('5′enrichment forward',ENRICH_FORWARD),('5′enrichment reverse',ENRICH_REVERSE)]]),
      '<p>The iSpPC linker is a non-nucleotide boundary. The source cleaved class retains the downstream letter with5′ phosphate; separated cap and incompletely processed classes are not silently erased. Letter identities are spatial barcode components.</p>',
      '<h2>Published values retained</h2><p>Methods prints132nM Tris-HCl for the2x ligation buffer. This literal value is confirmed in the original PDF; its intended concentration remains unresolved and is not silently changed to mM. The source also names MiSeqv3(150-cycle) and “150 paired-end reads”; the precise run mask remains unassigned. The model does not normalize either statement into an inferred run.</p>',
      '<details><summary>Full preparation and unresolved molecular transitions</summary>',WorkflowSection('Source physical workflow'),PlanLimitationSection('library'),'</details></main>'])

if __name__=='__main__':selftest()
