"""Holo-seq: source-local post-library carrier-DNA digestion branches."""
from dataclasses import dataclass
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct
from protocol_graph import DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SourceDiscrepancy,SourceClaim
SOURCE='Xiao et al.2018 DOI10.1186/s13059-018-1553-7; published PMC6193298 Methods181–197; Additionalfile4 step-by-step library recipes; FigS1 original carrier-template image'
OLIGO_GUIDE = ('https://manualzz.com/doc/23807359/'
               'new-england-biolabs-nebnext-multiplex-oligos-for-illumina...')

ADAPTER_REFERENCE = ('Additional file 4 names E7530 and a USER-treated NEBNext adaptor. '
                     'Conditional compatible E7335 guide v3.1 (4/16), Fig. 1 and p. 5: '
                     + OLIGO_GUIDE)
HCC_MRNA_DEPOSIT = DepositedReadLayout(
    'SRR7895276', (('Read 1', 50),),
    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR7895276&rettype=full&retmode=xml',
)


def hairpin_ligation_reference(insert, substrate):
    """Build the adapter-order view and conditional closed intermediate."""
    from adapter_ligation import AdapterLigationGeometry
    from chemdraw import Scene, Segment
    from dumbbell import Dumbbell
    from illumina import NEBNEXT_HAIRPIN_MODEL as hairpin

    stock = Scene()
    body = Segment('hairpin adaptor body', hairpin.sequence[:-hairpin.overhang_3_len], inferred=True)
    terminal = Segment('3′ dT', hairpin.overhang_3, inferred=True)
    stock.strand('adapter', [body, terminal], label='INFERRED — E7337A hairpin adaptor order', mod5='P')
    stock.overhang('adapter', terminal.name, polarity='3-prime', owner='adapter',
                   text='3′ dT with adjacent phosphorothioate linkage')
    shape = AdapterLigationGeometry.known(
        'cohesive', substrate, stock,
        statement='Conditional E7337A topology. Its terminal 3′ dT pairs with an insert dA '
                  'at either end, with 5′ phosphates and 3′ hydroxyls for sealing.')
    closed = Dumbbell(insert, hairpin.sequence, hairpin.sequence,
                      name='INFERRED — cDNA with both hairpin joints sealed',
                      adapter_overhang=hairpin.overhang_3,
                      left_stem_length=hairpin.stem_len, right_stem_length=hairpin.stem_len,
                      overhang_inferred=True)
    return stock, shape, closed


def opened_adapter_reference(retained_end=None):
    """Conditional one-end USER product for the compatible 2016 E7337A adaptor."""
    from chemdraw import Scene, Segment, complement_segments
    from illumina import NEBNEXT_HAIRPIN_MODEL as hairpin, NEBNEXT_USER_OPENED as opened

    stem = hairpin.stem_len
    overhang = hairpin.overhang_3_len
    if retained_end is None:
        insert = Segment('cDNA duplex window', 'X', placeholder=True)
        terminal = Segment('insert terminal dA', 'A', inferred=True)
    else:
        insert, terminal = retained_end.strands['top'].segs
    complementary_insert, = complement_segments((insert,))
    view = Scene()
    view.strand('left arm', (
        insert,
        terminal,
        Segment('adaptor left stem', opened.left_arm[:stem], inferred=True),
        Segment('opened Read 2 arm', opened.left_arm[stem:], inferred=True),
    ), label='INFERRED — cDNA and opened adaptor left arm', mod3=opened.left_new_end)
    view.anneal('right arm', (
        Segment('opened Read 1 arm', opened.right_arm[:-stem - overhang], inferred=True),
        Segment('adaptor right stem', hairpin.right_stem, inferred=True),
        Segment('adaptor terminal dT', hairpin.overhang_3, inferred=True),
        complementary_insert,
    ), to='left arm', pair=('adaptor right stem', 'adaptor left stem'),
                unpaired=('opened Read 1 arm',),
                label='INFERRED — opened adaptor right arm and cDNA',
                mod5=opened.right_new_end)
    view.junction('left arm', terminal.name, 'adaptor left stem', 'Sealed insert–adaptor bond')
    view.junction('right arm', 'adaptor terminal dT', complementary_insert.name, 'Sealed adaptor–insert bond')
    return view

def noti_product_reference():
    """Both products at an internal site, with neighboring DNA omitted."""
    from chemdraw import Scene, Segment, revcomp
    from restriction import RestrictionEnzyme

    # NEB NotI recognition chart gives GC/GGCCGC on the palindromic site.
    enzyme = RestrictionEnzyme('NotI', 'GCGGCCGC', 2, 6)
    left_top = enzyme.site[:enzyme.top_cut]
    left_bottom = revcomp(enzyme.site[:enzyme.bottom_cut])
    right_top = enzyme.site[enzyme.top_cut:]
    right_bottom = revcomp(enzyme.site[enzyme.bottom_cut:])
    width = len(enzyme.overhang)

    scene = Scene()
    scene.strand('left_top', [Segment('left paired bases', left_top)],
                 label='left cut fragment, top')
    scene.anneal('left_bottom',
                 [Segment('left 5′ overhang', left_bottom[:width]),
                  Segment('left paired complement', left_bottom[width:])],
                 to='left_top', pair=('left paired complement', 'left paired bases'),
                 label='left cut fragment, bottom')
    scene.strand('right_top',
                 [Segment('right 5′ overhang', right_top[:width]),
                  Segment('right paired bases', right_top[width:])],
                 label='right cut fragment, top')
    scene.anneal('right_bottom', [Segment('right paired complement', right_bottom)],
                 to='right_top', pair=('right paired complement', 'right paired bases'),
                 label='right cut fragment, bottom')
    scene.strand('uncut', [Segment('uncut material', '[uncut DNA can remain]', placeholder=True)])
    return scene


@dataclass(frozen=True)
class SelectedReferenceCut:
    """Conditional reference partition only; NotI stagger/end chemistry not reconstructed."""
    dna: str
    position: int
    origin: str
    def __post_init__(self):
        if not self.dna or set(self.dna)-set('ACGT') or type(self.position) is not int or not 0<self.position<len(self.dna):raise ValueError('explicit DNA with internal selected reference boundary required')
        if self.origin not in {'carrier_derived','endogenous','late_dna_carrier'}:raise ValueError('declared molecular origin required')
    @property
    def reference_pieces(self):return self.dna[:self.position],self.dna[self.position:]
    @property
    def inherited_outer_handles(self):return (frozenset({'left'}),frozenset({'right'}))

def graph_for_branch(branch='mrna'):
    if branch not in {'mrna','total','small'}:raise ValueError('source mRNA/total/small branches only')
    g=ProtocolGraph('Holo-seq — '+branch+' carrier-DNA removal boundary',authority=SOURCE,representation='published_instance')
    prior=g.input('library_dna',('Post-PCR small-RNA library' if branch=='small' else 'Source adapter-ligated '+branch+' cDNA')+' containing native and carrier-derived DNA; full upstream kit architecture unassembled',K.MOLECULAR,primary=True)
    scope=['library_dna']
    def user(key,x):
        enzyme=g.input(key+'_enzyme','Source USER enzyme37°C15min; exact historical substrate/cleavage geometry unassembled',K.CATALYST)
        out=g.product(key+'_product','Source USER-treated DNA mixture; cleavage/degradation products and unreacted material not physically separated yet',K.MOLECULAR)
        g.react(key,'Source USER treatment at branch-specific position',S.DIGESTION,((x,R.TEMPLATE),(enzyme,R.CATALYST)),(out,));scope.extend([key+'_enzyme',key]);return out
    def cleanup(key,x,late=False,ratio='1×'):
        inputs=[(x,R.TEMPLATE)]
        if late:
            carrier=g.input(key+'_dna_carrier','Source100ng~2kb DNA carrier; sequence/ends/recovery unreviewed',K.MOLECULAR)
            inputs.append((carrier,R.STRUCTURAL));scope.append(key+'_dna_carrier')
        beads=g.input(key+'_beads',ratio+'AMPureXP; source physical purification',K.SELECTION)
        keep=g.product(key+'_kept','Physically recovered DNA mixture; native/remaining carrier/late DNA fractions unquantified',K.MOLECULAR)
        waste=g.product(key+'_waste','Physical bead-binding/wash rejects; exact fragment recovery unassigned',K.WASTE)
        g.react(key,'Source bead cleanup; no species disappears before separation',S.CLEANUP,tuple(inputs)+((beads,R.SELECTION),),(keep,waste));g.discard(waste,'Physical purification rejects only');scope.extend([key+'_beads',key]);return keep
    if branch=='mrna':prior=user('user_before_noti',prior)
    if branch!='small':prior=cleanup('ligation_cleanup',prior,late=True)
    enzyme=g.input('noti','NotI2µl in source CutSmart50µl,37°C2h',K.CATALYST)
    cut=g.product('noti_digest','NotI-treated DNA containing cut reference pieces, uncut molecules and unassigned carrier/native recovery; no direct RNA excision',K.MOLECULAR,chemical_state={'substrate':'library DNA','cut_products':'both physical fragments retained until cleanup','specificity_scope':'native NotI-site DNA can also be affected'})
    g.react('digest_noti','Source carrier-library cleavage; do not assert perfect selective depletion',S.DIGESTION,((prior,R.TEMPLATE),(enzyme,R.CATALYST)),(cut,));scope+=['noti','digest_noti']
    prior=cleanup('digest_cleanup',cut,late=branch=='small')
    if branch=='total':prior=user('user_after_noti',prior)
    g.mark_terminal(Terminal(prior.id,Disposition.UNRESOLVED,'Source post-removal PCR'+('/USER mixture' if branch=='total' else '')+' or small-library sequencing handoff; exact historical full molecular/USER/adapter/read chemistry unassembled. Carrier depletion efficiency and residual fractions not predicted.'))
    g.declare_reviewed_scope(scope,SOURCE)
    g.add_source_item(SourceItem('unreviewed_full_library','Historical E7490/E7530/E7420/E7300 polymers, upstream reactions, USER substrate topology and final read plan','Published main Methods177–197 and Additionalfile4 cited kit procedures'))
    if branch=='small':
        g.annotate(SourceDiscrepancy('library_dna','Published small-RNA PCR counts differ',
           (SourceClaim('Main Methods193','15cycles before NotI'),SourceClaim('Additionalfile4 small-RNA PCR block','22cycles before NotI')),
           'Model begins after PCR and assigns no cycle count.',
           'Both original published locations inspected.',
           'Applicability to individual datasets/procedure revisions unresolved; no numerical repair inferred.'))
    return g

def protocol_graph():return full_mrna_graph()
def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();p=SelectedReferenceCut('ACGTGCGGCCGCTT',6,'carrier_derived')
    c('selected reference cut preserves all DNA bases',''.join(p.reference_pieces),p.dna)
    c('cut pieces retain opposite original outer handles',p.inherited_outer_handles,(frozenset({'left'}),frozenset({'right'})))
    q=SelectedReferenceCut(p.dna,p.position,'endogenous');c('origin label does not protect a susceptible endogenous fragment',p.reference_pieces,q.reference_pieces)
    c('mRNA USER precedes carrier digest',tuple(graph_for_branch('mrna').steps)[:3],('user_before_noti','ligation_cleanup','digest_noti'))
    c('total-RNA USER follows actual carrier-removal cleanup',tuple(graph_for_branch('total').steps)[-2:],('digest_cleanup','user_after_noti'))
    c('small branch lateDNA carrier is a declared material','digest_cleanup_dna_carrier' in graph_for_branch('small').materials,True)
    original=Source(sources_root()/'holo-seq__10.1186+s13059-018-1553-7'/'s13059-018-1553-7_supp_13059_2018_1553_MOESM4_ESM.docx.txt','Additionalfile4')
    if have(c,original,label='source latecarrier and smallbranch checks'):
        text=''.join(original.path.read_text().split())
        c('source lateDNA carrier retained in recipe','Add100ng~2KbDNAcarrier' in text,True)
        c('source detailed smallRNA count kept distinct','22cyclesof' in text,True)
    article=Source(sources_root()/'holo-seq__10.1186+s13059-018-1553-7'/'s13059-018-1553-7_PMC6193298.xml.txt','Published Methods, captured-sequencing primers')
    if have(c,article,label='published indexed P7 primer form'):
        from illumina import nebnext_i7_primer
        c('Study-printed P7 index primer (captured-sequencing variant) has the drawn index-primer form',
          nebnext_i7_primer('NNNNNN') in article.path.read_text(), True)
    full=protocol_graph()
    c('Graph passes publication after the 2026-12-20 vendor-chemistry review', full.publication_problems(), [])
    from illumina import P5, P7_RC
    top = ''.join(seg.top for seg in full.materials['library_handoff_product'].state)
    c('Final library runs from P5 to the P7 complement', (top.startswith(P5[:-4]), top.endswith(P7_RC)), (True, True))
    c('NotI library is cleaned before selected PCR input',full._consumers['digest_noti_product'],['digest_cleanup'])
    pcr=full.steps['index_pcr']
    c('Index PCR consumes the recovered carrier-removal aliquot',
      pcr.inputs[0].material,'pcr_template_selected')
    retained = full.materials['pcr_template_selected'].state
    c('PCR template keeps the retained insert and both opened adaptor arms',
      (pcr.geometry.template.segments[1].name == retained.strands['left arm'].segs[0].name,
       pcr.geometry.template.segments[-1].top == ''.join(x.top for x in retained.strands['left arm'].segs[2:])),
      (True, True))
    c('Source end-template stock remainder is not consumed',full._consumers['end_template_remainder'],[])
    c('Selected loading stock is finished DNA library',full.materials['library_handoff_product'].kind,K.LIBRARY)
    c.report()


# Publication wiring deferred until the original required source/model scope is assembled.

def full_mrna_graph():
    from protocol_graph import DetailView, SequencingPlan
    from pcr import PCRStrandContact, StrandPCRGeometry
    from illumina import NEBNEXT_UNIVERSAL_PRIMER
    from chemdraw import MolecularState, Construct, Scene, Segment, complement_segments
    from endprep import EndPreparedDuplex, dA_tailed_scene
    g=ProtocolGraph('Holo-seq — single-cell mRNA / NotI preparation',authority=SOURCE,representation='published_instance')
    def inp(k,label,kind=K.MOLECULAR,primary=False):return g.input(k,label,kind,primary=primary)
    def regions(label, *names):
        scene=Scene()
        for index,name in enumerate(names):
            scene.strand(str(index),[Segment(name,'['+name+']',placeholder=True)],label=label)
        return scene
    def op(k,label,x,extras=(),kind=S.MAGIC,outkind=K.MOLECULAR,geometry=None,state=None):
        out=g.product(k+'_product',label+'; occupied molecules, efficiency and residual populations unassembled',outkind,state=state)
        g.react(k,label,kind,((x,R.TEMPLATE),)+tuple(extras),(out,),geometry=geometry,reason='Source Additional4 selected mRNA recipe; explicit local stage, no borrowed historical kit polymer architecture.' if kind is S.MAGIC else '')
        return out
    def aliquot(k,x,label):
        take=g.product(k+'_selected',label,x.kind,state=x.state);rest=g.product(k+'_remainder','Untransferred source stock; amount/fate unassigned unless stated',x.kind,state=x.state)
        g.react(k,label,S.SPLIT,((x,R.TEMPLATE),),(take,rest),changes_molecule=False)
        g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Untransferred source stock, not silently consumed.'));return take
    def clean(k,x,ratio,extra=(),*,state=None):
        b=inp(k+'_beads',ratio+' AMPure XP and source wash/elution supply',K.SELECTION)
        out=g.product(k+'_kept','Recovered DNA after '+ratio+' cleanup; composition/size recovery unassigned',K.MOLECULAR,state=x.state if state is None else state)
        waste=g.product(k+'_removed','Physically removed bead/wash fractions',K.WASTE)
        g.react(k,'Source '+ratio+' DNA purification',S.CLEANUP,((x,R.TEMPLATE),(b,R.SELECTION))+tuple(extra),(out,waste));g.discard(waste,'Physical purification rejects.');return out
    cell=inp('single_cell','Source single-cell input; endogenous RNA populations not instantiated',K.BIOLOGICAL,True)
    carrier=inp('carrier_rna','100ng source carrier RNA mixture; IVT-derived polyA/non-polyA carrier stock, full sequence topology not adopted',K.MOLECULAR)
    lysis=inp('lysis_supplies','Source0.1%BSA/PBS or listed Triton/RNase-inhibitor lysis formulation; BSA remains physical component, no free additional dose',K.CONDITION)
    lysate=op('lysis','95°C5min then ice, source single-cell/carrier lysis',cell,((carrier,R.STRUCTURAL),(lysis,R.CONDITION)),S.EXTRACTION,
              state=regions('source lysate','released cellular RNA','carrier RNA'))
    capture_source = 'Published Additional file 4, mRNA isolation, and Methods: whole-transcriptome libraries'
    capture_oligo = Segment('Bead oligo(dT)25', 'T' * 25)
    capture_stock = Scene()
    capture_stock.strand('bead oligo', [capture_oligo], label='NEBNext oligo(dT)25 bead')
    beads = g.input('oligodt_beads', 'NEBNext E7490 oligo(dT)25 beads in RNA Binding Buffer',
                    K.SELECTION, state=capture_stock, source=capture_source)
    capture = Scene()
    tail = Segment('Representative 25-base poly(A) window', 'A' * 25, inferred=True)
    capture.strand('selected RNA',
                   [Segment('RNA and earlier tail residues', '[RNA]', placeholder=True), tail],
                   label='INFERRED — representative cellular or carrier RNA tail contact')
    capture.anneal('bead oligo', [capture_oligo], to='selected RNA',
                   pair=(capture_oligo.name, tail.name), label='Bead-associated oligo(dT)25')
    capture.note('selected RNA', 'Shown register represents a tail with at least 25 available bases.')
    poly = g.product('polya_selected', 'Bead-selected cellular and poly(A) carrier RNA', K.MOLECULAR,
                     state=capture, inferred=True, source=capture_source)
    sup = g.product('polya_supernatant', 'Nonretained RNA/carrier supernatant', K.MOLECULAR)
    binding_water = g.input('polya_binding_water', 'Water added to the single-cell binding mixture',
                            K.CONDITION, source=capture_source)
    g.react('polya_capture', 'INFERRED contact — bind poly(A) RNA to oligo(dT)25 beads',
            S.BINDING, ((lysate, R.TEMPLATE), (beads, R.SELECTION), (binding_water, R.CONDITION)),
            (poly, sup),
            source=capture_source)
    g.declare_reviewed_scope((binding_water.id,), capture_source)
    g.mark_terminal(Terminal(sup.id, Disposition.UNRESOLVED,
                             'Outside the selected mRNA route; dual small-RNA preparation is separate.'))
    priming=inp('fragment_mix','Actual8ul First-Strand Buffer/random-primer mix; source recipe4ul5xbuffer+1ul random primers+5ulwater preparation, selected8ul only',K.MOLECULAR)
    random= g.product('random_primers','Random-primer component of same8ul supply; whole species unassembled',K.OLIGO)
    buffer= g.product('fragment_buffer','Buffer/water component of same8ul supply',K.CONDITION)
    g.react('fragment_components','Expose actual selected fragment/primer supply',S.GENERIC,((priming,R.TEMPLATE),),(random,buffer),changes_molecule=False,reason='Two component views of one selected physical stock; no duplicate doses.')
    elution_mix = g.product('rna_elution_mix', 'Bead-bound mRNA with the elution and random-primer premix',
                           K.MOLECULAR, state=poly.state, inferred=poly.inferred)
    g.react('add_rna_elution_mix', 'Add the elution and random-primer premix to bead-bound mRNA',
            S.GENERIC, ((poly, R.TEMPLATE), (random, R.STRUCTURAL), (buffer, R.CONDITION)),
            (elution_mix,), changes_molecule=False)
    heat = inp('fragmentation_hold', '94 °C for 15 minutes, then hold at 4 °C', K.CONDITION)
    frag=op('fragment','Heat the elution mixture to release and fragment selected mRNA', elution_mix,
            ((heat, R.CONDITION),),S.FRAGMENTATION,
            state=regions('after source 94 °C fragmentation','selected mRNA fragments','poly(A) carrier RNA fragments','random primer pool'))
    primed_view = deepcopy(frag.state)
    primed_view.note('0', 'Selected RNA can carry annealed primers. Exact register and carrier occupancy remain unassigned.')
    primed=op('random_prime','Anneal the co-present random primers for first-strand synthesis',
              frag,((random,R.STRUCTURAL),),S.HYBRIDIZATION,
              state=primed_view)

    recovery_source = ('Published Additional file 4, Fragmentation and Priming / First Strand '
                       'cDNA Synthesis; corroborating NEB E7530 v10.1 §§1.2.37–1.2.39')
    magnet = g.input('rna_recovery_magnet', 'Magnetic separation of the oligo(dT) beads',
                     K.SELECTION, source=recovery_source)
    first = g.product('first_template_selected',
                      '7.5 µL recovered fragmented and primed RNA for first-strand synthesis',
                      K.MOLECULAR, state=primed.state)
    rest = g.product('first_template_remainder',
                     'Oligo(dT) beads and untransferred material from the elution',
                     K.MOLECULAR)
    g.react('first_template', 'Recover the RNA supernatant from the oligo(dT) beads',
            S.SELECTION, ((primed, R.TEMPLATE), (magnet, R.SELECTION)), (first, rest),
            source=recovery_source)
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                             'Beads and untransferred material remain outside the selected RT input.'))
    g.declare_reviewed_scope(('rna_recovery_magnet',), recovery_source)
    rt=inp('protoscript','0.5ul ProtoScript II RT',K.CATALYST)
    rri=inp('rri','0.25ul murine RNase inhibitor',K.MOLECULAR)
    rtwater=inp('rt_water','1.75ul water; source10ul first-strand reaction',K.CONDITION)
    # dNTP availability in historical buffer is not assigned to a new physical stock.
    cdna=op('first_strand','First-strand synthesis at 25 °C for 10 minutes and 42 °C for 60 minutes',first,((first,R.STRUCTURAL),(rt,R.CATALYST),(rri,R.STRUCTURAL),(rtwater,R.CONDITION)),S.REVERSE_TRANSCRIPTION,
            state=regions('first-strand cDNA synthesis','RNA with first-strand cDNA','remaining carrier-derived material'))
    rt_source = 'Published Additional file 4, mRNA library construction, First Strand cDNA Synthesis'
    stop_heat = g.input('first_strand_heat', '70 °C for 15 minutes, then hold at 4 °C',
                        K.CONDITION, source=rt_source)
    stopped = g.product('first_strand_stopped', 'First-strand reaction after heat treatment',
                        K.MOLECULAR, state=cdna.state)
    g.react('first_strand_heat_stop', 'Heat the first-strand reaction before adding the second-strand mix',
            S.THERMAL_TREATMENT, ((cdna,R.TEMPLATE),(stop_heat,R.CONDITION)), (stopped,),
            source=rt_source)
    g.declare_reviewed_scope((stop_heat.id,'first_strand_heat_stop'),rt_source)
    second=inp('second_mix','Actual2ul Second-Strand Synthesis Enzyme Mix; polymerase/nuclease species and packaging unassembled',K.CATALYST)
    secondbuf = inp('second_buffer', '4 µL 10× Second-Strand Synthesis Reaction Buffer', K.CONDITION)
    second_water = inp('second_strand_water', '24 µL nuclease-free water', K.CONDITION)
    duplexes = Scene()
    for population in ('Cellular', 'Carrier-derived'):
        segment = Segment(population + ' cDNA interval', 'X' * 24, placeholder=True)
        duplexes.strand(population + ' strand', [segment])
        duplexes.anneal(population + ' complement', complement_segments([segment]),
                        to=population + ' strand', pair=(segment.name + "'", segment.name))
    ds=op('second_strand','Synthesize the second cDNA strand at 16 °C for 60 minutes',stopped,((second, R.CATALYST), (secondbuf, R.CONDITION), (second_water, R.CONDITION)),
          S.EXTENSION,state=duplexes)
    g.declare_reviewed_scope((second_water.id,), 'Published Additional file 4, second-strand synthesis')
    ds=clean('ds_cleanup',ds,'1.8x')
    ds=aliquot('end_template',ds,'27.75ul purified ds-cDNA selected for source end preparation')
    end=inp('end_mix','1.5ul NEBNext End Prep Enzyme Mix',K.CATALYST)
    eb=inp('end_buffer','3.25ul10x End Repair Reaction Buffer',K.CONDITION)
    insert = Construct([Segment('unknown duplex cDNA interval', 'X', placeholder=True)])
    end_view = dA_tailed_scene(
        EndPreparedDuplex(insert, overhang_inferred=True),
        label='INFERRED — selected end-prepared cDNA duplex')
    end_program=inp('end_prep_program','20 °C then 65 °C end-preparation incubation',K.CONDITION)
    ds=op('end_prep','INFERRED — end-repair and dA-tail the cDNA duplex',ds,
          ((end,R.CATALYST),(eb,R.CONDITION),(end_program,R.CONDITION)),S.END_REPAIR,state=end_view)
    adaptor_view, geom, sealed = hairpin_ligation_reference(insert, end_view)
    ad = g.input('adapter', 'Actual diluted NEBNext adaptor; E7337A reference shown',
                 K.ADAPTER, state=adaptor_view, source=ADAPTER_REFERENCE, inferred=True)
    lig = inp('ligase_mix', 'Blunt/TA Ligase Master Mix; composition unresolved', K.CATALYST)
    lw = inp('ligation_water', 'Water in source ligation reaction', K.CONDITION)
    closed = g.product('adapter_ligation_product', 'Selected reference hairpin-ligated cDNA and '
                       'other ligation material', K.MOLECULAR, state=sealed,
                       source=ADAPTER_REFERENCE, inferred=True)
    g.react('adapter_ligation', 'INFERRED — seal both cDNA ends to hairpin adaptors',
            S.LIGATION, ((ds, R.TEMPLATE), (ad, R.STRUCTURAL), (lig, R.CATALYST),
                         (lw, R.CONDITION)), (closed,), geometry=geom, source=ADAPTER_REFERENCE)
    ds = closed
    user_source = 'Published Additional file 4, mRNA library construction, ligation and USER treatment'
    user = g.input('user', '1.5 µL USER enzyme from the mRNA preparation', K.CATALYST,
                   source=user_source)
    ds=op('user_before_noti','INFERRED — USER at 37 °C for 15 min; opened adaptor shown for the E7337A reference',
          ds,((user,R.CATALYST),),S.DIGESTION,state=opened_adapter_reference(end_view))
    g.annotate(DetailView(
        'user_before_noti', 'INFERRED — opened adaptor and study-specific USER addition',
        'The study supplement adds 1.5 µL USER to the ligation mixture. The later E7530 '
        'v10.1 guide, §3.5.4, specifies 3 µL USER for kit adaptors. The displayed opened '
        'adaptor is a conditional topology reference; the later guide amount is not used.',
        ds.state))
    late=inp('late_dna_carrier','Actual100ng approximately2kb DNA carrier introduced at ligation cleanup; full sequence/end distribution unassembled')
    retained_ends = ds.state
    carrier_view = regions('Separate DNA carrier added at cleanup',
                           'late DNA carrier; NotI-site and adapter status unassigned')
    pre_digest = MolecularState(
        'USER-opened cDNA reference and possible retained late DNA carrier',
        tuple(retained_ends.rows()) + tuple(carrier_view.rows()),
    )
    ds=clean('ligation_cleanup',ds,'1x',((late,R.STRUCTURAL),), state=pre_digest)
    ds=aliquot('digest_template',ds,'43ul adaptor-ligated DNA selected for50ul NotI reaction')
    noti=inp('noti','Actual2ul NotI enzyme',K.CATALYST);cutbuf=inp('cutsmart','Actual5ul10xCutSmart Buffer',K.CONDITION)
    digest_mixture = MolecularState(
        'Representative DNA without a susceptible site and both products at a cut site',
        ds.state.rows + tuple(noti_product_reference().rows()),
    )
    ds=op('digest_noti','NotI37°C2h: local products at one susceptible site; uncut DNA and both fragments remain until cleanup',ds,((noti,R.CATALYST),(cutbuf,R.CONDITION)),S.DIGESTION,
          state=digest_mixture)
    recovered_digest = deepcopy(retained_ends)
    recovered_digest.strand('possible carrier', (
        Segment('Residual carrier DNA or cut pieces', '[sequence and size unassigned]', placeholder=True),
    ), label='Possible carrier material after cleanup; partition unresolved')
    ds=clean('digest_cleanup',ds,'1x', state=recovered_digest)
    g.annotate(DetailView(
        'digest_cleanup', 'INFERRED — retained cDNA with a USER-opened adaptor',
        'The representative cDNA has no susceptible NotI site in the molecule, so its '
        'opened adaptor can survive carrier removal. The separate digestion view '
        'shows the local outcome at a susceptible site. Other recovered forms remain open.',
        state=retained_ends))
    ds=aliquot('pcr_template',ds,'10ul recovered DNA selected for25ul source PCR')
    retained_pcr_reference = ds.state
    master=inp('q5_master','One actual12.5ul2x NEBNext Q5 Hot Start HiFi PCR Master Mix')
    enz=g.product('q5_enzyme','Polymerase component of same12.5ul stock',K.CATALYST);nt=g.product('q5_nt','Nucleotide component of same12.5ul stock',K.MOLECULAR);buf=g.product('q5_buffer','Buffer component of same12.5ul stock',K.CONDITION)
    g.react('q5_components','Inventory views of one actual PCR Master Mix',S.GENERIC,((master,R.TEMPLATE),),(enz,nt,buf),changes_molecule=False,reason='One physical source stock, not independent enzyme/nucleotide additions.')
    from chemdraw import feature
    from illumina import P5, P7_RC, TRUSEQ_READ1, TRUSEQ_READ2, nebnext_i7_primer, NEBNEXT_USER_OPENED as opened
    from chemdraw import revcomp
    from pcr import PCRGeometry, PCRPrimer
    insert_seg, insert_da = end_view.strands['top'].segs
    read1_arm = Segment('Opened Read 1 adaptor arm', opened.right_arm, 'r1', inferred=True)
    read2_arm = Segment('Opened Read 2 adaptor arm', opened.left_arm, 'r2', inferred=True)
    pcr_template = Construct([read1_arm, insert_seg, insert_da, read2_arm],
                             name='INFERRED — cDNA strand with both opened NEBNext adaptor arms')
    universal_primer = PCRPrimer('NEBNext Universal PCR Primer', NEBNEXT_UNIVERSAL_PRIMER,
                                 len(TRUSEQ_READ1), inferred=True)
    index_primer = PCRPrimer('NEBNext Index (i7) Primer, six-base index',
                             nebnext_i7_primer('N' * 6), len(TRUSEQ_READ2) - 2, inferred=True)
    fw = g.input('pcr_i7', 'INFERRED — NEBNext Index/i7 primer (E7335 single-index reference)',
                 K.OLIGO, inferred=True, source=OLIGO_GUIDE,
                 state=Construct([Segment('P7 tail', nebnext_i7_primer('')[:24], 'p7', inferred=True),
                                  Segment('six-base index', 'N' * 6, 'i7', placeholder=True, inferred=True),
                                  Segment('Read 2 primer body', TRUSEQ_READ2, 'r2', inferred=True)],
                                 name='NEBNext Index primer'))
    universal = Construct([Segment('NEB E6861A Universal PCR Primer', NEBNEXT_UNIVERSAL_PRIMER,
                                   inferred=True, note='Source phosphorothioate before the terminal T')])
    rv = g.input('pcr_i5', 'INFERRED — NEBNext Universal PCR Primer/i5 primer (E6861A reference)',
                 K.OLIGO, state=universal, inferred=True, source=OLIGO_GUIDE)
    index = Segment('Six-base sample index', 'N' * 6, 'i7', placeholder=True, inferred=True,
                    feature=feature('holo_i7', 'sample_index', 'unknown',
                                    note='NEBNext index member for each cell library unassigned'))
    final = Construct([
        Segment('P5 end', P5[:-4], 'p5', inferred=True),
        Segment('Read 1 site', TRUSEQ_READ1, 'r1', inferred=True),
        insert_seg, insert_da,
        Segment('Read 2 site', revcomp(TRUSEQ_READ2)[1:], 'r2', inferred=True),
        index,
        Segment('P7 end', P7_RC, 'p7', inferred=True),
    ], name='INFERRED — NEBNext single-index mRNA library')
    residual = g.product('index_pcr_residual', 'Original templates, carrier pieces and unused PCR components',
                         K.MOLECULAR, state=retained_pcr_reference)
    pcr_source = 'Published Additional file 4, mRNA library construction, PCR Enrichment'
    program = g.input('index_pcr_program', '98 °C for 30 s; 16 cycles of 98 °C for 10 s and 65 °C for 75 s; '
                      '65 °C for 5 min',
                      K.CONDITION, source=pcr_source)
    amplified = g.product('index_pcr_product', 'INFERRED — indexed NEBNext mRNA library copies',
                          K.MOLECULAR, state=final, inferred=True, source=OLIGO_GUIDE)
    g.react('index_pcr', 'INFERRED — add P5, P7 and the sample index by PCR',
            S.PCR, ((ds,R.TEMPLATE),(fw,R.STRUCTURAL),(rv,R.STRUCTURAL),(enz,R.CATALYST),(nt,R.NUCLEOTIDES),
                    (buf,R.CONDITION),(program,R.CONDITION)), (amplified, residual),
            geometry=PCRGeometry.exact(pcr_template, universal_primer, index_primer, statement=(
                'INFERRED — Additional file 4 adds the Index/i7 and Universal/i5 primers of the NEBNext '
                'kit. The Universal primer anneals to the opened Read 1 arm and the index primer to the '
                'Read 2 arm, adding P5, P7 and a sample index. The E7335 single-index set is drawn; '
                'a dual-index set would add an i5 index next to P5.')),
            source=pcr_source)
    g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                             'Copying does not remove original templates or carrier pieces; the final cleanup partition is unassigned.'))
    ds = amplified
    g.declare_reviewed_scope((program.id,), pcr_source)
    finishing_source = 'Published Additional file 4, mRNA library construction, PCR Enrichment'
    hold = g.input('pcr_hold_temperature', 'Cooled hold at 4 °C after PCR',
                 K.CONDITION, source=finishing_source)
    held = g.product('held_indexed_pcr_library', 'Indexed PCR mixture after the reported cooled hold',
                     K.MOLECULAR, state=ds.state)
    g.react('hold_indexed_pcr_library', 'Keep the indexed PCR product in the terminal cooled hold',
            S.THERMAL_TREATMENT, ((ds, R.TEMPLATE), (hold, R.CONDITION)), (held,),
            changes_molecule=False, source=finishing_source)
    g.declare_reviewed_scope((hold.id, 'hold_indexed_pcr_library'), finishing_source)
    final_beads = g.input('final_cleanup_beads', '0.9× AMPure XP for indexed PCR cleanup',
                          K.SELECTION, source=finishing_source)
    lib = g.product('library_handoff_product', 'Indexed ds-cDNA recovered from final AMPure cleanup',
                    K.LIBRARY, state=final, inferred=True)
    excluded = g.product('final_cleanup_removed', 'Excluded AMPure cleanup fractions', K.WASTE)
    g.react('final_cleanup', 'Recover the indexed mRNA library using 0.9× AMPure XP',
            S.CLEANUP, ((held, R.TEMPLATE), (final_beads, R.SELECTION)), (lib, excluded),
            changes_molecule=False, source=finishing_source)
    g.discard(excluded, 'Separated cleanup fractions. Removal and carryover of original cDNA '
               'or free PCR constituents are not quantified by the source.')
    run_source = 'Author-deposited PRJNA492821, native HCC_dual_mRNA_1–32 run metadata'
    instrument = inp('mrna_hiseq_2500', 'Illumina HiSeq 2500 for the selected HCC mRNA runs',
                     K.CONDITION)
    loaded = g.product('mrna_library_loaded', 'Recovered mRNA library in acquisition',
                      K.LIBRARY, state=lib.state)
    g.react('mrna_submit', 'Submit the recovered mRNA library to the reported HiSeq 2500 context',
            S.GENERIC, ((lib,R.TEMPLATE),(instrument,R.CONDITION)), (loaded,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id,'mrna_submit',loaded.id),run_source)
    import seqprimers as sp
    g.sequence(loaded, SequencingPlan(
        loaded.state, (sp.TRUSEQ['R1'], sp.TRUSEQ['I1']),
        acquired_roles=('Read 1',), unassigned_roles=('Index 1 (i7)',),
        deposited_reads=(HCC_MRNA_DEPOSIT,),
        read_uses={'Read 1': 'include'},
        limitation='NCBI PRJNA492821 HCC_dual_mRNA_1–32 describe single-end HiSeq 2500 deposits '
                   'averaging 50 bases per spot. The exact HCC_dual_mRNA_1 record SRR7895276 '
                   'stores one fixed 50-base read per spot. The article’s 50-base raw-read processing statement '
                   'applies to the small-RNA branch. The instrument cycles, index acquisition and '
                   'loading allocations are not reported. Additional file 2 '
                   'Table S3 identifies the HCC_dual_mRNA cohort and reports mapped-read categories, '
                   'without assigning instrument cycles or a primer stock.',
    ))
    g.declare_reviewed_scope(('single_cell','carrier_rna','lysis_supplies','lysis','oligodt_beads','polya_capture','fragment_mix','fragment_components','add_rna_elution_mix','fragmentation_hold','fragment','random_prime','first_template','protoscript','rri','rt_water','first_strand','second_mix','second_buffer','second_strand','ds_cleanup_beads','ds_cleanup','end_template','end_mix','end_buffer','end_prep_program','end_prep','adapter','ligase_mix','ligation_water','adapter_ligation','user','user_before_noti','late_dna_carrier','ligation_cleanup_beads','ligation_cleanup','digest_template','noti','cutsmart','digest_noti','digest_cleanup_beads','digest_cleanup','pcr_template','q5_master','q5_components','pcr_i7','pcr_i5','index_pcr','final_cleanup_beads','final_cleanup','library_handoff_product'),SOURCE)
    g.add_source_item(SourceItem(
        'native_holo_mrna_kit', 'Historical mRNA E7490/E7530 preparation and ordered stocks',
        'Main Methods and Additional file 4 define the selected mRNA route and NotI cleanup. '
        'The May 2020 E7530 v10.1 guide records changes to adapter dilution, primer '
        'concentration and eligible multiplex families across prior revisions. The historical '
        'procedure revision and exact study stock remain unassigned.'))
    g.add_source_item(SourceItem(
        'native_holo_pcr_occupancy', 'Native PCR footprints after NotI carrier removal',
        'The published supplement identifies the two primer roles and the 16-cycle '
        'PCR. The compatible E7335 footprint does not identify native occupancy on '
        'the selected recovered DNA or full molecule topology.'))
    g.add_source_item(SourceItem(
        'native_holo_acquisition', 'Study-specific mRNA acquisition and index contacts',
        'Deposited single-end mRNA lengths identify archive output, while actual '
        'native cycles, sequencing primer, loading allocation and index remain open.'))
    rule = ('Reviewed 2026-12-20 against Additional file 4 (mRNA library construction: 20-fold diluted '
            'NEBNext Adaptor, USER, Index Primer/i7 Primer and Universal PCR Primer/i5 Primer) and the '
            'NEB E7530 v10.1 guide on disk. Under the 2026-12-20 user rule, standard NEBNext adaptor and '
            'index-primer chemistry is drawn as inferred with the kit named; no exact historical revision '
            'is required. ')
    from protocol_graph import SourceCoverage
    g.cover_source_item(SourceCoverage('native_holo_mrna_kit', 'modelled', 'adapter_ligation', rule +
        'The study adaptor dilution and USER volume are kept from Additional file 4.'))
    g.cover_source_item(SourceCoverage('native_holo_pcr_occupancy', 'modelled', 'index_pcr', rule +
        'The Universal and index primers occupy the opened Read 1 and Read 2 arms of cDNA that '
        'survived NotI; the E7335 single-index member is drawn and the study index member stays unassigned.'))
    g.cover_source_item(SourceCoverage('native_holo_acquisition', 'modelled', 'mrna_library_loaded', rule +
        'Read 1 uses the standard TruSeq Read 1 site carried by the NEBNext adaptor; the deposited '
        'SRR7895276 reads are single-end 50 bases. Index-read acquisition and instrument cycles are '
        'declared unassigned.'))
    return g

PAGE_FILE = 'holo-seq.html'


def render_page():
    from protocol_graph import AnnotationSlot
    from page import head,info
    from chemdraw import MolecularState, Scene, Workflow, panel, protocol_graph_panels, workflow_panel
    from protocol_views import SequencingReadout, assemble_page, render_annotations

    graph = protocol_graph()
    plan = graph.sequencing['mrna_library_loaded']
    start = graph.materials['end_prep_product']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, caption in (
        ('adapter_ligation_product', 'INFERRED — attach NEBNext hairpin adaptors to the cDNA',
         'The 3′ dT of each hairpin pairs with a cDNA 3′ dA, closing both ends.'),
        ('user_before_noti_product', 'INFERRED — open the attached adaptors with USER',
         'USER removes the dU in each loop, leaving Read 1 and Read 2 arms at the cDNA ends.'),
        ('digest_cleanup_kept', 'Digest carrier DNA at NotI sites and recover the retained cDNA',
         'NotI cuts carrier-derived DNA. A cDNA without a NotI site keeps both adaptor arms.'),
        ('library_handoff_product', 'INFERRED — add P5, P7 and a sample index by PCR',
         'The Universal and index primers anneal to the Read 1 and Read 2 arms.'),
    ):
        output = graph.materials[endpoint]
        state = output.state
        view = state if not isinstance(state, Construct) else Scene.duplex(list(state), label=state.name)
        retained.react(title, view.rows(), name=output.label, note=caption)
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    return assemble_page(graph, (head('Holo-seq'), f'<div class="wrap"{complete}><h1>Holo-seq</h1>',
      '<p class="research-notes"><a href="01_holo_seq.html">Research notes</a> · '
      '<a href="https://doi.org/10.1186/s13059-018-1553-7">Xiao et al., Genome Biology 2018</a></p>',
      '<p>The selected human HCC library measures single-cell mRNA abundance after carrier RNA is '
      'added for handling and carrier-derived DNA is removed with NotI before amplification. '
      '<a href="#sequencing-readout">Sequencing readout</a>.</p>',
      info('INFERRED: the supplement names the NEBNext adaptor, USER and the Index/i7 and Universal/i5 '
           'primers but prints no sequences. Standard NEBNext sequences are drawn; the E7335 single-index '
           'set is shown and the study index members are not reported.'),
      '<h2>From the end-prepared cDNA to the sequencing library</h2>',
      workflow_panel(retained),
      '<details><summary>Full mRNA preparation and NotI products</summary>',
      protocol_graph_panels(graph, private_preview=not graph.publishable, annotations=False),
      '</details>',
      '<details><summary>Separate small-RNA context</summary>',
      render_annotations(graph_for_branch('small'), AnnotationSlot.INTRO),
      '</details>',
      AnnotationSlot.AFTER_WORKFLOW,
      SequencingReadout(
          'mrna_library_loaded',
          caption='INFERRED — NEBNext single-index mRNA library',
          note='Read 1 reads the cDNA insert from the Read 1 arm. SRR7895276 stores one fixed 50-base '
               'read per spot on HiSeq 2500; index-read cycles are not reported.'),
      '</div>'), collapse_detail_views=True)

if __name__=='__main__':selftest()
