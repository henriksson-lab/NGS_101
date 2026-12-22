"""Source-owned private partial five/six-letter natural epigenetic sequencing.

One protocol, two explicit preparation branches. No MASD constructor inheritance.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from page import head, info
from illumina import P5, P7, P7_RC, TRUSEQ_READ1, TRUSEQ_READ2, NEBNEXT_ARM_READ2
import seqprimers as sp
from protocol_graph import (DepositedReadLayout, Disposition, InputRole as R, MaterialKind as K,
                            ProtocolGraph, SequencingPlan, SourceCoverage, SourceItem, StepKind as S, Terminal)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
from endprep import EndPreparedDuplex, dA_tailed_scene

TITLE='Five- and six-letter epigenetic sequencing'
AUTHORITY='Published PMC10567558 main121/123/177–195/203; published SI Figure7 original p8/control and Tables1–3 identities; two originals. Selected80ng genomicDNA route; cfDNA/comparator preparations separate.'
ADAPTER1='ATGACGATGCGTTCGAGCATCGUCAUT'
Y_TOP=TRUSEQ_READ1
Y_BOTTOM=NEBNEXT_ARM_READ2+'A'
UDI_GUIDE='https://abclonal-us.oss-us-east-1.aliyuncs.com/abclonal/Datasheet/NGS/RK21624.pdf'
UDI_FAMILIES = {'i5': (P5, TRUSEQ_READ1), 'i7': (P7, TRUSEQ_READ2)}


def udi_primer_segments(index, *, inferred=False):
    platform_arm, foot = UDI_FAMILIES[index]
    return [
        Segment(index+' platform arm', platform_arm, inferred=inferred),
        Segment(index+' ordered window', 'N'*8, placeholder=True, inferred=inferred,
                feature=feature('five_six_letter.'+index, 'sample_index', 'unknown')),
        Segment(index+' priming foot', foot, inferred=inferred),
    ]


def udi_primer_scene(index):
    scene = Scene()
    scene.strand(index, udi_primer_segments(index))
    return scene


def indexing_geometry():
    """Conditional Y-armed PCR precursor with an unresolved converted interior."""
    precursor = Construct([
        Segment('i5-side Y strand', Y_TOP, inferred=True),
        Segment('converted original, hairpin and copy', '[interior unassembled]', placeholder=True, inferred=True),
        Segment('i7-side Y strand', Y_BOTTOM, inferred=True),
    ], 'INFERRED converted library end classes')
    forward = PCRPrimer('RK21624 i5 primer family',
                        ''.join(part.top for part in udi_primer_segments('i5')),
                        anneal_nt=len(Y_TOP))
    return PCRGeometry.regional(
        precursor, forward, reverse_pool='RK21624 i7 primer family',
        reverse_region='i7-side Y strand',
        statement='INFERRED terminal geometry. The i5 foot matches the entire printed Y top. '
                  'The printed Y bottom corresponds to an internal tract of the i7 foot. '
                  'The junction and complete i7 footprint remain unassembled.',
    )


# Inferred post-USER geometry (reviewed 2026-12-21 against Methods line 193 and Fig. 1d).
# USER (UDG + Endo VIII) excises both dU of the Adapter 1 3' arm.  The original strand keeps
# the hairpin 5' arm, loop and GCATCG at its 3' end (3' phosphate removed by T4 PNK) and the
# 3'-terminal adapter T, with its new 5' phosphate, at its 5' end.  The 3' end folds back on
# CGATGC and Klenow exo- copies the strand; its non-templated 3' A receives the Y adapter T.
HAIRPIN_KEPT = ADAPTER1[:22]                     # 5' arm, loop and the 3'-arm bases before the first dU
REMNANT_T = ADAPTER1[26:]                        # adapter 3' T left on the opposite strand's 5' end
COPIED_ARM = revcomp(ADAPTER1[:4])               # Klenow copy of the 5'-arm bases past the fold
INDEX5 = feature('five_six_letter.i5', 'sample_index', 'unknown')
INDEX7 = feature('five_six_letter.i7', 'sample_index', 'unknown')


def deaminated(seq):
    """Unprotected (unmethylated) cytosines read as T after A3A and PCR."""
    return seq.replace('C', 'T')


def hairpin_construct_segments(*, converted=False):
    """One covalent strand: original, kept hairpin, and the new copy, 5'->3'."""
    copy_arm = deaminated(COPIED_ARM) if converted else COPIED_ARM
    return (
        [Segment('Adapter T left by USER', REMNANT_T, inferred=True),
         Segment('Original genomic strand', 'X' * 12, placeholder=True),
         Segment('Original dA tail', 'A'),
         Segment('Hairpin 5′ arm (5mC)', HAIRPIN_KEPT[:10]),
         Segment('Hairpin loop (5mC)', HAIRPIN_KEPT[10:16])],
        [Segment('Hairpin 3′ arm bases kept after USER', HAIRPIN_KEPT[16:]),
         Segment('Copied 5′-arm bases' + (' after deamination' if converted else ''), copy_arm,
                 inferred=True),
         Segment('Copy of the dA tail', 'T', inferred=True),
         Segment('Copy genomic strand' + (' after deamination' if converted else ''),
                 'x' * 12, placeholder=True),
         Segment('Copy of the adapter T', 'A', inferred=True),
         Segment('Klenow exo- non-templated 3′ A', 'A', inferred=True)],
    )


def folded_hairpin_scene():
    original, copy = hairpin_construct_segments()
    scene = Scene()
    scene.strand('original', original, label='INFERRED — original strand and kept hairpin',
                 mod5='P (from USER)')
    scene.anneal('copy', copy, to='original',
                 pair=('Copied 5′-arm bases', 'Hairpin 5′ arm (5mC)'),
                 unpaired=('Klenow exo- non-templated 3′ A',), mod3='OH',
                 label='INFERRED — copy synthesized from the folded 3′ end')
    scene.overhang('copy', 'Klenow exo- non-templated 3′ A', polarity='3-prime', owner='substrate')
    scene.note('original', 'The loop joins the two rows: one covalent hairpin construct.')
    return scene


def y_ligated_scene():
    original, copy = hairpin_construct_segments()
    n = 12
    top = [Segment('Y forward fork', Y_TOP[:-n-1]), Segment('Y forward stem', Y_TOP[-n-1:-1]),
           Segment('Y forward 3′ T', Y_TOP[-1:])] + original
    bottom = copy + [Segment('Y reverse stem', Y_BOTTOM[:n]), Segment('Y reverse fork', Y_BOTTOM[n:])]
    scene = Scene()
    scene.strand('original', top, label='INFERRED — Y forward strand joined to the original 5′ end')
    scene.anneal('copy', bottom, to='original',
                 pair=('Copied 5′-arm bases', 'Hairpin 5′ arm (5mC)'),
                 unpaired=('Y reverse fork',), mod3='OH',
                 label='INFERRED — Y reverse strand joined to the copy 3′ A')
    scene.junction('original', 'Y forward 3′ T', 'Adapter T left by USER', 'Y forward 3′ T sealed to the USER 5′ phosphate')
    scene.junction('copy', 'Klenow exo- non-templated 3′ A', 'Y reverse stem', 'Copy 3′ A sealed to the Y reverse strand')
    scene.note('original', 'The loop joins the two rows. All Y-adapter and hairpin cytosines are 5mC.')
    return scene


def deaminated_strand_scene():
    original, copy = hairpin_construct_segments(converted=True)
    scene = Scene()
    scene.strand('converted construct', [Segment('Y forward strand (5mC)', Y_TOP), *original,
                                         *copy, Segment('Y reverse strand (5mC)', Y_BOTTOM)],
                 label='INFERRED — opened and deaminated hairpin construct')
    scene.note('converted construct', 'UvrD opens the construct. Unprotected C in the copy reads as T; '
               'protected 5mC/5hmC in the original and adapters reads as C.')
    return scene


FINAL_LIBRARY = Construct((
    Segment('P5 from the i5 primer', P5, inferred=True),
    Segment('i5 sample index', 'N' * 8, 'cbc', placeholder=True, inferred=True, feature=INDEX5),
    Segment('Read 1 site from the Y forward strand', Y_TOP),
    Segment('Adapter T left by USER', REMNANT_T, inferred=True),
    Segment('Original genomic strand (converted)', 'X' * 12, placeholder=True),
    Segment('Original dA tail', 'A'),
    Segment('Kept hairpin and converted copied arm', HAIRPIN_KEPT + deaminated(COPIED_ARM), inferred=True),
    Segment('Copy of the dA tail', 'T', inferred=True),
    Segment('Copy genomic strand (converted)', 'x' * 12, placeholder=True),
    Segment('Copy of the adapter T', 'A', inferred=True),
    Segment('Klenow exo- non-templated 3′ A', 'A', inferred=True),
    Segment('Read 2 site from the Y reverse strand', Y_BOTTOM),
    Segment('i7-primer base completing the Read 2 site', revcomp(TRUSEQ_READ2[:1]), inferred=True),
    Segment('i7 sample index', 'N' * 8, 'cbc', placeholder=True, inferred=True, feature=INDEX7),
    Segment('P7 from the i7 primer', P7_RC, inferred=True),
), name='INFERRED — RK21624-indexed five-letter library')
SEQ_PRIMERS = (sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['I2'], sp.TRUSEQ['R2'])


def unknown_scene():
    sc=Scene();sc.strand('unassembled',[Segment('unassembled','[source whole molecule/end geometry unassembled]',placeholder=True)]);return sc
def methylation(seq):return tuple((i,'5mC')for i,b in enumerate(seq)if b=='C')
def hairpin_fold():
    n=10;left=ADAPTER1[:n];right=ADAPTER1[16:26]
    if left!=revcomp(right.replace('U','T')):raise ValueError('Source adapter1 stem cannot pair')
    return {'source_ordering':ADAPTER1,'polymer':'DNA','modified_bases':methylation(ADAPTER1)+tuple((i,'deoxyU')for i,b in enumerate(ADAPTER1)if b=='U'),'stem_length':n,'loop':ADAPTER1[10:16],'three_prime_overhang':ADAPTER1[26:],'U_positions':tuple(i for i,b in enumerate(ADAPTER1)if b=='U'),'five_prime':'unassigned','inferred_fold':True}
def hairpin_scene(*,inferred=True):
    f=hairpin_fold();sc=Scene();sc.strand('left',[Segment('stem5',ADAPTER1[:10],inferred=inferred)])
    sc.anneal('right',[Segment('stem3',ADAPTER1[16:26],inferred=inferred),Segment('three prime T',ADAPTER1[26:],inferred=inferred)],to='left',pair=('stem3','stem5'))
    sc.overhang('right','three prime T',polarity='3-prime',owner='adapter',text='Computed source adapter1 3prime T interface')
    sc.note('left','INFERRED candidate fold of one covalent oligo: GTTCGA loop joins source arms. U sites lie in the paired stem, not the loop; post-USER junction/end paths unassembled. Full raw ordering/modifications retained in chemical state.');return sc
def y_scene():
    n=12
    if Y_TOP[-n-1:-1]!=revcomp(Y_BOTTOM[:n]):raise ValueError('Source Y terminal stem cannot pair')
    sc=Scene();sc.strand('top',[Segment('Y top fork',Y_TOP[:-n-1]),Segment('Y top stem',Y_TOP[-n-1:-1]),Segment('Y three prime T',Y_TOP[-1:])])
    sc.anneal('bottom',[Segment('Y bottom stem',Y_BOTTOM[:n]),Segment('Y bottom fork',Y_BOTTOM[n:])],to='top',pair=('Y bottom stem','Y top stem'),unpaired=('Y bottom fork',))
    sc.overhang('top','Y three prime T',polarity='3-prime',owner='adapter',text='Computed source adapter2 3prime T interface');return sc
def local_geometry(adapter, substrate=None):
    sc=hairpin_scene()if adapter==1 else y_scene()
    statement = ("The inferred hairpin has a 3′ dT compatible with the genomic 3′ dA. "
                 "The inventory does not establish a full sealed product." if adapter == 1 else
                 "The adapter has a 3′ dT. The retained local duplex leaves the receiving ends open.")
    return AdapterLigationGeometry.known(
        'cohesive', sc, substrate if substrate is not None else unknown_scene(), statement=statement)

def graph_for_letters(letters=5):
    if letters not in(5,6):raise ValueError('Select source five- or six-letter branch')
    g=ProtocolGraph(f'{TITLE}: {letters}-letter80nggDNA branch',authority=AUTHORITY,representation='published_instance')
    x=g.input('input','Selected 80 ng of endogenous human NA12878 genomic DNA',K.MOLECULAR,primary=True)
    def stock(key,label,kind=K.CATALYST,role=R.CATALYST,chem=None,state=None):return(g.input(key,label,kind,chemical_state=chem,state=state),role)
    def op(key,label,kind,inputs=(),product='Source reaction mixture, residual substrates/free reagents/off-products retained until workup',geometry=None, *, state=None, inferred=False):
        nonlocal x
        kw={}
        if kind==S.GENERIC:kw['changes_molecule']=False
        if kind==S.MAGIC:kw['reason']='Source-specific physical transition/bookkeeping remains unassembled in this selected model.'
        if geometry is not None:kw['geometry']=geometry
        y=g.product(key+'_product',product,K.MOLECULAR,state=state,inferred=inferred);g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);x=y
    def cond(key,label):return stock(key,label,K.CONDITION,R.CONDITION)
    def clean(key,label,condition=None):
        nonlocal x
        c=g.input(key+'_condition',condition or label,K.CONDITION);a=g.product(key+'_kept','Source physically recovered DNA; recovery/carryover unassigned',K.MOLECULAR,state=x.state,inferred=x.inferred);w=g.product(key+'_waste','Source separated SPRI/workup fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(a,w));g.discard(w,'Physical source workup; no complete purity/recovery inferred.');x=a
    def split(key,label,rest,disp=Disposition.UNRESOLVED):
        nonlocal x
        a=g.product(key+'_used',label,K.MOLECULAR,state=x.state,inferred=x.inferred);b=g.product(key+'_rest',rest,K.QC if disp==Disposition.QC else K.MOLECULAR);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(a,b));g.mark_terminal(Terminal(b.id,disp,rest));x=a
    op('sonicate','Shear the genomic DNA by sonication',S.FRAGMENTATION,(cond('sonicate_condition','Sonication to about 250 bp (cfDNA is not fragmented)'),))
    spike=stock('spike_stock','Source1ul0.5ngul ground-truth spike stock for>=80ng input; selected composition/proportions of controls unassigned',K.MOLECULAR,R.SPIKE_IN,{'scope':'Source185–193 describes synthetic5hmC/pUC19/lambda controls; no all-controls-in-every-sample assertion'})
    op('spike','Add the ground-truth spike-in controls',S.GENERIC,(spike,))
    genomic = Construct([Segment('Selected sheared genomic DNA', 'XXXXXXXX', placeholder=True)])
    first_ligation_input = dA_tailed_scene(
        EndPreparedDuplex(genomic, five_prime_phosphates=(None, None), overhang_inferred=True),
        label='Representative end-repaired DNA with opposed 3′ dA ends')
    op('endprep', 'INFERRED — draw the end-repaired and dA-tailed genomic substrate',
       S.END_REPAIR, (stock('endprep_enz', 'NEB End Prep Enzyme Mix, E7647'),
                      cond('endprep_condition', 'End repair and A-tailing reported in Methods')),
       state=first_ligation_input, inferred=True)
    hp=stock('adapter1','Source3.75ul adapter1 hairpin stock; allC5mC and deoxyU',K.ADAPTER,R.STRUCTURAL,hairpin_fold(),hairpin_scene())
    op('ligate1','Ligate the Adapter 1 hairpin to both dA-tailed ends',S.LIGATION,(hp,stock('ligase1','E7647 ligation master mix'),cond('ligation1_condition','3.75 µL Adapter 1, 0.5 µL ligation enhancer, 15 µL ligation master mix; 20 °C 15 min')),geometry=local_geometry(1, x.state))
    clean('ligate1_clean','Recover the ligated DNA on SPRI beads','SPRIselect; elute in 23.75 µL water')
    op('user','USER excises the dU in the hairpin 3′ arm',S.DIGESTION,(stock('user_enzyme','USER enzyme (M5505)'),cond('user_condition','23.75 µL DNA, 3 µL 10× rCutSmart, 3.25 µL USER; 37 °C 30 min')),product='Source USER-processed hairpin-linked DNA classes and cleavage fragments; exact strand separation/new end/genomic junction paths unassembled, not assumed ideal full opening')
    clean('user_clean','Recover the USER-treated DNA on SPRI beads','SPRIselect; elute in 12 µL 10 mM Tris-HCl pH 8.0')
    copying=[stock('klenow','Source2ul Klenow exo-minus'),stock('pnk','Source2ul T4PNK'),stock('copy_nts','Source2ul10mM each dNTP',K.MOLECULAR,R.STRUCTURAL),cond('copy_condition','Source12ulDNA+2ul10xNEBbuffer4,37C30min; source3prime-end copying relation unassembled, no external primer addition')]
    if letters==6:copying.extend([stock('early_bgt','Source extra1ulT4BGT added in same PNK/Klenow reaction'),stock('early_udp','Source extra2.5ulUDPglucose in same reaction',K.MOLECULAR,R.STRUCTURAL)])
    copied_view = folded_hairpin_scene()
    op('copy','INFERRED — the original strand folds back and Klenow copies it'+(' (with early BGT)' if letters==6 else ''),S.EXTENSION,copying,product='Hairpin construct joining the original strand to its unmodified copy', state=copied_view, inferred=True)
    linear_original, linear_copy = hairpin_construct_segments()
    denatured_view = Scene()
    denatured_view.strand('construct', [*linear_original, *linear_copy],
                          label='INFERRED — denatured hairpin construct', mod5='P', mod3='OH')
    denatured_view.note('construct', 'The genomic partner strand, carrying its own construct, separates.')
    op('denature_before_reanneal', 'Denature the copied preparation',
       S.THERMAL_TREATMENT, (cond('reanneal_heat', '95 °C for 2 min'),),
       product='Denatured hairpin constructs', state=denatured_view, inferred=True)
    op('reanneal', 'INFERRED — each construct refolds into its own hairpin duplex', S.FOLDING,
       (cond('cool_condition', 'Cool at 0.1 °C per second'),),
       product='Intramolecularly refolded hairpin constructs', state=folded_hairpin_scene(), inferred=True)
    ya=stock('adapter2','Source2.5ul TOTAL ready Y-adapter stock; not2.5ul of each free strand',K.ADAPTER,R.STRUCTURAL,{'source_top':Y_TOP,'source_bottom':Y_BOTTOM,'top_modified_bases':methylation(Y_TOP),'bottom_modified_bases':methylation(Y_BOTTOM),'top_phosphorothioate_after':(len(Y_TOP)-2,),'five_prime':'unassigned'},y_scene())
    adapted_interval = y_ligated_scene()

    op('ligate2','Ligate the Y adapter to the open end',S.LIGATION,(ya,stock('ligase2','E7647 ligation master mix'),cond('ligation2_condition','2.5 µL Y adapter, 0.5 µL enhancer, 15 µL ligation master mix, 12 µL water; 20 °C 15 min')),geometry=local_geometry(2, x.state), state=adapted_interval, inferred=True)
    clean('ligate2_clean','Recover the adapted DNA on SPRI beads','SPRIselect; elute in 30 µL (six-letter: 15 µL enters DNMT5)')
    if letters==6:
        split('dnmt_aliquot','Transfer DNA into the DNMT5 reaction','Untransferred second-ligation eluate; exact amount/fate unassigned')
        op('dnmt5','DNMT5 copies methylation onto the new strand',S.CHEMICAL_CONVERSION,(stock('dnmt5_enzyme','Source DNMT5'),stock('dnmt5_sam','Source SAM methyl donor',K.MOLECULAR,R.STRUCTURAL),cond('dnmt5_condition','15 µL DNA, 3.95 µL water, 0.75 µL 100 mM ATP, 1.5 µL 100 mM MgCl2, 0.4 µL SAM, 6 µL 5× buffer (250 mM Tris pH 8, 10 mM DTT), 2.4 µL DNMT5; 37 °C 3 h')),product='Source DNMT5 methyl-copying mixture after early5hmC glucosylation; unconverted species/free reagents retained', state=adapted_interval, inferred=True)
        op('dnmt_bridge','Carry the DNMT5 product into the protection reaction (transfer unreported)',S.MAGIC, state=x.state, inferred=True)
    op('protect','TET2 and BGT protect 5mC and 5hmC',S.CHEMICAL_CONVERSION,(stock('tet2','Source TET2'),stock('protect_bgt','Source fresh protection-stage T4BGT'),stock('protect_udp','Source protection-stage UDPglucose',K.MOLECULAR,R.STRUCTURAL),cond('protection_condition','30 µL DNA, 10 µL TET2 5× supplement (10 mM α-ketoglutarate, 0.25 M Tris pH 8, 10 mM ATP), 1 µL UDP-glucose, 1 µL T4 BGT, 1 µL 100 mM DTT, 2 µL TET2, 5 µL fresh 1:1250 dilution of 500 mM FeSO4; 37 °C 60 min')),product='Source oxidized/glucosylated protected cytosine derivatives and residual substrates; no complete protection yield assumed', state=y_ligated_scene(), inferred=True)
    clean('protect_clean','Recover the protected DNA on SPRI beads','SPRIselect; elute in 31 µL water')
    op('deaminate','APOBEC3A deaminates unprotected C while UvrD opens the construct',S.CHEMICAL_CONVERSION,(stock('apobec','Source APOBEC-A3A'),stock('uvrd','Source UvrD helicase'),cond('deam_condition','31 µL DNA, 12.75 µL water, 17.5 µL 4× buffer (200 mM Bis-Tris pH 6.1, 0.4% Tween), 1.75 µL 100 mM ATP, 3.5 µL 100 mM MgCl2, 2 µL A3A, 2.5 µL UvrD; 37 °C 1.5 h')),product='Source C-to-U and protected original/copy strand classes with residual unprocessed DNA; chemicalU is distinct from PCR-reportedT', state=deaminated_strand_scene(), inferred=True)
    clean('deam_clean','Recover the deaminated DNA on SPRI beads','SPRIselect; elute in 20 µL water')
    pair=g.input('udi_pair','Source 5 µl ABclonal RK21624 Set A UDI primer pair; selected member unassigned',K.OLIGO,chemical_state={'identifier_role':'unique dual sample indexes','sequence_status':'Vendor-documented family bodies with unassigned 8-base study indexes'})
    forward=g.product('udi_forward','i5 primer component of the supplied pair',K.OLIGO,state=udi_primer_scene('i5'));reverse=g.product('udi_reverse','i7 primer component of the supplied pair',K.OLIGO,state=udi_primer_scene('i7'))
    g.react('udi_components','Represent two co-supplied primer components of ONE stock, no physical split or extra additions',S.GENERIC,((pair,R.TEMPLATE),),(forward,reverse),changes_molecule=False)
    indexed_view = Scene.duplex(list(FINAL_LIBRARY), label=FINAL_LIBRARY.name)
    op('pcr','INFERRED — add P5, P7 and both sample indexes by UDI PCR',S.PCR,((forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),stock('pcr_kapa','KAPA HiFi HotStart Uracil+ ReadyMix (KK2802)'),cond('pcr_program','20 µL DNA, 5 µL UDI primer pair, 25 µL 2× KAPA HiFi U+; 98 °C 30 s, 6 × (98 °C 10 s, 62 °C 30 s, 65 °C 60 s), 65 °C 5 min for 80 ng gDNA')),product='Source amplified original/copy-encoded products and off-products; source six-cycle80ng route, cfDNA7/8cycles separate',geometry=indexing_geometry(), state=indexed_view, inferred=True)
    clean('pcr_clean','Recover the library on SPRI beads','SPRIselect; elute in 15 µL 10 mM Tris-HCl pH 8.0')
    split('tapestation','Production library retained','Source TapeStationD5000 QC aliquot, allocation unassigned',Disposition.QC)
    op('dilute','Dilute the library for NovaSeq S4 loading',S.GENERIC,(cond('loading_condition','1.2–1.8 nM for NovaSeq S4'),),
       state=x.state, inferred=True)
    phix = g.input('phix_stock', 'Illumina FC-110-3001 PhiX loading control', K.LIBRARY, primary=True)
    lib = g.product('library', 'Diluted converted NovaSeq S4 library with PhiX control', K.LIBRARY, state=x.state, inferred=True)
    g.react('phix', 'Combine the diluted converted library with 8% PhiX', S.POOL,
            ((x,R.TEMPLATE),(phix,R.TEMPLATE)),(lib,))
    sequencing_source = 'Published PMC10567558 Methods, Sequencing, line 203'
    instrument = g.input('novaseq_s4', 'Illumina NovaSeq, S4 Standard workflow',
                         K.CONDITION, source=sequencing_source)
    submitted = g.product('submitted_library', 'Library and PhiX at sequencing submission',
                           K.LIBRARY, state=lib.state, inferred=lib.inferred)
    g.react('submit_library', 'Submit the library and PhiX to the NovaSeq S4',
            S.GENERIC, ((lib, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=sequencing_source)
    g.declare_reviewed_scope(('loading_condition', 'dilute', phix.id, 'phix',
                              instrument.id, 'submit_library', submitted.id), sequencing_source)
    figure_one = 'Published PMC10567558 Fig. 1d–f and Laboratory processing Methods'
    g.declare_reviewed_scope(
        ('input', 'sonicate', 'sonicate_condition', 'spike', 'spike_stock',
         'endprep', 'endprep_enz', 'endprep_condition', 'adapter1', 'ligase1',
         'ligation1_condition', 'ligate1', 'ligate1_clean', 'ligate1_clean_condition'),
        figure_one + '; sample, named controls and first ligation input inventory',
    )
    g.declare_reviewed_scope(
        ('user', 'user_enzyme', 'user_condition', 'user_clean', 'user_clean_condition',
         'copy', 'copy_condition', 'copy_nts', 'klenow', 'pnk',
         'denature_before_reanneal', 'reanneal_heat', 'reanneal', 'cool_condition',
         'adapter2', 'ligase2', 'ligation2_condition', 'ligate2',
         'ligate2_clean', 'ligate2_clean_condition'),
        figure_one + '; regional copy and Y-adapter handoff only; exact junctions remain open',
    )
    g.declare_reviewed_scope(
        ('protect', 'tet2', 'protect_bgt', 'protect_udp', 'protection_condition',
         'protect_clean', 'protect_clean_condition', 'deaminate', 'apobec', 'uvrd',
         'deam_condition', 'deam_clean', 'deam_clean_condition', 'udi_pair',
         'udi_components', 'pcr', 'pcr_kapa', 'pcr_program', 'pcr_clean', 'pcr_clean_condition',
         'tapestation'),
        figure_one + '; named protection, conversion, amplification and library preparation roles',
    )
    deposited = tuple(
        DepositedReadLayout(run, (('Read 1', 151), ('Read 2', 151)),
                            'https://www.ncbi.nlm.nih.gov/sra/' + run)
        for run in ('SRR23360431', 'SRR23360433')
    ) if letters == 5 else ()
    g.sequence(submitted,SequencingPlan(library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
        acquired_roles=('Read 1', 'Index 1 (i7)', 'Index 2 (i5)', 'Read 2'),
        read_lengths={'Read 1': 151, 'Index 1 (i7)': 8, 'Index 2 (i5)': 8, 'Read 2': 151},
        deposited_reads=deposited,
        read_uses={'Read 1': 'include', 'Index 1 (i7)': 'demultiplex',
                   'Index 2 (i5)': 'demultiplex', 'Read 2': 'include'},
        limitation='Study-wide 111/8/8/111 or 151/8/8/151 alternatives. The Methods identify '
                   'PE151 five-letter data trimmed to PE111 for comparison; the 151-base '
                   'layout of the deposited NA12878 runs is drawn. Study index members are '
                   'not reported.'))
    item=SourceItem('pending','Full postUSER/copy/junction/read geometry, selected study UDI members, complete i7 landing and six-letter postDNMT5 transfer bookkeeping unassembled.','Source-positive selected80ng route only; no accepted missing-information or full linked-source audit.')
    g.add_source_item(item)
    if letters==5:
        g.cover_source_item(SourceCoverage('pending','modelled','pcr',
            'Reviewed 2026-12-21: Methods line 193, Fig. 1d,e caption, Results line 123 and the '
            'ABclonal RK21624 guide section 6. The post-USER construct, fold-back copy, Y-adapter '
            'junctions and final library are drawn as inferences from the stated reagents (USER = '
            'UDG + Endo VIII, T4 PNK, Klenow exo-, T-overhang Y adapter). The i5/i7 primer bodies '
            'are the vendor-documented families; the study members are not reported. The six-letter '
            'DNMT5 transfer is outside this five-letter graph.'))
    return g
def protocol_graph():return graph_for_letters(5)



PAGE_FILE = 'five-six-letter-epigenetic-sequencing.html'


def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, assemble_page, deposited_read_layouts

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing['submitted_library']
    states = graph.materials
    retained = Workflow(MolecularState('INFERRED — original strand folded back and copied by Klenow',
                                       tuple(states['copy_product'].state.rows())), track_graph=False)
    for key, action, note in (
        ('reanneal_product', 'INFERRED — the construct refolds after denaturation',
         'The genomic partner strand leaves with its own construct.'),
        ('ligate2_product', 'INFERRED — the Y adapter joins the open end',
         'Its T pairs with the Klenow 3′ A; the forward strand joins the original 5′ end.'),
        ('deaminate_product', 'Convert unprotected cytosines in the opened construct',
         'Protected 5mC/5hmC stays C; unmodified C in the copy becomes U and reads as T.'),
        ('pcr_product', 'INFERRED — UDI PCR adds P5, P7 and both sample indexes',
         'The library carries the original, the hairpin junction and the copy in one insert.'),
    ):
        retained.react(action, states[key].state.rows(), name=action, note=note)
    title = 'Five-letter epigenetic sequencing'
    return assemble_page(graph, (
        head(title), f'<div class="wrap" data-protocol-complete="true"><h1>{title}</h1>',
        info('A hairpin adapter links each original genomic strand to a newly synthesized, '
             'unmodified copy. After protection of 5mC/5hmC and deamination of unprotected C, '
             'the two reads of one fragment report the original and the copy, and each base '
             'pair is resolved into A, C, G, T or modC. '
             '<a href="#sequencing-readout">Sequencing readout</a>.'),
        '<h2>From the copied fragment to the indexed library</h2>',
        workflow_panel(retained, cls='long'),
        info('INFERRED — the post-USER ends, the fold-back copy, the Y-adapter junctions and the '
             'adapter T at the start of each read are reconstructed from the reagents in the '
             'Methods (USER, T4 PNK, Klenow exo-, T-overhang Y adapter). The Adapter 1 and Y '
             'adapter sequences are printed in the Methods; the ABclonal RK21624 i5/i7 primer '
             'bodies come from the vendor guide. The study index members are not reported.'),
        '<details><summary>Complete five-letter preparation and source-qualified intermediates</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_library')), '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        SequencingReadout(
            'submitted_library',
            note='Read 1 reports the original strand and Read 2 its complementary copy; both '
                 'start with the base left by the Adapter 1 T (inferred). At a cytosine, T/G '
                 'represents unmodified C and C/G represents 5mC or 5hmC. Eight-base i7 and i5 '
                 'reads identify the sample.',
            caption='INFERRED — UDI-indexed five-letter library and read directions'),
        '<details><summary>Cycle configurations and archive scope</summary>',
        info(plan.limitation),
        deposited_read_layouts(plan),
        '<p><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208549">GSE208549</a> '
        'links replicate 1 (GSM6348303) to SRX16351681 and replicate 2 (GSM6348304) '
        'to SRX16351682. The linked SRA records distinguish two reads per spot. '
        'The ENA run summary labels the same runs SINGLE and reports 302 bases per spot.</p>',
        '</details>',
        '<p class="research-notes"><a href="01_five-six-letter.html">Research notes and source checklist</a></p>',
        '</div>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=graph_for_letters(5);b=graph_for_letters(6);f=hairpin_fold()
    c('USER sites are in paired source stem',all(16<=p<26 for p in f['U_positions']),True)
    c('Candidate hairpin overhang3primeT',f['three_prime_overhang'],'T')
    c('No imposed study-sample M.SssI',any('msss'in key for key in a.materials),False)
    c('USER consumes physically cleaned ligation',a.steps['user'].inputs[0].material,'ligate1_clean_kept')
    c('Copy consumes physically cleaned USER DNA',a.steps['copy'].inputs[0].material,'user_clean_kept')
    c('No external copy primer or SELF_PRIMER',[p.material for p in a.steps['copy'].inputs if p.role in{R.STRUCTURAL,R.SELF_PRIMER}],['copy_nts'])
    c('Five-letter lacks early BGT','early_bgt'in a.materials,False)
    c('Six-letter earlyBGT in samecopyreaction',[p.material for p in b.steps['copy'].inputs if p.role==R.CATALYST],['klenow','pnk','early_bgt'])
    c('Six-letter DNMT after second ligation cleanup',b.steps['dnmt_aliquot'].inputs[0].material,'ligate2_clean_kept')
    c('Unassembled DNMT transfer precedes protection',b.steps['protect'].inputs[0].material,'dnmt_bridge_product')
    c('Ready Y stock consumed once',sum(p.material=='adapter2'for st in b.steps.values()for p in st.inputs),1)
    c('Ready Y retains both full strands',(b.materials['adapter2'].chemical_state['source_top'],b.materials['adapter2'].chemical_state['source_bottom']),(Y_TOP,Y_BOTTOM))
    c('Top terminal PS retained',b.materials['adapter2'].chemical_state['top_phosphorothioate_after'],(len(Y_TOP)-2,))
    c('Protection BGT is separate fresh addition',[(st.id,p.material)for st in b.steps.values()for p in st.inputs if p.material in{'early_bgt','protect_bgt'}],[('copy','early_bgt'),('protect','protect_bgt')])
    c('Reference i5 site uses the entire printed Y arm',indexing_geometry().forward_hit.end-indexing_geometry().forward_hit.start,len(Y_TOP))
    c('The printed Y bottom accounts for the i7 internal tract',revcomp(Y_BOTTOM),TRUSEQ_READ2[1:-1])
    c('Physical clean before PCR',b.steps['pcr'].inputs[0].material,'deam_clean_kept')
    c('PCR consumes same-stock produced UDI components',[p.material for p in b.steps['pcr'].inputs if p.role==R.STRUCTURAL],['udi_forward','udi_reverse'])
    c('PhiX added after source loading dilution',a.steps['phix'].inputs[0].material,'dilute_product')
    path=sources_root()/Path(__file__).resolve().parents[1].name/'s41587-022-01652-0_PMC10567558.xml.txt'
    if have(c,Source(path,'https://doi.org/10.1038/s41587-022-01652-0')):
        compact=''.join(path.read_text().split())
        c('Whole source adapter1 ordering',ADAPTER1 in compact,True)
        c('Whole source Y top with terminalPS',Y_TOP[:-1]+'*'+Y_TOP[-1]in compact,True)
        c('Whole source Y bottom ordering',Y_BOTTOM in compact,True)
    guide=path.with_name('abclonal_RK21624_N16F09v6.0.pdf.txt')
    if have(c,Source(guide,UDI_GUIDE)):
        guide_text=''.join(guide.read_text().split())
        for index,(arm,foot) in UDI_FAMILIES.items():
            c(f'Vendor section 6 {index} constant arms',f"5'-{arm}[{index}index]{foot}-3'" in guide_text,True)
    c('Five-letter graph is publishable',a.publication_problems(),[])
    c('Copied arm after deamination reads TTAT',deaminated(COPIED_ARM),'TTAT')
    c('Read 1 starts with the adapter T remnant',sp.locate(FINAL_LIBRARY,sp.TRUSEQ['R1']).reads[:2],'TX')
    c('Page carries the completion marker','data-protocol-complete="true"' in render_page(),True)
    c.report()
if __name__=='__main__':selftest()
