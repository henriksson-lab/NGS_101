"""Protocol-owned, source-qualified private partial MASD preparation."""
TITLE='MASD-seq selected Appendix cfDNA route'
AUTHORITY='Published PMC13658776 main90/96–100/298–310; Appendix PartI126–502(printed14–20); TableEV1 wholeoriginalXLSX includingred/blue formatting;3originals closed. DetailedAppendix selected where main differs, conflicts explicit in note.'
INITIAL='Source extracted plasma cfDNA, selected20ng-scale Appendix route; paired tissue MspI-RRS/WGS preparations remain separate'
CELL_INPUT=False
READOUT=('The published Methods report 150-base paired-end NovaSeq X Plus reads. The UDI primers carry '
         '8-base i5 and i7 sample indexes; the index cycles are not reported. The hairpin carries two '
         'four-base random D windows. The analysis records a 4-base UMI tag, and its relation to the '
         'eight random positions is not stated. Converted cytosines are uracil in the template and are '
         'read as T after PCR. The model does not predict conversion or duplex error rates.')
DEFERRED='Source main/Appendix differences: ligase2000UvsAppendix2ul2000Uul(4000U),ligation1hvs30min,formamideelution10ulvs20ul,Mg5uMvsAppendix3.5ul100mMin70ul(5mM); selectedAppendix values explicit. MainFig1caption ordersmethylationafterligation butMethods/Appendix concurrentlydigest/methylatebeforeligation. HistoricalEM-seq kit identities and full end/ligation/copy/read geometry unassembled, no absenceclaim.'
OLIGOS={}
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition,SourceClaim,SourceCoverage,SourceDiscrepancy
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature, revcomp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_model import molecule, role

def scene(label):
    item=OLIGOS.get(label)
    if item is None:return None
    sc=Scene();sc.strand('oligo',item['segments'](),mod5=item.get('mod5',''),mod3=item.get('mod3',''));return sc

def chemistry(label):return OLIGOS.get(label,{}).get('chemistry')
from illumina import TRUSEQ_READ1,TRUSEQ_READ2,NEBNEXT_ARM_READ2,P5,P7
READ1_PRIMER = sp.custom('Read 1', 'TruSeq Read 1 (inferred contact)', TRUSEQ_READ1,
                         'Illumina Adapter Sequences 1000000002694; contact inferred')
READ2_PRIMER = sp.custom('Read 2', 'TruSeq Read 2 (inferred contact)', TRUSEQ_READ2,
                         'Illumina Adapter Sequences 1000000002694; contact inferred')
MAIN = 'Published Methods, MASD-seq library construction (PMC13658776)'
APPX = 'Published Appendix Part I'
DISCREPANCIES = (
    ('methyl_digest', 'Order of CpG methylation and adapter ligation',
     (('Published Fig. 1B legend', 'M.SssI methylates all CpG sites after hairpin adapter ligation.'),
      (MAIN + ' and ' + APPX + ' §1', 'M.SssI methylation and MspI digestion run together before ligation.')),
     'The model methylates and digests in one reaction before ligation.',
     'The Methods text and the step-by-step Appendix agree with each other.',
     'The figure legend may simplify the order. Ligated adapters are already C-methylated, so the order does not change the drawn adapter bases.'),
    ('ligate', 'T4 DNA ligase amount and ligation time',
     ((MAIN, '2,000 units of T4 ligase; 20 °C for 1 h, then heat inactivation at 65 °C.'),
      (APPX + ' §2, steps 1–4', '2 µL of 2,000 U/µL ligase (4,000 U); 20 °C for 30 min, then 65 °C for 10 min.')),
     'The model uses the Appendix values.',
     'The Appendix is the step-by-step protocol that the Methods cite for detail.',
     'The sources do not say which values were used for each sequenced sample.'),
    ('elute_from_capture', 'Formamide elution volume',
     ((MAIN, 'Beads are eluted in 10 µL of 95% formamide with 10 mM EDTA.'),
      (APPX + ' §4, step 5', 'Beads are eluted in 20 µL of the same buffer.')),
     'The model uses the Appendix 20 µL elution.',
     'The Appendix follows with a 60 µL (3×) bead cleanup, which matches 20 µL.',
     'The elution volume does not change the drawn molecule.'),
    ('deam', 'MgCl₂ concentration in the deamination reaction',
     ((MAIN, 'The 70 µL deamination contains 5 µM MgCl₂.'),
      (APPX + ' §5 Procedure B', '3.5 µL of 100 mM MgCl₂ in 70 µL, giving 5 mM.')),
     'The model uses the Appendix amount (5 mM).',
     'The delegated five-letter seq Methods (PMC10567558) also add 3.5 µL of 100 mM MgCl₂ to a 70 µL deamination.',
     'The main-text unit is probably a typographical error. The sources do not state it as one.'),
)
HAIRPIN_LEFT='CGGCCGCAGTC';HAIRPIN_RIGHT='GACTGCGGC'
Y_TOP=TRUSEQ_READ1+'G'
Y_BOTTOM='CGCA'+NEBNEXT_ARM_READ2
HP_RAW="5'-p-CGGCCGCAGTCDDDD/Int Biotin dT/DDDDGACTGCGGC-3'"
OLIGOS={
 'Source Appendix biotin hairpin':{'segments':lambda:[Segment('hairpin left',HAIRPIN_LEFT),Segment('left random UMI','D'*4,placeholder=True,feature=feature('masd_umi','umi','random'),note='D=A/G/T, not an unrestricted N window'),Segment('internal biotin-dT','T',note='Source internal biotinylated dT'),Segment('right random UMI','D'*4,placeholder=True,feature=feature('masd_umi','umi','random'),note='D=A/G/T; full parsedtag assignment unassembled'),Segment('hairpin right',HAIRPIN_RIGHT)],'mod5':'P','chemistry':{'polymer':'DNA','five_prime':'P','internal_biotin_dT':len(HAIRPIN_LEFT)+4,'random_base_classes':'D=A/G/T;8positions'}},
 'Source methylated Y top':{'segments':lambda:[Segment('source Ytop',Y_TOP)],'chemistry':{'polymer':'DNA','phosphorothioate_after':(len(Y_TOP)-2,),'modified_bases':tuple((i,'5mC')for i,b in enumerate(Y_TOP)if b=='C'),'scope':'Appendix allC instruction; TableEV1blueNotI marking doesnot establishunmodifiedC'}},
 'Source methylated Y bottom':{'segments':lambda:[Segment('source Ybottom',Y_BOTTOM)],'mod5':'P','chemistry':{'polymer':'DNA','five_prime':'P','modified_bases':tuple((i,'5mC')for i,b in enumerate(Y_BOTTOM)if b=='C'),'scope':'Appendix allC instruction; firstCGCblue inTableEV1, not an assertionunmodified'}},
 'Source Appendix UDI forward':{'segments':lambda:[Segment('P5',P5),Segment('i5','N'*8,placeholder=True,feature=feature('masd_i5','sample_index','unknown')),Segment('source forwardarm',TRUSEQ_READ1)],'chemistry':{'polymer':'DNA'}},
 'Source Appendix UDI reverse':{'segments':lambda:[Segment('P7',P7),Segment('i7','N'*8,placeholder=True,feature=feature('masd_i7','sample_index','unknown')),Segment('source reversearm','GT'+revcomp(NEBNEXT_ARM_READ2))],'chemistry':{'polymer':'DNA'}}}

def hairpin_fold():
    # Source-declared hairpin, with its geometry computed from exact fixed arms.
    seq=''.join(seg.top for seg in scene('Source Appendix biotin hairpin').strands['oligo'].segs)
    n=len(HAIRPIN_RIGHT);start=len(HAIRPIN_LEFT)-n;second=len(seq)-n
    if seq[start:start+n]!=revcomp(seq[second:]):raise ValueError('Source hairpin stem cannot pair')
    overhang=seq[:start];loop=seq[start+n:second]
    if overhang!='CG' or loop!='DDDDTDDDD':raise ValueError('Source hairpin interface or loop changed')
    return {'sequence':seq,'first_stem_start':start,'second_stem_start':second,'stem_length':n,'overhang_5prime':overhang,'loop':loop,'inferred':True}

def hairpin_end_scene(*,inferred=True):
    f=hairpin_fold();a=f['first_stem_start'];n=f['stem_length'];b=f['second_stem_start'];seq=f['sequence']
    sc=Scene();sc.strand('hairpin_top',[Segment('hairpin5CG',f['overhang_5prime'],inferred=inferred),Segment('hairpin stem5',seq[a:a+n],inferred=inferred)],mod5='P')
    sc.anneal('hairpin_bottom',[Segment('hairpin stem3',seq[b:b+n],inferred=inferred)],to='hairpin_top',pair=('hairpin stem3','hairpin stem5'))
    sc.overhang('hairpin_top','hairpin5CG',polarity='5-prime',owner='adapter',text='Computed 5prime CG cohesive interface')
    sc.note('hairpin_top','INFERRED local fold of one source oligo: these arms are covalently joined by D4-biotin-dT-D4 loop; full ordering is retained in inventory. No thermodynamic occupancy prediction.')
    return sc

def y_end_scene():
    # The two source Y strands have a terminal stem next to bottom5primeCG.
    overhang=Y_BOTTOM[:2]
    candidates=[n for n in range(1,min(len(Y_TOP),len(Y_BOTTOM)-2)+1) if Y_TOP[-n:]==revcomp(Y_BOTTOM[2:2+n])]
    if not candidates:raise ValueError('Source Y strands have no paired terminal stem')
    n=max(candidates)
    if overhang!=hairpin_fold()['overhang_5prime']:raise ValueError('Source adapters use different cohesive interfaces')
    sc=Scene();sc.strand('y_top',[Segment('Yfork top',Y_TOP[:-n]),Segment('Ystem top',Y_TOP[-n:])])
    sc.anneal('y_bottom',[Segment('Y5CG',overhang),Segment('Ystem bottom',Y_BOTTOM[2:2+n]),Segment('Yfork bottom',Y_BOTTOM[2+n:])],to='y_top',pair=('Ystem bottom','Ystem top'),unpaired=('Yfork bottom',),mod5='P')
    sc.overhang('y_bottom','Y5CG',polarity='5-prime',owner='adapter',text='Computed 5prime CG cohesive interface')
    sc.note('y_top','Local Y terminal stem derived from both whole source orderings; arms remain explicitly unpaired. Source methylation/PS modifications remain in oligo inventory.')
    return sc

def mspi_end_scene():
    sc=Scene();sc.strand('mspi_top',[Segment('MspI5CG','CG'),Segment('MspI flank','[source cut-fragment flank]',placeholder=True)])
    sc.note('mspi_top','Partial source MspI end only; full flank/complement and completed cfDNA junction paths unassembled.')
    sc.overhang('mspi_top','MspI5CG',polarity='5-prime',owner='substrate',text='Source C|CGG MspI interface; actual cfDNA fragment sequence unassigned')
    return sc


PCR_SOURCE = "Published MASD-seq Appendix Part I, pp. 15–16 and 19–20, SEQ ID NOs. 5–6"


def udi_primer(direction):
    label = f"Source Appendix UDI {direction}"
    return Construct(OLIGOS[label]["segments"](), name=label)


def converted_strand():
    """Trace one Y–insert–hairpin–insert–Y covalent path after deamination."""
    loop = OLIGOS["Source Appendix biotin hairpin"]["segments"]()[1:4]
    return Construct((
        Segment("methylation-protected Y top", Y_TOP, "r1"),
        role("converted Watson arm; protected C and chemical U positions unassigned"),
        role("converted hairpin left arm", inferred=True),
        *loop,
        role("converted hairpin right arm", inferred=True),
        role("converted Crick arm; protected C and chemical U positions unassigned"),
        Segment("methylation-protected Y bottom", Y_BOTTOM, "r2"),
    ), name="representative converted Y–hairpin template")


def initiating_copies():
    """Compute each of the two early copies of one physical indexing PCR."""
    p7_copy = PrimerExtension(
        converted_strand(), udi_primer("reverse"), len(NEBNEXT_ARM_READ2),
        "The reverse UDI primer pairs with 31 bases of the methylation-protected Y bottom. "
        "Its 5′ P7/index tail and the two leading GT bases of its read-side arm are beyond that footprint.")
    p5_copy = PrimerExtension(
        p7_copy.product("first P7-indexed daughter"), udi_primer("forward"), len(TRUSEQ_READ1),
        "The forward UDI primer pairs with the reverse complement of the Y top on the first daughter.")
    return p7_copy, p5_copy

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('input',INITIAL,K.BIOLOGICAL if CELL_INPUT else K.MOLECULAR,primary=True)
    def stock(key,label):return g.input(key,label,K.OLIGO,state=scene(label),chemical_state=chemistry(label))
    def op(key,label,kind,reagent,product,oligos=(),*,condition=None):
        nonlocal x
        enzyme=kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.PCR,S.DEPROTEINIZATION,S.TAGMENTATION,S.TRANSCRIPTION,S.CHEMICAL_CONVERSION}
        c=g.input(key+'_stock',reagent,K.CATALYST if enzyme else K.CONDITION)
        ins=[(x,R.TEMPLATE),(c,R.CATALYST if enzyme else R.CONDITION)]
        if condition:ins.append((g.input(key+'_condition',condition,K.CONDITION),R.CONDITION))
        for i,o in enumerate(oligos):ins.append((stock(key+'_oligo_'+str(i),o),R.STRUCTURAL))
        kw={}
        if kind==S.MAGIC:kw['reason']='Source-specific compound transition or molecular geometry remains unassembled in this selected model.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        y=g.product(key+'_product',product,K.MOLECULAR);g.react(key,label,kind,ins,(y,),**kw);x=y
    def clean(key,label,*,state=None,condition=None):
        nonlocal x
        c=g.input(key+'_condition',condition or label,K.CONDITION);y=g.product(key+'_kept','Physically recovered source preparation; exact recovery/carryover unassigned',K.MOLECULAR,state=state);w=g.product(key+'_waste','Physically separated source workup fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Source physical workup, not perfect molecular exclusion.');x=y
    def split(key,label,rest_label,disposition=Disposition.UNRESOLVED,*,state=None,chemical_state=None):
        nonlocal x
        y=g.product(key+'_used',label,K.MOLECULAR,state=state,chemical_state=chemical_state);r=g.product(key+'_rest',rest_label,K.QC if disposition==Disposition.QC else K.MOLECULAR);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,r));g.mark_terminal(Terminal(r.id,disposition,rest_label));x=y
    m=g.input('msss','CpG methyltransferase M.SssI, 20 U',K.CATALYST);d=g.input('mspi','MspI, 100 U',K.CATALYST);sam=g.input('sam','S-adenosylmethionine methyl donor, 1 µL of 8 mM',K.MOLECULAR);buf=g.input('digest_buffer','42 µL cfDNA in 50 µL with 1× rCutSmart; 37 °C for 1 h',K.CONDITION)
    cut=g.product('methyl_digest_product','Source MspI-cut CpG-methylated cfDNA classes with incompletely processed molecules; no quantitative protection/completion assumed',K.MOLECULAR,state=mspi_end_scene())
    g.react('methyl_digest','Methylate CpGs and cut MspI sites in one reaction',S.CHEMICAL_CONVERSION,((x,R.TEMPLATE),(m,R.CATALYST),(d,R.CATALYST),(sam,R.STRUCTURAL),(buf,R.CONDITION)),(cut,));x=cut
    clean('methyl_clean','Recover the cut DNA on AMPure beads',state=cut.state,condition='150 µL AMPure XP, two 200 µL 70% ethanol washes, 41 µL elution')
    split('ligation_aliquot','Transfer 40.5 µL of the eluate to ligation','Untransferred 0.5 µL eluate; fate unassigned',
          state=x.state)
    # Ready adapter stocks are inventories; full folded/annealed junction geometry is unassembled.
    h=stock('hairpin','Source Appendix biotin hairpin');ya=stock('y_top','Source methylated Y top');yb=stock('y_bottom','Source methylated Y bottom')
    hc=g.input('hairpin_condition','Source annealed hairpin stock8ngul,1ulselected; fullstock folding geometryunassembled',K.CONDITION);yc=g.input('y_condition','Source annealed Yadapter4ngul,1ulselected; exact duplex/stoichiometryunassembled',K.CONDITION)
    hairpin=g.product('hairpin_ready','Source hairpin stock; computed local9bpstem/5primeCG interface, same stock rather than newaddition',K.ADAPTER,state=hairpin_end_scene(),chemical_state=hairpin_fold());yready=g.product('y_ready','Source preannealed Yadapter with computed terminalstem/5primeCG; same stock rather than newfree-strand addition',K.ADAPTER,state=y_end_scene())
    g.react('hairpin_prepare','INFERRED — fold the biotin hairpin adapter',S.FOLDING,((h,R.TEMPLATE),(hc,R.CONDITION)),(hairpin,))
    g.react('y_prepare','Anneal the two Y-adapter strands',S.HYBRIDIZATION,((ya,R.TEMPLATE),(yb,R.STRUCTURAL),(yc,R.CONDITION)),(yready,))
    e=g.input('ligase','T4 DNA ligase, 2 µL of 2,000 U/µL (Appendix)',K.CATALYST);cond=g.input('ligation_condition','50 µL with 1× rCutSmart and 1 mM ATP; 20 °C for 30 min, then 65 °C for 10 min (Appendix)',K.CONDITION)
    lig=g.product('ligate_product','Source hairpin/Yadapter-ligated original-Watson/Crick cfDNA classes, adapterdimers and unligated molecules; no idealproduct yield',K.MOLECULAR)
    geometry = AdapterLigationGeometry.known(
        'cohesive', x.state, hairpin.state, yready.state,
        statement='The selected MspI 5′ CG end is compatible with the computed hairpin and Y-adapter '
                  '5′ CG ends. Occupied junctions and complete sealed cfDNA products remain open.')
    g.react('ligate','Ligate the hairpin and Y adapters to the MspI ends',S.LIGATION,((x,R.TEMPLATE),(hairpin,R.STRUCTURAL),(yready,R.STRUCTURAL),(e,R.CATALYST),(cond,R.CONDITION)),(lig,),geometry=geometry);x=lig
    op('noti','Cut adapter dimers at reconstituted NotI sites',S.DIGESTION,'NotI, 20 U (NEB R3189)',condition='Added to the 50 µL ligation; 37 °C for 15 min',product='Source cut/uncut adapter-dimer and intendedproduct classes; digestion is not physical dimer disappearance')
    clean('noti_clean','Recover the DNA on AMPure beads',condition='150 µL AMPure XP, two 200 µL ethanol washes, 40 µL elution')
    beads=g.input('streptavidin','MyOne Streptavidin C1 beads, about 10 µL, washed three times and resuspended in 40 µL 2× wash buffer',K.SELECTION)
    bound=g.product('captured','Source bead-associated biotin-bearing DNA/reagents with possible nonspecific/unligated companions',K.MOLECULAR);unbound=g.product('capture_unbound','Physical noncaptured supernatant',K.WASTE)
    cc=g.input('capture_condition','40 µL DNA with 40 µL bead suspension; room temperature for 15 min, then magnet for 2–3 min',K.CONDITION)
    g.react('capture','Capture hairpin-ligated DNA on streptavidin beads',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION),(cc,R.CONDITION)),(bound,unbound));g.discard(unbound,'Appendix explicitly removes/discards capture supernatant; specificity not idealized.');x=bound
    clean('capture_wash','Wash the beads',condition='Three 200 µL washes with 1× wash buffer')
    release_source = 'Published MASD-seq supplementary protocol, Part I §4, item 5'
    elcond = g.input('formamide', '20 µL Appendix formamide/EDTA elution buffer',
                     K.CONDITION, source=release_source)
    elution_hold = g.input('formamide_incubation', 'Five-minute elution at 65 °C',
                           K.CONDITION, source=release_source)
    eluted_mix = g.product('formamide_mixture', 'Released DNA in the bead-containing mixture',
                           K.MOLECULAR)
    g.react('elute_from_capture', 'Release captured DNA in the formamide mixture',
            S.EXTRACTION, ((x, R.TEMPLATE), (elcond, R.CONDITION), (elution_hold, R.CONDITION)),
            (eluted_mix,), changes_molecule=False, source=release_source)
    magnet = g.input('elution_magnet', 'Magnetic separation after the elution hold',
                     K.SELECTION, source=release_source)
    released = g.product('formamide_eluate', 'Transferred DNA-containing supernatant',
                         K.MOLECULAR)
    spent = g.product('spent_beads', 'Source co-separated beads and residual material', K.MOLECULAR)
    g.react('release', 'Transfer the eluate after magnetic separation', S.CLEANUP,
            ((eluted_mix, R.TEMPLATE), (magnet, R.SELECTION)), (released, spent),
            source=release_source, changes_molecule=False)
    g.mark_terminal(Terminal(spent.id, Disposition.UNRESOLVED, 'The bead fraction remains outside the retained eluate.'))
    g.declare_reviewed_scope((elcond.id, elution_hold.id, 'elute_from_capture', magnet.id, 'release'),
                             release_source)
    x = released
    clean('release_clean','Recover the released DNA on AMPure beads',condition='60 µL AMPure XP, 28 µL water elution')
    split('oxidation_aliquot','Transfer 27 µL of the eluate to oxidation','Untransferred 1 µL eluate; fate unassigned')
    op('protect','Oxidize and protect methylated cytosines',S.CHEMICAL_CONVERSION,'NEBNext EM-seq E7125 oxidation reagents: buffer 5 µL, S 1 µL, reagent 1 µL, enzyme 1 10 µL, enzyme 2 1 µL',condition='45 µL mixture plus 5 µL freshly diluted 1:1000 Fe(II) active reagent; 37 °C for 1 h',product='Source protectedoxidized5mCpG/5hmCpG derivatives and residualunconvertedDNA; no preserved endogenous methylation measurementclaim')
    op('protect_stop','Stop the oxidation reaction',S.QUENCHING,'EM-seq Stop Reagent, 1 µL','Stopped protection mixture',condition='37 °C for 30 min')
    clean('protect_clean','Recover the protected DNA on AMPure beads',condition='150 µL AMPure XP, 54 µL elution')
    split('deam_aliquot','Transfer 53.55 µL of the eluate to deamination','Untransferred 0.45 µL eluate; fate unassigned')
    ap=g.input('apobec','DEA enzyme mix (APOBEC3A), 1 µL',K.CATALYST);uv=g.input('uvrd','UvrD helicase (NEB M1202S), 2.5 µL; 50 ng in the main Methods',K.CATALYST);dc=g.input('deam_condition','70 µL with 7 µL DEA reaction buffer, 0.7 µL BSA, 1.75 µL 100 mM ATP and 3.5 µL 100 mM MgCl₂; 37 °C for 90 min, no separate denaturation (Appendix)',K.CONDITION)
    p7_copy, p5_copy = initiating_copies()
    native = p7_copy.template
    native_scene = molecule(native.name, tuple(native))
    deam=g.product('deam_product','Helicase-separated arms remain hairpin-linked; completed example shown',
                   K.MOLECULAR,state=native_scene,source=PCR_SOURCE)
    g.react('deam','Separate the strands with UvrD and deaminate unprotected cytosines',
            S.CHEMICAL_CONVERSION,((x,R.TEMPLATE),(ap,R.CATALYST),(uv,R.CATALYST),(dc,R.CONDITION)),(deam,));x=deam
    clean('deam_clean','Recover the converted DNA on AMPure beads',state=native_scene,condition='210 µL AMPure XP, 23.5 µL elution')
    split('pcr_aliquot','Transfer 22.5 µL of the eluate to PCR','Untransferred 1 µL eluate; fate unassigned',
          state=native_scene,chemical_state=native)
    forward=g.input('pcr_oligo_0','Source Appendix UDI forward',K.OLIGO,
                    state=p5_copy.primer,source=PCR_SOURCE)
    reverse=g.input('pcr_oligo_1','Source Appendix UDI reverse',K.OLIGO,
                    state=p7_copy.primer,source=PCR_SOURCE)
    enzyme=g.input('pcr_stock','KAPA HiFi HotStart Uracil+ ReadyMix, KK2802',K.CATALYST,source=PCR_SOURCE)
    first=p7_copy.product("P7-indexed first daughter")
    first_copy=g.product('pcr_first_copy',first.name,K.MOLECULAR,
                         state=molecule(first.name,tuple(first)),chemical_state=first,source=PCR_SOURCE)
    retained_native=g.product('pcr_native_template','native biotin-bearing template retained in PCR',
                              K.MOLECULAR,state=native_scene,source=PCR_SOURCE)
    g.react('first_p7_extension','INFERRED — initial reverse UDI extension within indexing PCR',S.EXTENSION,
            ((x,R.TEMPLATE),(reverse,R.STRUCTURAL),(enzyme,R.CATALYST)),(first_copy,retained_native),
            geometry=p7_copy,source=PCR_SOURCE)
    second=p5_copy.product("P5/P7-indexed daughter")
    indexed=g.product('pcr_second_copy',second.name,K.MOLECULAR,
                      state=molecule(second.name,tuple(second)),chemical_state=second,source=PCR_SOURCE)
    retained_first=g.product('pcr_first_copy_retained','P7-indexed first daughter retained in PCR',
                             K.MOLECULAR,state=first_copy.state,source=PCR_SOURCE)
    g.react('first_p5_extension','INFERRED — forward UDI extension within the same indexing PCR',S.EXTENSION,
            ((first_copy,R.TEMPLATE),(forward,R.STRUCTURAL),(enzyme,R.CATALYST)),(indexed,retained_first),
            geometry=p5_copy,source=PCR_SOURCE)
    mature=g.product('pcr_product','Amplified DNA copies of both original arms joined through the hairpin',
                     K.MOLECULAR,state=Scene.duplex(tuple(second),
                         unpaired=tuple(part.name + "'" for part in second if part.is_role_token())),
                     source=PCR_SOURCE)
    g.react('pcr','Continue the same indexing PCR (14 cycles total)',S.PCR,
            ((indexed,R.TEMPLATE),(retained_native,R.TEMPLATE),(retained_first,R.TEMPLATE),
             (forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),(enzyme,R.CATALYST)),(mature,),
            geometry=PCRGeometry.exact(
                second,
                PCRPrimer("UDI forward",p5_copy.primer.top(),len(TRUSEQ_READ1)),
                PCRPrimer("UDI reverse",p7_copy.primer.top(),len(NEBNEXT_ARM_READ2)),
                statement="Both complete primer cores now face inward on the representative indexed copies.",
                amplicon_id="pcr_product"),source=PCR_SOURCE)
    x=mature
    clean('pcr_clean','Recover the library on AMPure beads',state=mature.state,condition='60 µL AMPure XP (1.2×), 25 µL elution')
    qc_source = 'Published MASD-seq supplementary protocol, Part I §7, items 1–2'
    quant_sample = g.product('qubit_aliquot', 'Library aliquot for concentration measurement', K.QC)
    size_sample = g.product('size_aliquot', 'Library aliquot for fragment-size assessment', K.QC)
    retained = g.product('final_qc_used', 'Library preparation retained for sequencing',
                         K.MOLECULAR, state=x.state)
    g.react('final_qc', 'Allocate independent analytical aliquots and retain the library',
            S.SPLIT, ((x, R.TEMPLATE),), (quant_sample, size_sample, retained),
            changes_molecule=False, source=qc_source)
    for key, sample, method, result in (
        ('qubit', quant_sample, 'Qubit 4 dsDNA HS assay', 'Measured DNA concentration'),
        ('fragment_size', size_sample, 'Fragment analyzer', 'Measured fragment-size profile'),
    ):
        instrument = g.input(key + '_instrument', method, K.CONDITION, source=qc_source)
        measured = g.product(key + '_measured', result, K.QC)
        g.react(key + '_measure', result, S.GENERIC,
                ((sample, R.TEMPLATE), (instrument, R.CONDITION)), (measured,),
                changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Analytical material outside the sequenced library.'))
    x = retained
    library=g.product('library','Source sequencing preparation with selected amplified duplex',K.LIBRARY,state=x.state)
    run_source = 'Published PMC13658776 Methods line 300, cfDNA sequencing'
    instrument = g.input('novaseq_x_plus', 'Illumina NovaSeq X Plus',
                         K.CONDITION, source=run_source)
    g.react('loading', 'Submit the retained cfDNA library to the NovaSeq X Plus',
            S.GENERIC, ((x, R.TEMPLATE), (instrument, R.CONDITION)), (library,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, 'loading', library.id), run_source)
    g.declare_reviewed_scope(
        ('hairpin', 'y_top', 'y_bottom', 'ligate', 'capture', 'streptavidin',
         'capture_condition', 'deam', 'apobec', 'uvrd', 'deam_condition',
         'first_p7_extension', 'first_p5_extension', 'pcr_oligo_0', 'pcr_oligo_1',
         'pcr_stock', 'pcr', 'pcr_clean', 'pcr_clean_condition'),
        'Published MASD-seq Methods lines 298–300, Appendix Part I §§ 3–6 and Table EV1 '
        'adapter orders. Native junctions and local initiating-copy occupancy remain open.',
    )
    appendix = 'Published MASD-seq Appendix Part I'
    for ids, where in (
        (('input',), 'Part I, Sample Collection and Plasma Processing, step 3, and §1 Materials'),
        (('msss', 'mspi', 'sam', 'digest_buffer', 'methyl_digest', 'methyl_clean',
          'methyl_clean_condition'), '§1, M.SssI Methylation and MspI Digestion, steps 1–4'),
        (('ligation_aliquot', 'hairpin_prepare', 'hairpin_condition', 'y_prepare', 'y_condition',
          'ligase', 'ligation_condition'), '§2, Hairpin and Y-adapter Ligation, Materials and steps 1–4'),
        (('noti', 'noti_stock', 'noti_condition', 'noti_clean', 'noti_clean_condition'),
         '§3, NotI Digestion to Remove Adapter-Dimer Products, steps 2–4'),
        (('capture_wash', 'capture_wash_condition', 'release_clean', 'release_clean_condition'),
         '§4, Streptavidin Magnetic Bead Selection, steps 4 and 6'),
        (('oxidation_aliquot', 'protect', 'protect_stock', 'protect_condition', 'protect_stop',
          'protect_stop_stock', 'protect_stop_condition', 'protect_clean', 'protect_clean_condition'),
         '§5 Procedure A, Oxidation/Protection Step, steps 1–9'),
        (('deam_aliquot', 'deam_clean', 'deam_clean_condition'),
         '§5 Procedure B, Cytosines Deamination Step, steps 1 and 5'),
        (('pcr_aliquot',), '§6, PCR Amplification, step 1'),
        (('final_qc', 'qubit_instrument', 'qubit_measure', 'fragment_size_instrument',
          'fragment_size_measure'), '§7, Library Quality Control and Sequencing, items 1–2'),
    ):
        g.declare_reviewed_scope(ids, f'{appendix} {where}')
    g.sequence(library,SequencingPlan(
        library=second, primers=(READ1_PRIMER, sp.TRUSEQ['I1'], sp.TRUSEQ['I2'], READ2_PRIMER),
        acquired_roles=('Read 1', 'Read 2'),
        unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        limitation=READOUT,
    ))
    g.add_source_item(SourceItem('pending',DEFERRED,'Selected source scope only; incomplete linked-source/whole molecular review, no accepted absence claim.'))
    g.cover_source_item(SourceCoverage(
        'pending', 'modelled', 'library',
        'Reviewed 2026-12-20: published Methods (main 90–100, 296–312), Appendix Part I '
        'Sample Collection and §§1–7 and Table EV1. The delegated five-letter seq protocol '
        '(Füllgrabe et al. 2023, PMC10567558 Methods, five-letter seq library preparation) '
        'was checked for the UvrD-assisted deamination. Its MgCl₂ and ATP amounts match the '
        'Appendix. The main/Appendix differences are declared as source discrepancies. '
        'The EM-seq E7125 module is standard vendor chemistry, named as the study states.'))
    for target, title, claims, choice, evidence, uncertainty in DISCREPANCIES:
        g.annotate(SourceDiscrepancy(target, title, tuple(SourceClaim(*c) for c in claims),
                                     choice, evidence, uncertainty))
    return g

PAGE_FILE = 'masd-seq.html'


def render_page():
    from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
    from page import head
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, render_annotations

    graph = protocol_graph().require_publishable()
    title = 'MASD-seq — hairpin-linked cfDNA library'
    start = graph.materials['deam_product']
    route = Workflow(MolecularState('Deaminated cfDNA arms connected by the biotin hairpin',
                                    tuple(start.state.rows())), track_graph=False)
    for key, label, caption in (
        ('pcr_first_copy', 'Copy both linked cfDNA arms from the first indexing primer',
         'An inferred first daughter retains the joined original-strand intervals. '
         'The daughter places A opposite each template U. The final duplex has T at these positions '
         'on the strand in the original orientation.'),
        ('pcr_second_copy', 'Copy the first daughter and add the other indexed end',
         'The inferred copy carries both P5 and P7 ends. Both arms still belong to one molecular record.'),
        ('pcr_product', 'Amplify both linked arms between the indexed ends',
         'Later cycles copy the indexed daughters. Each copy keeps both original arms joined through the hairpin sequence.'),
    ):
        output = graph.materials[key]
        route.react(label, output.state.rows(), name=label, note=caption)
    readout = SequencingReadout(
        'library',
        caption='INFERRED — representative indexed copy of one hairpin-linked cfDNA duplex',
        note='Both reads enter the cfDNA arms from opposite ends of the same copy. '
             'Alignment of the read pair reconstructs the original Watson and Crick arms '
             'joined through the hairpin, so the two strands can correct each other. '
             'The copy carries two 8-base sample indexes on its UDI primer tails.')
    return '\n'.join((
        head(title),
        '<main class="wrap" data-protocol-complete="true"><h1>' + title + '</h1>',
        '<p><a href="01_masd-seq.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p>MASD-seq joins the two strands of each plasma cfDNA fragment through a biotin '
        'hairpin adapter. After enzymatic methyl conversion, each library copy carries both '
        'original strands, so single-duplex reads can correct errors on either strand.</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From the hairpin-linked template to the indexed library</h2>',
        '<p>Digestion and CpG methylation precede adapter ligation. Selection retains '
        'library carrying the biotin hairpin, which keeps the original arms connected during '
        'strand separation and deamination.</p>',
        workflow_panel(route),
        '<details><summary>Full cfDNA preparation from MspI digestion to loading</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        readout.render(graph),
        '</main>',
    ))


# Whole source ordering is independently tested without collapsing D(A/G/T) into N.
SOURCE_OLIGO_EXCEPTIONS={'hairpin':'Appendixp15line208 and originalTableEV1B6 give identical complete phosphorylated D4/IntBiotindT/D4 hairpin; model retains D baseclasses and all fixed bases/modifications. Textguard collapses placeholderD toN and cannot match its internal-biotindT shorthand. Local whole rawordering normalization and position fixtures remain mandatory.'}
def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Fold candidate geometry inferred by default',all(seg.inferred for strand in hairpin_end_scene().strands.values()for seg in strand.segs),True)
    c('Known local cohesive interface retained',g.steps['ligate'].geometry.kind,'cohesive')
    c('Whole hairpin D classes preserved in computed fold',hairpin_fold()['sequence'],''.join(x.top for x in scene('Source Appendix biotin hairpin').strands['oligo'].segs))
    c('Concurrent digest/methylation single sourceaddition',[(i.material,i.role)for i in g.steps['methyl_digest'].inputs if i.role==R.CATALYST],[('msss',R.CATALYST),('mspi',R.CATALYST)])
    c('No endrepair imposed on MASD branch',any(st.kind==S.END_REPAIR for st in g.steps.values()),False)
    c('Ligation uses produced adapterstocks',[i.material for i in g.steps['ligate'].inputs if i.role==R.STRUCTURAL],['hairpin_ready','y_ready'])
    c('NotI before physical cleanup',g.steps['noti_clean'].inputs[0].material,'noti_product')
    c('Capture nonbound fraction explicitly discarded',g.terminals['capture_unbound'].disposition,Disposition.DISCARD)
    c('Formamide-separated beads not silently consumed',g.terminals['spent_beads'].disposition,Disposition.UNRESOLVED)
    c('Protection before UvrD/APOBEC',g.steps['deam_aliquot'].inputs[0].material,'protect_clean_kept')
    c('No standalone thermaldenaturation step',any(st.kind==S.THERMAL_TREATMENT for st in g.steps.values()),False)
    c('Deamination is simultaneous enzymeaddition',[i.material for i in g.steps['deam'].inputs if i.role==R.CATALYST],['apobec','uvrd'])
    c('Actual PCR aliquot remainder retained',g.terminals['pcr_aliquot_rest'].disposition,Disposition.UNRESOLVED)
    reverse_copy = g.steps['first_p7_extension'].geometry
    start, end = reverse_copy.site()
    c("Initial reverse UDI retains exactly the printed Y-bottom overlap",
      reverse_copy.template.top()[start:end], NEBNEXT_ARM_READ2)
    forward_copy = g.steps['first_p5_extension'].geometry
    start, end = forward_copy.site()
    c("Initial forward UDI binds the copied Y-top arm",
      forward_copy.template.top()[start:end], revcomp(TRUSEQ_READ1))
    c('Source full UDIforward pattern',''.join(x.top for x in scene('Source Appendix UDI forward').strands['oligo'].segs),'AATGATACGGCGACCACCGAGATCTACAC'+'N'*8+'ACACTCTTTCCCTACACGACGCTCTTCCGATCT')
    c('Source full UDIreverse pattern',''.join(x.top for x in scene('Source Appendix UDI reverse').strands['oligo'].segs),'CAAGCAGAAGACGGCATACGAGAT'+'N'*8+'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC')
    c('D windows retain source baseclasses',[s.top for s in scene('Source Appendix biotin hairpin').strands['oligo'].segs if s.placeholder],['DDDD','DDDD'])
    c('Source hairpin5P retained',chemistry('Source Appendix biotin hairpin')['five_prime'],'P')
    src=Source(sources_root()/Path(__file__).resolve().parents[1].name/'s44321-026-00509-2_supp_44321_2026_509_MOESM1_ESM.pdf.txt','PublishedAppendixp15line208/doi10.1038/s44321-026-00509-2')
    if have(c,src,label='original wholemodifiedhairpin'):
        c('Raw complete modifiedordering in original',HP_RAW in src.path.read_text(),True)
        normalized=HP_RAW.removeprefix("5'-p-").removesuffix("-3'").replace('/Int Biotin dT/','T')
        c('Whole modifiedhairpin source transcription',''.join(s.top for s in scene('Source Appendix biotin hairpin').strands['oligo'].segs),normalized)
        c('Source biotinposition after D4',chemistry('Source Appendix biotin hairpin')['internal_biotin_dT'],normalized.index('DDDD')+4)
    c('Graph is publishable', g.publication_problems(), [])
    c('Standard read contacts land on the library',
      sp.verify(g.sequencing['library'].library, (READ1_PRIMER, READ2_PRIMER),
                required_roles=('Read 1', 'Read 2')), [])
    c.report()
if __name__=='__main__':selftest()
