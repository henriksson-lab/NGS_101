"""MPX source-qualified selected preparation, with explicit molecular limits."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem,SourceCoverage, SequencingPlan, Terminal, Disposition
from chemdraw import (Scene,Segment,Construct,MolecularState,Workflow,workflow_panel,
                     revcomp,feature)
from protocol_model import role,closed_circle
from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2
from adapter_ligation import AdapterLigationGeometry
from circular import CircularizationGeometry
from pcr import PCRGeometry, PrimerExtension
import seqprimers as sp
TITLE='Molecular Pixelation selected main-article route'
AUTHORITY='PublishedPMC11166577 main85/183–239 and SI MOESM1 Steps1–4/Appendix1. Third original MOESM3 administrative header only; chemistry unused. Capped pass, not a complete source audit.'
READOUT = ("The paper's matched unstimulated PBMC dataset confirms both mate layouts and "
           "two eight-cycle index reads on NextSeq 2000. Sample01 is represented. "
           "The reagent orders and observed read entry support the inferred sequencing "
           "contacts. The deposited i5 header sequence is known but its orientation on "
           "the ordered PCR oligo remains open.")
READ_REFERENCE = 'https://software.pixelgen.com/datasets/1k-human-pbmcs-v1.0-immunology-I/#sequencing'
RUN_INDEXES = {'Sample01': ('TACAGACT', 'CCTACTGA'),
               'Sample02': ('AGATACGG', 'AGAACGAG')}
REFERENCE_MATES = {
    'Read 1': 'UPI-B, then 19 bases of BS2',
    'Read 2': 'Protein barcode, UMI, BS1, UPI-A, then 13 bases from the opposite end of BS2',
    'Index 1 (i7)': 'Sample index. Sample01 consistently reports TACAGACT.',
    'Index 2 (i5)': 'Sample index. Sample01 reports CCTACTGA in its FASTQ header.',
}
SOURCE_DIFFERENCES = ('The main article specifies 30 min antibody staining, 15,000 cells and '
                      '30 min USER treatment. Supplementary Protocol Steps 2–3 specify 45 min, '
                      '20,000 cells and 15 min, respectively. The workflow follows the main article '
                      'and uses the separately documented cleanup allocation from Step 4.')

def unknown_state():
    sc=Scene();sc.strand('unassembled',[Segment('unassembled','[source-known operation; molecular geometry unassembled]',placeholder=True)]);return sc

# Literal curator-reviewed selected published preparation, not graph enumeration.
REVIEWED_INPUTS = '''cells fix_stock fix_wash_buffer block_stock block_wash_buffer aocs stain_buffer aoc_wash_buffer secondary_stock secondary_wash_buffer
 a_template a_padlock a_ligase a_ex a_rca_mix a_sap b_template b_padlock b_ligase b_ex b_rca_mix b_sap
 a_hyb_buffer a_gfp a_hyb_wash_buffer a_gap_fill_ligate_stock a_gap_wash_buffer user_stock user_wash_buffer
 b_hyb_buffer b_gfp b_hyb_wash_buffer b_gap_fill_ligate_stock b_gap_wash_buffer lambda_stock pcr_stock pcr_oligo_0 pcr_oligo_1 ampure1_beads ampure1_wash ampure1_te ampure2_beads ampure2_wash ampure2_te phix loading_buffer'''.split()
REVIEWED_OPERATIONS = '''fix fix_wash block block_wash stain aoc_wash secondary secondary_wash a_circle a_exonuclease a_circle_aliquot a_rca_components a_rca a_rsap a_pixel_aliquot b_circle b_exonuclease b_circle_aliquot b_rca_components b_rca b_rsap b_pixel_aliquot pixelation_input a_hybridize a_hyb_wash a_gap_fill_ligate_components a_gap_fill a_gap_fill_ligate a_gap_wash user user_wash b_hybridize b_hyb_wash b_gap_fill_ligate_components b_gap_fill b_gap_fill_ligate b_gap_wash cell_count ex_input lambda pcr_components pcr cleanup_input ampure1 ampure1_elute ampure2 ampure2_elute qubit dilute interface library'''.split()

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('cells','Source cell suspension in PBS, selected fixed-cell assay; no capping/rituximab/uropod perturbation silently imposed',K.BIOLOGICAL,primary=True)
    def op(key,label,kind,stock,product,oligos=(),*,state=None):
        nonlocal x
        enzymatic=kind in {S.DIGESTION,S.CIRCULARIZATION,S.LIGATION,S.EXTENSION,S.PCR,S.MAGIC}
        reagent=g.input(key+'_stock',stock,K.MOLECULAR if key=='pcr' else K.CATALYST if enzymatic else (K.MOLECULAR if kind==S.BINDING else K.CONDITION))
        inputs=[(x,R.TEMPLATE)]
        if key=='pcr':
            enzyme=g.product(key+'_enzyme','Q5 HotStart HiFi polymerase component of the actual master mix',K.CATALYST)
            nts=g.product(key+'_nts','Co-present Q5 master mix dNTP substrates; source concentration unassigned',K.MOLECULAR)
            buffer=g.product(key+'_buffer','Co-present source reaction buffer component',K.CONDITION)
            inputs.extend(((enzyme,R.CATALYST),(nts,R.STRUCTURAL),(buffer,R.CONDITION)))
            g.react(key+'_components','Co-present source supply functions; packaging and stock count unassigned, no physical separation or extra doses',
                    S.GENERIC,((reagent,R.TEMPLATE),),(enzyme,nts,buffer),changes_molecule=False)
        else:
            inputs.append((reagent,R.CATALYST if enzymatic else (R.STRUCTURAL if kind==S.BINDING else R.CONDITION)))
        for i, name in enumerate(oligos):
            ordering = PCR_ORDERS.get(name)
            oligo = g.input(key+'_oligo_'+str(i), name, K.OLIGO,
                            state=pcr_primers()[i] if ordering else None,
                            chemical_state={'source_ordering': ordering} if ordering else None)
            inputs.append((oligo, R.STRUCTURAL))
        kw={}
        if kind==S.MAGIC:kw['reason']='Source chemistry positive; precise combined substrate/product relation unassembled.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if kind==S.PCR:kw['geometry']=PCRGeometry.unavailable(
            x.state if x.state is not None else unknown_state(),
            reason='The incoming reporter is single-stranded. The reverse primer can copy it; '
                   'the forward primer then binds the resulting opposite strand. '
                   'The library represents this successive-copy route.')
        out=g.product(key+'_product',product,K.MOLECULAR,state=state)
        g.react(key,label,kind,inputs,(out,),**kw);x=out
    def wash(key,label):
        nonlocal x
        c=g.input(key+'_buffer',label,K.CONDITION)
        out=g.product(key+'_kept','Physically retained cell-associated preparation, recovery/carryover unquantified',
                      K.MOLECULAR,state=x.state)
        w=g.product(key+'_waste','Actual removed supernatants/washes, content not perfectly assigned',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(out,w));g.discard(w,'Physical source workup; not complete molecular selectivity.');x=out
    def aliquot(key,label,remainder):
        nonlocal x
        out=g.product(key+'_used',label,K.MOLECULAR,state=x.state);rest=g.product(key+'_rest',remainder,K.MOLECULAR,state=x.state)
        g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(out,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Source stock remaining outside selected reaction.'));x=out
    def qc(key,label):
        nonlocal x
        out=g.product(key+'_kept','Production stock after independent analytical allocation',
                      K.MOLECULAR,state=x.state);q=g.product(key+'_qc',label,K.QC,state=x.state)
        g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(out,q));g.mark_terminal(Terminal(q.id,Disposition.QC,'Actual source analytical allocation not returned to production.'));x=out
    op('fix','Main1percentPFA/PBS15minRT',S.CROSS_LINKING,'SourcePFA','Sourcefixedcells; exactcrosslinksunassembled')
    wash('fix_wash','MainonePBSwash')
    op('block','Mainblocking/quenching15min4C',S.QUENCHING,'1percentFBS/.1percentBSA/1mgmlssDNA/50ugmlhumanIgG/125mMglycine/4mMEDTA/.04percentProClin300/PBS','Sourceblockedfixedcell preparation')
    wash('block_wash','MainPBSwash')
    aocs=g.input('aocs','Source preconjugated validated antibody-oligo cocktail,80AOCs each5ugml; complete chemical orderings and DBCO-azide coupling unassembled',K.MOLECULAR)
    stain=g.input('stain_buffer','Main.2percentBSA/2mMEDTA/PBS;50ul30min4C',K.CONDITION);stained=g.product('stained','Sourcecell-boundAOCs plusunboundAOCs; no perfect binding/specificity assertion',K.MOLECULAR)
    g.react('stain','Main30min AOC binding; SI45min alternative not substituted',S.BINDING,((x,R.TEMPLATE),(aocs,R.STRUCTURAL),(stain,R.CONDITION)),(stained,));x=stained
    wash('aoc_wash','Mainthreewashes50mMNaCl/1mMEDTA/20mMTrispH8')
    op('secondary','Main20ugmlsecondaryantibody/.2percentBSA/2mMEDTA/PBS30min37C',S.BINDING,'Source secondary antibody','Stabilizedcell-boundAOCs; upstream conjugate geometry unassembled')
    wash('secondary_wash','Main two wash-buffer washes')
    # Pixel preparation is an independent reagent branch; intact cells are not circularized.
    pixels=[]
    for letter,ntps in [('a','Source0.75mM dAUGC or dNTPs; exact per-pixel formulation unassigned'),('b','Source0.75mM dAUGC or dNTPs; exact per-pixel formulation unassigned')]:
        pixel = letter.upper()
        parts = pixel_parts(pixel)
        _, _, splint, _ = PIXEL_ORDERS[pixel]
        template = g.input(letter+'_template', '5′-phosphorylated Pix_PL with variable UPI',
                           K.OLIGO, state=Construct(parts, name=pixel+' Pix_PL'))
        pad = g.input(letter+'_padlock', 'Pix_PLT closure splint',
                      K.OLIGO, state=Construct([Segment('Pix_PLT', splint)]))
        lig=g.input(letter+'_ligase','Source400UT4ligase/1mMATP/33mMTrisAc7.9/10mMMgAc/66mMKAc/.1percentTween20/1mMDTT50ul37C30min→75C10min',K.CATALYST)
        circle = g.product(letter+'_circle_mix',
                           'Closed pixel-template class and co-carried linear material',
                           K.MOLECULAR, state=pixel_rows(pixel, 'circle'))
        pixel_closure_scene(pixel)
        g.react(letter+'_circle', 'Seal the aligned pixel-template ends', S.CIRCULARIZATION,
                ((template, R.TEMPLATE), (pad, R.STRUCTURAL), (lig, R.CATALYST)),
                (circle,), geometry=CircularizationGeometry.known(
                    'splinted single-strand ligation',
                    statement='Table S5 Pix_PLT pairs to both ends of phosphorylated Pix_PL.'))
        ex=g.input(letter+'_ex','SourceExoI10U/ExoIII20U37C30min→85C20min',K.CATALYST);dig=g.product(letter+'_ex_product','Source circle-enriched mixture including digested linear DNA and reaction companions',K.MOLECULAR)
        g.react(letter+'_exonuclease','Sourcetemplate exonuclease treatment, not physical cleanup',S.DIGESTION,((circle,R.TEMPLATE),(ex,R.CATALYST)),(dig,))
        used_circle=g.product(letter+'_circle_used','Sourcecircle-preparationaliquotgivingfinal5nMtemplatein75ulRCA; actualvolume/yieldunassigned',K.MOLECULAR)
        circle_rest=g.product(letter+'_circle_rest','Untransferred50ulcircle-preparationstock; exactremainingvolume/fateunassigned',K.MOLECULAR)
        g.react(letter+'_circle_aliquot','SourcecirclepreparationstockallocatedtoRCA; noassumedquantitativeyield',S.SPLIT,((dig,R.TEMPLATE),),(used_circle,circle_rest));g.mark_terminal(Terminal(circle_rest.id,Disposition.UNRESOLVED,'Circlepreparationnotimplicitlyconsumedinfull.'))
        rcac=g.input(letter+'_rca_mix','Source aggregate RCA supplies: phi29 7.5U/'+ntps+'/75ul; packaging and stock count unassigned',K.MOLECULAR)
        enzyme=g.product(letter+'_rca_enzyme','Phi29 component of the same source RCA supplies',K.CATALYST)
        nts=g.product(letter+'_rca_nts',ntps+'; nucleotide substrates of the same source RCA supplies',K.MOLECULAR)
        buffer=g.product(letter+'_rca_buffer','Same source RCA buffer as template preparation; no fresh inferred formulation',K.CONDITION)
        g.react(letter+'_rca_components','Co-present RCA supply functions; no extra phi29/nucleotide doses or physical separation',S.GENERIC,((rcac,R.TEMPLATE),),(enzyme,nts,buffer),changes_molecule=False)
        rca=g.product(letter+'_rca_product','Source RCA DNA-pixel preparation; repeats/neighborhood UPIs known conceptually, exact copies/ends unassembled',K.MOLECULAR)
        g.react(letter+'_rca','SourceRCA pixel production37C4min→65C10min',S.EXTENSION,((used_circle,R.TEMPLATE),(enzyme,R.CATALYST),(nts,R.STRUCTURAL),(buffer,R.CONDITION)),(rca,))
        sap=g.input(letter+'_sap','SourcerSAP1U37C20min→65C5min',K.CATALYST);ready=g.product(letter+'_ready','Sourcepixelreagentmixture afterfree-nucleotide inactivation; not purified DNA alone',K.MOLECULAR)
        g.react(letter+'_rsap','SourcerSAPfree-nucleotide inactivation',S.DEPHOSPHORYLATION,((rca,R.TEMPLATE),(sap,R.CATALYST)),(ready,))
        used_pixel=g.product(letter+'_pixel_used','Sourcepixelstockaliquotgiving1nMfinalin50ulhybridization; exacttransfer/yieldunassigned',K.MOLECULAR)
        pixel_rest=g.product(letter+'_pixel_rest','Untransferred75ulRCA-derivedpixelstockafterrSAP; exactremainingvolume/fateunassigned',K.MOLECULAR)
        g.react(letter+'_pixel_aliquot','Sourcepixelstockallocatedtohybridization; noentire-stockconsumption',S.SPLIT,((ready,R.TEMPLATE),),(used_pixel,pixel_rest));g.mark_terminal(Terminal(pixel_rest.id,Disposition.UNRESOLVED,'Remainingpixelstockoutsidechosenassay.'));pixels.append(used_pixel)
    aliquot('pixelation_input','Main15000stainedcells selectedfor50ulpixelation','Other stained cells/stock outside selected pixelation; exact count unassigned')
    for letter,pixel in zip(('a','b'),pixels):
        hyb=g.input(letter+'_hyb_buffer','Main50ul:1nMpixels/2uM'+letter.upper()+'-GFP/1ugulshearedsalmonDNA/300mMNaCl/15mMMgCl2/20mMTris8/.05percentTween20;55C15min',K.CONDITION)
        head, contact, _ = gap_parts(letter.upper())
        primer=g.input(letter+'_gfp',letter.upper()+'-GFP oligo from Table S5',K.OLIGO,
                       state=Construct([*head, contact]),
                       chemical_state={'source_ordering': GFP_ORDERS[letter.upper()+'_GFP']})
        joined=g.product(letter+'_hyb_product','Reporter and gap-fill primer bound along one pixel repeat',
                         K.MOLECULAR,state=gap_contact(letter.upper()),inferred=True)
        g.react(letter+'_hybridize','Sourcepixel'+letter.upper()+' hybridization',S.HYBRIDIZATION,((x,R.TEMPLATE),(pixel,R.STRUCTURAL),(primer,R.STRUCTURAL),(hyb,R.CONDITION)),(joined,));x=joined
        wash(letter+'_hyb_wash','Main two wash-buffer washes')
        key = letter + '_gap_fill_ligate'
        supply = g.input(key + '_stock', 'Source 50 µl gap-fill ligation supplies', K.MOLECULAR)
        polymerase = g.product(key + '_polymerase', 'T4 DNA polymerase (3 U)', K.CATALYST)
        ligase = g.product(key + '_ligase', 'Taq DNA ligase (40 U)', K.CATALYST)
        nts = g.product(key + '_nts', 'Source 100 µM dNTPs; per-base convention unassigned', K.MOLECULAR)
        nad = g.product(key + '_nad', '0.5 mM NAD⁺ cofactor in the same reaction', K.MOLECULAR)
        buffer = g.product(key + '_buffer', 'Shared 1× rCutSmart buffer, 37 °C for 20 min', K.CONDITION)
        g.react(key + '_components', 'Identify co-present functions in the same source reaction',
                S.GENERIC, ((supply, R.TEMPLATE),), (polymerase, ligase, nts, nad, buffer),
                changes_molecule=False)
        filled = g.product(letter + '_filled_reporter',
                           'Extended gap-fill primer and reporter flanking the nick',
                           K.MOLECULAR,state=gap_contact(letter.upper(), filled=True),inferred=True)
        g.react(letter + '_gap_fill', 'Fill a selected reporter gap within the shared reaction',
                S.EXTENSION, ((x, R.TEMPLATE), (polymerase, R.CATALYST),
                              (nts, R.STRUCTURAL), (buffer, R.CONDITION)), (filled,),
                reason='The published orders establish the inferred copied interval for this productive contact. '
                       'Occupancy across the mixture remains open.')
        sealed = g.product(key + '_product',
                           'Selected UPI-bearing reporters and incomplete or unmodified classes',
                           K.MOLECULAR, state=reporter_scene('a' if letter == 'a' else 'ab'))
        g.react(key, 'Seal a filled reporter nick in the same reaction',
                S.NICK_SEALING, ((filled, R.TEMPLATE), (ligase, R.CATALYST),
                                 (nad, R.STRUCTURAL), (buffer, R.CONDITION)), (sealed,),
                reason='Sources describe one co-incubation. The inferred filled interval meets the '
                       'reporter 5′ phosphate at a nick.')
        x = sealed
        wash(letter+'_gap_wash','Main one wash-buffer wash')
        if letter=='a':
            op('user','MainA-pixel USER1U/50ulwashbuffer37C30min; SI15min not substituted',S.DIGESTION,
               'SourceUSER','SourceA-pixel cleavage products and A-UPI-bearingAOCreporters, not physically purified',
               state=reporter_scene('released'))
            wash('user_wash','Mainonewash afterUSER; actualphysicalremoval followscleavage')
    qc('cell_count','Sourcehemocytometer analytical cell allocation')
    aliquot('ex_input','Mainfewerthan1000cells into15ulexonucleasereaction','Remaining pixelated cells outside selected PCR; not counted as sequenced')
    retained_reporters = reporter_scene('ab')
    retained_reporters.strand('digestion companions',
                              [role('Possible reporter cleavage products and residual DNA')],
                              label='Cleavage products and other possible DNA remain in the transferred reaction')
    op('lambda','MainlambdaExo10U/100uMdNTP/1mMNAD+/1xrCutSmart37C30min→75C10min',S.DIGESTION,'Sourcelambdaexonuclease','Source exonuclease-treated reporter mixture including cleavage products; selection not perfectphysicalpurification',
       state=retained_reporters)
    op('pcr','Amplify the reporter and install the two Illumina index ends',S.PCR,
       'SourceQ5HotStartHiFi master mix; actual PCR cycles unassigned in main selected scope',
       'Indexed reporter amplicon containing both UPIs, the UMI and protein barcode',
       ('ILM_p5_PCR','ILM_p7_PCR'),state=reporter_scene('library'))
    aliquot('cleanup_input','SI1Step4 uses30ul of40ulPCR;source-qualified cleanupallocation','SI1remaining10ulPCR may be stored−20C; stocknotimplicitlydiscarded')
    for key, volume in (('ampure1', 30), ('ampure2', 20)):
        beads = g.input(key + '_beads', 'Fresh AMPure XP bead mixture at 1.5×',
                        K.SELECTION)
        ethanol = g.input(key + '_wash', 'Two washes with 70% ethanol', K.CONDITION)
        retained = g.product(key + '_bound', 'Washed bead fraction with retained PCR DNA',
                             K.MOLECULAR, state=x.state)
        washes = g.product(key + '_waste', 'Removed binding supernatant and ethanol washes',
                           K.WASTE)
        g.react(key, 'Bind PCR products to AMPure XP beads and wash',
                S.CLEANUP, ((x, R.TEMPLATE), (beads, R.SELECTION), (ethanol, R.CONDITION)),
                (retained, washes))
        g.discard(washes, 'Removed fractions may contain shorter DNA and carryover.')
        te = g.input(key + '_te', f'{volume} µl TE elution buffer', K.CONDITION)
        x = g.product(key + '_eluate', 'Transferred DNA-containing supernatant', K.MOLECULAR, state=retained.state)
        pellet = g.product(key + '_pellet', 'Residual beads after eluate transfer', K.WASTE)
        g.react(key + '_elute', 'Recover PCR products in TE', S.EXTRACTION,
                ((retained, R.TEMPLATE), (te, R.CONDITION)), (x, pellet))
        g.discard(pellet, 'Bead pellet excluded from the transferred eluate.')
    qc('qubit','MainQubitHS analytical aliquot')
    phix=g.input('phix','SourcePhiXDNAsequencinglibrary15percentphysicalspike; actualmass/volumeunassigned',K.MOLECULAR)
    diluent=g.input('loading_buffer','Main0.65nMloading; sourcebufferandexacttransferunassigned',K.CONDITION)
    mixed_view = deepcopy(x.state)
    mixed_view.strand("PhiX", [role("PhiX library DNA")], label="Independent PhiX spike-in")
    mixture=g.product('loading_mixture','SourcephysicalMPX+PhiXsequencingmixture; PhiXDNAretainedinloadedmaterial',
                      K.MOLECULAR,state=mixed_view)
    g.react('dilute','Mainphysical15percentPhiXspikeandloadingdilution',S.GENERIC,((x,R.TEMPLATE),(phix,R.SPIKE_IN),(diluent,R.CONDITION)),(mixture,),changes_molecule=False);x=mixture
    lib=g.product('library','Loaded MPX library with separately mixed PhiX',
                  K.LIBRARY,state=x.state)
    g.react('interface','Source library interface',S.GENERIC,((x,R.TEMPLATE),),(lib,),changes_molecule=False)
    g.sequence(lib, SequencingPlan(library=library_construct(),
                                  primers=tuple(sp.TRUSEQ[key] for key in ('R1','R2','I1','I2')),
                                  acquired_roles=tuple(REFERENCE_MATES),
                                  read_lengths={"Read 1": 44, "Read 2": 78,
                                                "Index 1 (i7)": 8, "Index 2 (i5)": 8},
                                  read_uses={role: "extract" for role in REFERENCE_MATES},
                                  limitation=READOUT))
    g.add_source_item(SourceItem('selected',AUTHORITY,'Sourcesreadwithin3originalcap; no complete source/absence review.'))
    g.add_source_item(SourceItem('differences',SOURCE_DIFFERENCES,'Publishedmain and SI differing instructions preserved explicitly.'))
    g.cover_source_item(SourceCoverage('selected','modelled','library'))
    g.cover_source_item(SourceCoverage('differences','modelled','stain'))
    g.declare_reviewed_scope(REVIEWED_INPUTS, AUTHORITY+' Selected actual molecular supplies and prepared-stock boundaries; unknown whole oligos remain unassembled.')
    g.declare_reviewed_scope(REVIEWED_OPERATIONS, AUTHORITY+' Actual selected physical preparation, allocations, QC and sequencing contribution; no assertion of complete occupied products or yield.')
    return g

def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    plan = g.sequencing['library']
    r1, r2, i1, i2 = [sp.locate(plan.library, primer, n=plan.read_lengths[primer.role])
                       for primer in plan.primers]
    c('Exact D21 Read 1 replica interval', r1.reads,
      'N' * 25 + GFP_ORDERS['A_GFP'].removeprefix('/5Phos/')[:19])
    c('Exact D21 Read 2 replica interval', r2.reads,
      revcomp(GFP_ORDERS['A_GFP'].removeprefix('/5Phos/')[-13:]
              + 'N' * 25 + ''.join(part.top for part in reporter_parts()[:3])))
    c('Sample01 i7 matches FASTQ header', i1.reads, RUN_INDEXES['Sample01'][0])
    c('i5 footprint preserves eight unknown bases in order orientation', i2.reads, 'N' * 8)
    c('Cleaned reporter carries both sequenced boundaries',
      ''.join(part.top for part in g.materials['ampure2_eluate'].state.strands['top'].segs),
      plan.library.top())
    c('A-pixelUSERbeforephysicalwash',g.steps['user_wash'].inputs[0].material,'user_product')
    c('Bpixel followsactualAcleavageandwash',g.steps['b_hybridize'].inputs[0].material,'user_wash_kept')
    c('Exonuclease followsactualchosenaliquot',g.steps['lambda'].inputs[0].material,'ex_input_used')
    c('PCRwholeexoproduct',g.steps['pcr'].inputs[0].material,'lambda_product')
    c('PCRcleanupstockretained',g.terminals['cleanup_input_rest'].disposition,Disposition.UNRESOLVED)
    c('Bothpixelbranches independentofcells',all(g.steps[k+'_circle'].inputs[0].material==k+'_template' for k in ('a','b')),True)
    c('Fouractualpixelstockremainders',sorted(k for k in g.terminals if k.endswith('_circle_rest')or k.endswith('_pixel_rest')),['a_circle_rest','a_pixel_rest','b_circle_rest','b_pixel_rest'])
    c('PhiXisphysicalDNAspike',[(i.material,i.role)for i in g.steps['dilute'].inputs if i.material=='phix'],[('phix',R.SPIKE_IN)])
    c('RCAconsumesselectedcirclestock',g.steps['a_rca'].inputs[0].material,'a_circle_used')
    c('Hybridizationconsumesselectedpixelstock',g.steps['a_hybridize'].inputs[1].material,'a_pixel_used')
    c('NoBpixelUSERinvented',any(k=='b_user' for k in g.steps),False)
    for letter in ('a','b'):
        c('RCA consumes nucleotide component of same actual supplies '+letter,
          (g.steps[letter+'_rca_components'].inputs[0].material,
           [(i.material,i.role) for i in g.steps[letter+'_rca'].inputs if i.material==letter+'_rca_nts']),
          (letter+'_rca_mix',[(letter+'_rca_nts',R.STRUCTURAL)]))
        key=letter+'_gap_fill_ligate'
        c('Gap filling and nick sealing use components from one shared reaction ' + letter,
          ({i.material for i in g.steps[letter + '_gap_fill'].inputs if i.role is R.STRUCTURAL},
           {i.material for i in g.steps[key].inputs if i.role is R.STRUCTURAL}),
          ({key + '_nts'}, {key + '_nad'}))
    c('Q5 master polymerase and NT functions derive from one source addition',
      (g.steps['pcr_components'].inputs[0].material,
       [(i.material,i.role)for i in g.steps['pcr'].inputs if i.material in {'pcr_enzyme','pcr_nts'}]),
      ('pcr_stock',[('pcr_enzyme',R.CATALYST),('pcr_nts',R.STRUCTURAL)]))
    c('Selected reviewed preparation passes normal publication gate',g.publication_problems(),[])
    g.input('unreviewed_addition','Regression-only unreviewed stock',K.CONDITION)
    c('New stock cannot auto-publish',any('unreviewed_addition' in p and 'source-inventory' in p for p in g.publication_problems()),True)
    from checks import Source,have
    from storage import sources_root
    import zipfile,xml.etree.ElementTree as E
    source=sources_root()/Path(__file__).resolve().parents[1].name/'s41592-024-02268-9_supp_41592_2024_2268_MOESM4_ESM.xlsx'
    if have(c,Source(source,'https://doi.org/10.1038/s41592-024-02268-9')):
        with zipfile.ZipFile(source)as z:
            ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
            ss=[''.join(x.itertext())for x in E.fromstring(z.read('xl/sharedStrings.xml')).findall('s:si',ns)]
            cells={}
            for x in E.fromstring(z.read('xl/worksheets/sheet14.xml')).findall('.//s:c',ns):
                v=x.find('s:v',ns)
                if v is not None and x.get('t')=='s':cells[x.get('r')]=ss[int(v.text)]
        for letter,row in (('A',2),('B',4)):
            left,right,splint,primer=PIXEL_ORDERS[letter]
            c('Original '+letter+' padlock order',cells['D'+str(row)],left+'N'*25+right)
            c('Original '+letter+' 5prime phosphate',cells['B'+str(row)],'Phosphate')
            c('Original '+letter+' splint',cells['D'+str(row+1)],splint)
            c('Original '+letter+' RCA primer',cells['D'+str(6 if letter=='A'else 7)],primer)
        for name,row in (('ILM_p5_PCR',10),('ILM_p7_PCR',11)):
            c('Original modified '+name,cells['D'+str(row)],PCR_ORDERS[name])
        c('Original modified B_GFP',cells['D9'],GFP_ORDERS['B_GFP'])
        c('Original A_GFP body',cells['D8'],GFP_ORDERS['A_GFP'].removeprefix('/5Phos/'))
        c('Original A_GFP 5prime phosphate',cells['B8'],'Phosphate')
        c('Original BC1 body',cells['D12'],''.join(s.top for s in reporter_parts()))
        c('Original BC1 conjugation end',cells['C12'],'Azido-PEG4')
    c.report()


# Published MOESM4 workbook, Table S5 oligos (sheet14, cells A2:D12).
# Modification columns were checked in the original XLSX XML, not inferred from names.
PIXEL_ORDERS = {
 'A': ('TGGTTAGGCGAATTGGACGAGG', 'GGAACTCGAGGAATGTAAGACC',
       'CCTCGTCCAATTCGCCTAACCAGGTCTTACATTCCTCGAGTTCC', 'CTCGTCCAATTCGCCTAACCAG'),
 'B': (TRUSEQ_READ1[4:], 'CTGCCTGTGTATCCTGATGTTG',
       'AAGAGCGTCGTGTAGGGAAAGACAACATCAGGATACACAGGCAG', 'AGAGCGTCGTGTAGGGAAAGAC'),
}
GFP_ORDERS = {'A_GFP': '/5Phos/CTGCCTGTGTATCCTGATGTTGGTTAGGCGAATTGGACGAGG',
              'B_GFP': 'mU'*5+TRUSEQ_READ1[4:-4]}
def _terminal_ps3(seq):
 return seq[:-3]+''.join('*'+base for base in seq[-3:])


PCR_ORDERS = {
 'ILM_p5_PCR': P5+'[Index_8nt]'+_terminal_ps3(TRUSEQ_READ1[:24]),
 'ILM_p7_PCR': P7+'[Index_8nt]'+_terminal_ps3(TRUSEQ_READ2[:20]),
}

def pixel_parts(letter):
 left,right,_,_=PIXEL_ORDERS[letter]
 return (Segment(letter+' first arm',left),
         Segment(letter+' UPI','N'*25,'cbc',feature=feature('mpx.pixel_'+letter.lower(),'molecular_complex_barcode','random',note='Pixel neighborhood identifier; not a preassigned cell barcode')),
         Segment(letter+' second arm',right))

def pixel_closure_scene(letter):
    left, _, right = pixel_parts(letter)
    _, _, splint, _ = PIXEL_ORDERS[letter]
    split = len(splint) - len(right)
    left_tip = Segment(left.name, left.top[:split])
    scene = Scene()
    scene.strand('splint', [Segment('5′ splint arm', splint[:split]),
                            Segment('3′ splint arm', splint[split:])],
                 label=letter+' Pix_PLT')
    scene.anneal('template start', [left_tip], to='splint',
                 pair=(left.name, '5′ splint arm'), mod5='phosphate')
    scene.anneal('template end', [right], to='splint',
                 pair=(right.name, '3′ splint arm'), mod3='OH')
    scene.note('splint', 'Terminal windows of one Pix_PL strand flank the nick. '
                        'The UPI and any unpaired arm extension lie outside this view.')
    return scene


def pixel_rows(letter,kind):
 parts=pixel_parts(letter)
 if kind=='circle':
  return list(closed_circle(letter+' circular RCA-template class',parts,
       closure_label='INFERRED — Pix_PL 3′ end joined to its 5′ end').rows())
 sc=Scene()
 if kind=='linear':
  return pixel_closure_scene(letter).rows()
 else:
  # Display two repeated copies only as an explicitly inferred finite excerpt.
  from dataclasses import replace
  repeat=[replace(part,top=revcomp(part.top),inferred=True)for part in reversed(parts)]
  excerpt=[replace(part,name=part.name+' copy '+str(copy))for copy in (1,2)for part in repeat]
  sc.strand('pixel',excerpt,
            label='INFERRED '+letter+' RCA · 2 repeats')
  sc.note('pixel','Backbone excerpt is normalized to the DNA T alphabet. Positions copied with dUTP would contain U instead; the source per-pixel nucleotide formulation and exact modified positions remain unassembled.')
 return sc.rows()

def reporter_parts():
 # One literal published BC1 reporter; source Table S4 maps BC1 to CD274.
 return [Segment('BS1','GGAACTCGAGGAATGTAAGACC'),
        Segment('AOC UMI','N'*10,'umi',feature=feature('mpx.aoc_umi','umi','random')),
        Segment('CD274 BC1','TCCCTTGC','cbc',feature=feature('mpx.protein_bc1','feature_barcode','fixed',note='Published BC1 example, CD274')),
        Segment('AOC PCR end','AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC')]

def gap_parts(letter):
    """The printed gap-fill primer's pairing arm and the adjacent copied interval."""
    first, upi, _ = pixel_parts(letter)
    if letter == 'A':
        primer = GFP_ORDERS['A_GFP'].removeprefix('/5Phos/')
        if not primer.endswith(first.top):
            raise ValueError('A_GFP must terminate in the A template arm')
        head = (Segment('A_GFP 5′ extension', primer[:-len(first)]),)
        return head, first, (upi,)
    primer = GFP_ORDERS['B_GFP'].removeprefix('mU' * 5)
    if not first.top.startswith(primer):
        raise ValueError('B_GFP must bind the beginning of the B template arm')
    head = (Segment('B_GFP 5′ mU tract','U' * 5, note='Five 2′-O-methyl uridines'),)
    contact = Segment('B_GFP DNA contact', primer)
    tail = Segment('Copied end of B primer-binding region', first.top[len(primer):])
    return head, contact, (tail, upi)


def a_reporter():
    head, contact, copied = gap_parts('A')
    bs2 = Segment('BS2', ''.join(part.top for part in (*head, contact)), inferred=True)
    return (bs2, *copied, *reporter_parts())


def gap_contact(letter, *, filled=False):
    """Representative contact, with two distinct reporter strands until sealing."""
    head, contact, copied = gap_parts(letter)
    _, _, second = pixel_parts(letter)
    if letter == 'A':
        acceptor = tuple(reporter_parts())
    else:
        bs2, *rest = a_reporter()
        if not bs2.top.startswith(second.top):
            raise ValueError('The A_GFP-derived BS2 must start with the B binding arm')
        acceptor = (Segment('A reporter B-pixel contact', second.top),
                    Segment('Remaining BS2', bs2.top[len(second):]), *rest)
    template = (second, *reversed(copied), contact)
    scene = Scene()
    scene.strand('pixel excerpt',
                 [Segment('Complement of '+part.name, revcomp(part.top)) for part in template],
                 label=letter+' pixel template in DNA alphabet')
    scene.anneal('gap-fill primer',[*head, contact, *(copied if filled else ())],
                 to='pixel excerpt', pair=(contact.name,'Complement of '+contact.name),
                 label=letter+' gap-fill primer' + (' after extension' if filled else ''),
                 mod5='phosphate' if letter == 'A' else '')
    scene.anneal('reporter acceptor',acceptor,to='pixel excerpt',
                 pair=(acceptor[0].name,'Complement of '+second.name),
                 label='Reporter acceptor with its 5′ phosphate', mod5='phosphate')
    return scene


def pcr_primers():
    i7, _ = RUN_INDEXES['Sample01']
    return (
        Construct([
            Segment('P5',P5,'p5'),
            Segment('i5 sample index','N' * 8,'cbc',
                    feature=feature('mpx.i5','sample_index','unknown',
                                    note='Sample01 header CCTACTGA; order orientation unassigned')),
            Segment('P5 primer annealing region',TRUSEQ_READ1[:24],'r1'),
        ],name='ILM_p5_PCR'),
        Construct([
            Segment('P7',P7,'p7'),
            Segment('i7 sample index',revcomp(i7),'cbc',inferred=True,
                    feature=feature('mpx.i7','sample_index','fixed',note='Sample01 i7')),
            Segment('P7 primer annealing region', TRUSEQ_READ2[:20],'r2'),
        ],name='ILM_p7_PCR'),
    )


def library_construct():
    """Copy the retained reporter in the order required by the two PCR primers."""
    from dataclasses import replace

    forward, reverse = pcr_primers()
    head, contact, copied = gap_parts('B')
    original = Construct([*head, contact, *copied, *a_reporter()],
                         name='A- and B-pixel reporter before PCR')
    opposite = PrimerExtension(original, reverse, 20, 'Table S5 P7 primer pairs to the AOC end').product()
    indexed = PrimerExtension(opposite, forward, 20, 'Table S5 P5 primer copies the first PCR strand').product()
    clean = [replace(part,name=part.name.rsplit(' / ',1)[-1].rstrip("'")) for part in indexed]
    return Construct(clean, name='Sample01 CD274 MPX paired-end library')


def reporter_scene(stage):
    if stage == 'library':
        return Scene.duplex(list(library_construct()),label='Inferred Sample01 indexed amplicon')
    sc = Scene()
    parts = reporter_parts()
    if stage in {'a', 'released', 'ab'}:
        parts = a_reporter()
    if stage == 'ab':
        head, contact, copied = gap_parts('B')
        parts = [*head, contact, *copied, *parts]
    sc.strand('reporter',parts,label='CD274 reporter' if stage == 'aoc' else 'Inferred retained CD274 reporter',
              mod5='phosphate' if stage != 'ab' else '',mod3='Azido-PEG4 to antibody')
    return sc


def reporter_rows(stage):
 return reporter_scene(stage).rows()

def pixel_walkthroughs():
 factories=[]
 for letter in ('A','B'):
  w=Workflow(MolecularState('Separate '+letter+' pixel reagents',tuple(pixel_rows(letter,'linear'))),track_graph=False)
  w.react('The splint aligns the ends and ligation closes the pixel template',pixel_rows(letter,'circle'),
      note='300 nM template and 200 nM padlock, 400 U T4 DNA ligase, 50 µl, 37°C 30 min then 75°C 10 min. The preceding view pairs the printed terminal windows to the splint.')
  w.react('The circular template persists through the exonuclease treatment',pixel_rows(letter,'circle'),
      note='10 U ExoI and 20 U ExoIII, 37°C 30 min then 85°C 20 min. Linear substrates are enzymatically degraded, not physically removed by this arrow. Only an aliquot supplying 5 nM template enters 75 µl RCA; remaining stock and digestion products are not assumed absent.')
  w.react('Rolling-circle amplification produces repeated pixel identifiers',pixel_rows(letter,'rca'),
      note='7.5 U phi29, 0.75 mM source dAUGC or dNTP formulation, 37°C 4 min then 65°C 10 min. rSAP 1 U, 37°C 20 min then 65°C 5 min inactivates free nucleotides; it does not purify away DNA. The reverse-complement repeat excerpt illustrates copying direction, not whole pixel length or the per-pixel nucleotide formulation.')
  factories.append(w)
 return factories


def retained_reporter_workflow(graph):
    workflow = Workflow(MolecularState(
        "Cell-bound antibody reporter", tuple(reporter_rows("aoc"))), track_graph=False)
    for endpoint, action, note in (
        ("a_filled_reporter", "Copy an A-pixel UPI across the gap",
         "A_GFP extends across the UPI to the phosphorylated AOC end."),
        ("a_gap_fill_ligate_product", "The A-pixel contact adds the first neighborhood identifier",
         "The sealed reporter also carries the A_GFP-derived BS2."),
        ("user_wash_kept", "USER cleaves A-pixel scaffolds before the wash",
         "The copied A identifier stays on the reporter. The wash removes released material."),
        ("b_filled_reporter", "Copy a B-pixel UPI across the second gap",
         "BS2 anchors the extended A reporter at the B-pixel repeat."),
        ("b_gap_fill_ligate_product", "The B-pixel contact adds a second neighborhood identifier",
         "The A and B identifiers define the two ends of the edge in the analysis graph."),
        ("lambda_product", "Exonuclease treats material with exposed 5′ ends",
         "The source transfers the treated mixture to PCR. Recovery of incomplete molecules remains open."),
        ("pcr_product", "PCR adds sample indexes and amplifies the reporter pool",
         "The P7 primer copies the reporter. The P5 primer copies the opposite strand, completing both adapter ends."),
        ("ampure2_eluate", "Recover the indexed duplex after two bead cleanups",
         "The recovered library carries the same reporter and indexes into the sequencing mixture."),
    ):
        material = graph.materials[endpoint]
        workflow.react(action, material.state.rows(), name=material.label, note=note)
    return workflow_panel(workflow, cls="long")


PAGE_FILE = 'molecular_pixelation.html'
def render_page():
    from chemdraw import protocol_graph_panels
    from page import head, info, table
    from protocol_views import assemble_page, SequencingReadout, SourceRead

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    references = pixel_walkthroughs()
    captions = ("A-pixel reagent preparation", "B-pixel reagent preparation")
    return assemble_page(graph, [
        head("Molecular pixelation"),
        '<div class="wrap" data-protocol-complete="true" '
        'data-check-reaction-output-sequence="true"><h1>Molecular pixelation</h1>',
        '<p class="research-notes"><a href="01_mpx.html">Research notes</a></p>',
        info('<a href="https://doi.org/10.1038/s41592-024-02268-9">Molecular pixelation: spatial proteomics of single cells by sequencing</a>. '
             'This page follows the main article’s fixed-cell assay.'),
        '<h2>How the reporter acquires both neighborhood barcodes</h2>',
        retained_reporter_workflow(graph),
        SequencingReadout(
            "library", note=plan.limitation, caption="Inferred Sample01 CD274 duplex and read entries",
            reads=tuple(SourceRead(role, plan.read_lengths[role], REFERENCE_MATES[role],
                                   plan.read_uses[role]) for role in plan.acquired_roles),
            after_html=f'<p><a href="{READ_REFERENCE}">Published unstimulated PBMC dataset</a></p>',
        ).render(graph),
        '<p class="caveat">' + SOURCE_DIFFERENCES + '</p>',
        '<details><summary>Full preparation, cleanup fractions and sequencing input</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '</details>',
        *(f'<details><summary>{caption}</summary>{workflow_panel(workflow, caption=caption)}</details>'
          for workflow, caption in zip(references, captions, strict=True)),
        '<details><summary>Published gap-fill and indexing oligos</summary>',
        table(("Oligo", "Source order, 5′ to 3′"), tuple(GFP_ORDERS.items()) + tuple(PCR_ORDERS.items())),
        '<p>Table S5 supplies the pixel orders and the BC1 example. The /5Phos/ column denotes '
        'a 5′ phosphate, BC1 carries 3′ Azido-PEG4, mU denotes 2′-O-methyl uridine, and * denotes a '
        'phosphorothioate bond. Index values vary by sample.</p>',
        '</details>', '</div>',
    ])


if __name__=='__main__':selftest()
