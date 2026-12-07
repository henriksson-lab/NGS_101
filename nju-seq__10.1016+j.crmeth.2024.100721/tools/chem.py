"""Published NJU-seq selected HeLa TR/NC preparation; private incomplete graph."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Scene,Segment,revcomp,MolecularState,Workflow,workflow_panel
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition,SourceCoverage
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from illumina import TRUSEQ_SMALL_RNA_RA5
TITLE='NJU-seq: selected HeLa TR/NC pair'
SOURCE='Published PMC10985248, Methods 504/508 and Fig. 1. Selected HeLa TR/NC preparation.'
NEB_SMALL_RNA = 'NEB E7580 manufacturer protocol v1, October 2018, doi:10.17504/protocols.io.t7qermw.'
TAIL_WRITTEN='pAGCUAAAAAAAAAAAAp'
TAIL='AGCU'+'A'*12

def tail_inventory():
    sc=Scene();sc.strand('polyA_ssRNA',[Segment('source_RNA_tail',TAIL,note='LiteralpAGCUAAAAAAAAAAAAp;RNApolymerandbothterminalpmarksretained')],mod5='P',mod3='P');return sc

def end_inventory(donor):
    sc = Scene()
    supplied = donor.strands["polyA_ssRNA"]
    sc.strand("polyA_ssRNA", supplied.segs, mod5=supplied.mod5, mod3=supplied.mod3)
    sc.strand('fragment', [role('Selected recipient RNA; end chemistry unresolved')],
              label='Selected fragment for 3′ tail ligation')
    sc.ligation_end('polyA_ssRNA', 'source_RNA_tail', kind='single-strand',
                    polarity='5-prime', owner='adapter', text='Reported 5′-phosphorylated donor')
    sc.ligation_end('fragment', 'Selected recipient RNA; end chemistry unresolved',
                    kind='single-strand', polarity='3-prime', owner='substrate',
                    text='Selected fragment 3′ end')
    return sc


NEB_E7580_OLIGOS = (
    "https://www.neb.com/en/-/media/nebus/files/manuals/manuale7300_e7330_e7560_e7580.pdf"
    "?rev=b5bb668e4a334d62afc95086500dfe5e"
)


def sr_primer_contact():
    """Check the common SR PCR contact on a selected vendor-reference cDNA."""
    template = Construct((
        Segment('RNA-derived cDNA', 'X' * 24, placeholder=True),
        Segment('Copy of the 5′ SR adaptor', revcomp(TRUSEQ_SMALL_RNA_RA5), inferred=True),
    ))
    primer = Construct((
        Segment('Vendor SR primer', 'AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA',
                inferred=True, note='Terminal phosphorothioate bond in the vendor order'),
    ))
    return PrimerExtension(
        template, primer, 20,
        'The common E7580 SR PCR primer can pair to the copied 5′ adaptor interval.',
    )


def sr_cdna_reference():
    view = Scene()
    view.strand('first cDNA', sr_primer_contact().template.segments,
                label='INFERRED — kit-reference copy of the 5′ adaptor and RNA interval')
    view.strand('retained RNA', [role('Adaptor-bearing RNA and other RT material')],
                label='RNA and RT constituents remain in the PCR mixture')
    view.note('retained RNA', 'Hybrid occupancy and sample-specific adaptor bodies remain unassigned.')
    return view


def small_rna_library(g, arm, rna):
    """Source-matched kit mechanism on one prepared RNA population."""
    prefix = arm + '_'
    scope = []
    def reagent(suffix, label, kind, port, **kwargs):
        key = prefix + suffix
        scope.append(key)
        return (g.input(key, label, kind, source=NEB_SMALL_RNA, **kwargs), port)

    def react(suffix, start, label, kind, ports, product, **kw):
        key = prefix + suffix
        scope.append(key)
        g.react(key, label, kind, ((start, R.TEMPLATE), *ports), (product,),
                source=NEB_SMALL_RNA, **kw)

    def ligate(suffix, start, rna_end, adapter_end):
        adaptor = Scene()
        adaptor.strand('kit adaptor', [role('kit adaptor; sequence unassigned')])
        adaptor.ligation_end('kit adaptor', 'kit adaptor; sequence unassigned',
                             kind='single-strand', polarity=adapter_end + '-prime')
        added = reagent(suffix + '_adaptor', f'NEBNext {rna_end}′ SR adaptor',
                        K.ADAPTER, R.STRUCTURAL)
        enzyme = reagent(suffix + '_ligase', f'{rna_end}′-end ligation enzyme mix',
                         K.CATALYST, R.CATALYST)
        product = g.product(prefix + suffix + '_product',
                            f'Mixture with RNA bearing the {rna_end}′ kit adaptor', K.MOLECULAR)
        react(suffix, start, f'Ligate the {rna_end}′ SR adaptor to eligible RNA', S.LIGATION,
              (added, enzyme), product, geometry=AdapterLigationGeometry.known(
                  'single-strand', adaptor,
                  statement=f'The guide specifies ligation at the RNA {rna_end}′ end. '
                            'Only the compatible end class is represented. Actual occupied RNA, adaptor sequence and ATP carryover remain open.'))
        return product

    joined_three = ligate('sr_ligate_three', rna, '3', '5')
    primer = reagent('sr_rt_primer', 'SR RT primer', K.OLIGO, R.STRUCTURAL)
    blocked = g.product(prefix + 'sr_after_annealing',
                        'Adaptor-ligated RNA and excess 3′ adaptor paired with RT primer', K.MOLECULAR)
    retained_primer = g.product(prefix + 'sr_retained_rt_primer',
                                'RT primer contribution already present after annealing', K.OLIGO)
    anneal = prefix + 'sr_anneal_primer'
    scope.append(anneal)
    g.react(anneal, 'Anneal SR RT primer before 5′ ligation', S.HYBRIDIZATION,
            ((joined_three, R.TEMPLATE), primer), (blocked, retained_primer),
            source=NEB_SMALL_RNA,
            reason='Primer annealing masks excess 3′ adaptor in the same tube. Occupancy remains open.')
    joined_five = ligate('sr_ligate_five', blocked, '5', '3')
    rt = reagent('sr_rt_enzyme', 'ProtoScript II reverse transcriptase', K.CATALYST, R.CATALYST)
    view = sr_cdna_reference()
    cdna = g.product(prefix + 'sr_cdna', 'RNA-derived cDNA before indexing',
                     K.MOLECULAR, state=view, inferred=True)
    react('sr_reverse_transcribe', joined_five, 'INFERRED — copy the adaptor-bearing RNA to cDNA',
          S.REVERSE_TRANSCRIPTION, ((retained_primer, R.STRUCTURAL), rt), cdna)
    contact = sr_primer_contact()
    common = reagent('sr_pcr_first', 'INFERRED — common E7580 SR PCR primer',
                     K.OLIGO, R.STRUCTURAL, state=contact.primer, inferred=True)
    indexed_primer = reagent('sr_pcr_indexed', 'Kit indexed primer; selected member unassigned',
                             K.OLIGO, R.STRUCTURAL)
    mix, _ = reagent('sr_pcr_mix', 'LongAmp Taq 2× Master Mix', K.MOLECULAR, R.STRUCTURAL)
    polymerase = g.product(prefix + 'sr_pcr_enzyme', 'Polymerase from that master mix',
                           K.CATALYST)
    mix_components = g.product(prefix + 'sr_pcr_mix_components', 'Other constituents of that master mix',
                               K.MOLECULAR)
    inventory = prefix + 'sr_pcr_mix_inventory'
    g.react(inventory, 'Identify the co-present constituents of the LongAmp PCR mix',
            S.GENERIC, ((mix, R.TEMPLATE),), (polymerase, mix_components),
            changes_molecule=False, source=NEB_SMALL_RNA)
    scope.append(inventory)
    geometry = StrandPCRGeometry(
        cdna.state,
        (PCRStrandContact('first cDNA', common[0].id, contact.primer, contact.anneal_nt),),
        'INFERRED — conditional E7580 SR PCR contact on the selected first cDNA. '
        'Native lot, opposite contact and complete product remain open.',
    )
    product_view = deepcopy(cdna.state)
    founder, = geometry.bindings()
    product_view.strand(
        'SR primer daughter', founder.product().segments,
        label='INFERRED — first DNA copy from the SR primer; opposite contact unassigned',
    )
    indexed = g.product(prefix + 'kit_product', 'Indexed DNA and retained reaction companions',
                        K.MOLECULAR, state=product_view, inferred=True)
    react('smallrna_kit', cdna, 'INFERRED — amplify and index the RNA-derived cDNA',
          S.PCR, (common, indexed_primer, (polymerase, R.CATALYST),
                  (mix_components, R.STRUCTURAL)), indexed, geometry=geometry)
    g.declare_reviewed_scope(tuple(scope), NEB_SMALL_RNA)
    return indexed

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance');x=g.input('hela_rna','SourceHeLatotalRNA15ug;othercases10ugnotmerged',K.MOLECULAR,primary=True)
    probe=g.input('rrna_probe','Source1ulH/M/RrRNAprobein29ulRNA;wholeDNAorderingunassembled',K.OLIGO)
    rnase=g.input('rnaseh','SourceRNaseH1ul/10xbuffer4ul/water4ulinitialreaction;repeatadditionsand5/3assignmentunassembled',K.CATALYST)
    condition = g.input('deplete_condition', 'Source probe hybridization conditions', K.CONDITION)
    hybridized = g.product('rrna_hybridized', 'RNA and DNA probe preparation with representative hybrids',
                           K.MOLECULAR)
    g.react('rrna_hybridize', 'Anneal DNA probes to ribosomal RNA', S.HYBRIDIZATION,
            ((x, R.TEMPLATE), (probe, R.STRUCTURAL), (condition, R.CONDITION)), (hybridized,))
    digestion = g.input('rnaseh_condition', 'Source RNase H incubation conditions', K.CONDITION)
    y = g.product('depleted_mix', 'RNA, rRNA cleavage products and probe remnants', K.MOLECULAR)
    g.react('rrna_deplete', 'Digest probe-bound RNA with RNase H; repeat annealing and digestion', S.DIGESTION,
            ((hybridized, R.TEMPLATE), (rnase, R.CATALYST), (digestion, R.CONDITION)), (y,),
            reason='The source repeats this annealing and digestion sequence. Its 5/3 notation leaves the selected repeat count open.')
    x = y
    dnase=g.input('dnase','Source2UDNaseI37C30min',K.CATALYST);y=g.product('probe_digested','SourceRNAanddigestedDNAprobecompanions',K.MOLECULAR);g.react('digest_probe','SourceDNaseIafterrRNAdepletion',S.DIGESTION,((x,R.TEMPLATE),(dnase,R.CATALYST)),(y,));x=y
    def clean(key,label):
        nonlocal x
        b=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','SourcephysicallyretainedRNApreparation;yield/carryoverunassigned',K.MOLECULAR);w=g.product(key+'_waste','Actualphysicalworkupfraction',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(b,R.CONDITION)),(y,w));g.discard(w,'Physicalfractionnotcompletechemicalselection');x=y
    clean('deplete_clean','SourceVAHTSRNACleanBeads')
    frag=g.input('fragment_stock','SourceThermoRNAfragmentationreagents95C10min',K.CONDITION);y=g.product('fragmented','SourcefragmentedRNA;endchemistry/lengthdistributionunassembled',K.MOLECULAR);g.react('fragment','SourceRNAfragmentation',S.FRAGMENTATION,((x,R.TEMPLATE),(frag,R.CONDITION)),(y,));x=y
    precipitation=g.input('fragment_precipitants','Actual10ul3MNaOAc5.2/24ul5ugul glycogen/372ul96percent cold ethanol; literal source quantities',K.MOLECULAR)
    precip_mix=g.product('fragment_precipitation_mix','Fragmented RNA plus source solvent/salt/carrier before physical recovery',K.MOLECULAR)
    g.react('add_precipitants','Add actual source precipitation reagents',S.GENERIC,((x,R.TEMPLATE),(precipitation,R.STRUCTURAL)),(precip_mix,),changes_molecule=False)
    x=precip_mix
    clean('fragment_precipitate','Source10ul3MNaOAc5.2/24ul5ugul glycogen/372ul96percentcoldethanol;literalamountsnotrepaired')
    allocated={a:g.product(a+'_rna','Source1ugRNAallocationfor'+a+'tail/MgRcomparison',K.MOLECULAR)for a in ('tr','nc')};rem=g.product('fragment_stock_remainder','Untransferredfragmentstock;actualamountunassigned',K.MOLECULAR);g.react('allocate_pair','SourceTR/NCpreparationsfromfragmentedRNAstock',S.SPLIT,((x,R.TEMPLATE),),(*allocated.values(),rem));g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Untransferred stock; amount and later fate unassigned, no storage instruction inferred'))
    for arm,start in allocated.items():
        def key(k):return arm+'_'+k
        def cleanup(k,label,*,kept_kind=K.MOLECULAR,kept_label="Source physically retained material; purity and recovery unassigned"):
            nonlocal start
            b=g.input(key(k+'_condition'),label,K.CONDITION);y=g.product(key(k+'_kept'),kept_label,kept_kind);w=g.product(key(k+'_waste'),'Actualsourcewash/gelunretainedfraction',K.WASTE);g.react(key(k),label,S.CLEANUP,((start,R.TEMPLATE),(b,R.CONDITION)),(y,w));g.discard(w,'Physicalworkupnotperfectmolecularseparation');start=y
        tail=g.input(key('tail'),'Source3ul25uMpolyA-ssRNAadaptor',K.ADAPTER,state=tail_inventory(),chemical_state={'polymer':'RNA','five_prime':'P','three_prime':'P','written':TAIL_WRITTEN,'scope':'Bothliteralpmarksretained;completefragmentendhandling/MgRentrygeometryunassembled'})
        c=g.input(key('tail_ligation_stock'),'Source16Covernightligation;exactcatalystidentity/cofactorstockunassembled',K.CATALYST);y=g.product(key('tailed'),'Sourcetail-ligatedandunligatedRNAclasses;wholejunction/endprocessingunassembled',K.MOLECULAR)
        geom = AdapterLigationGeometry.known(
            'single-strand', end_inventory(tail.state),
            statement='Figure 1C places ligation at the selected fragment 3′ end. Methods '
                      'print the RNA donor with 5′ and 3′ phosphates. Recipient end chemistry, '
                      'catalyst assignment and the full sealed junction remain open.')
        g.react(key('tail_ligate'),'SourcepolyA-ssRNAadaptorligationbeforeMgR',S.LIGATION,((start,R.TEMPLATE),(tail,R.STRUCTURAL),(c,R.CATALYST)),(y,),geometry=geom);start=y
        if arm=='tr':
            c=g.input(key('mgr'),'SourceMgR30ug/60ul20mMTris8/100mMKCl/.01mMZnCl2',K.CATALYST);kind=S.DIGESTION;role=R.CATALYST
        else:c=g.input(key('mock'),'SourcesameprocesswithoutMgRprotein;buffer-onlycomparison',K.CONDITION);kind=S.THERMAL_TREATMENT;role=R.CONDITION
        y=g.product(key('digest_product'),'Source'+arm+'RNApopulation;MgRpausingatNm+1notassertedperfectorwholeRNAidentity',K.MOLECULAR);g.react(key('digest'),'Source37C30minMgRorNC',kind,((start,R.TEMPLATE),(c,role)),(y,));start=y;cleanup('rna_clean','SourceRNACleanandConcentrator5')
        pnk=g.input(key('pnk'),'Actual1ulT4PNK3prime-phosphatase-minus; source39ulRNAinput',K.CATALYST)
        atp=g.input(key('atp'),'Actual5ul10mM ATP contribution',K.MOLECULAR)
        pnkbuf=g.input(key('pnk_buffer'),'Actual5ul10xT4PNK ReactionBuffer',K.CONDITION)
        y=g.product(key('phosphorylated'),'Source5phosphorylatedRNAclasses;3endphosphatesnotconvertedby3phosphataseminusassumption',K.MOLECULAR)
        g.react(key('phosphorylate'),'Source5phosphorylationAFTERMgR/controlcleanup',S.PHOSPHORYLATION,((start,R.TEMPLATE),(pnk,R.CATALYST),(atp,R.STRUCTURAL),(pnkbuf,R.CONDITION)),(y,));start=y
        start = small_rna_library(g, arm, start)
        gel = g.input(key('gel_condition'), '6% PAGE; source specifies “fragments smaller than 50 nt”',
                      K.SELECTION)
        excised = g.product(key('gel_band'), 'Selected sequencing-library fraction in the excised gel',
                            K.MOLECULAR)
        excluded = g.product(key('gel_excluded'), 'Unselected gel fractions', K.WASTE)
        g.react(key('gel'), 'Select the reported fragment class on 6% PAGE', S.SELECTION,
                ((start, R.TEMPLATE), (gel, R.SELECTION)), (excised, excluded),
                source=SOURCE, reason='The source does not identify whether the threshold denotes insert or whole-library size.')
        g.discard(excluded, 'Gel fractions outside the selected material.')
        extraction = g.input(key('gel_recovery_condition'), 'Gel extraction conditions unresolved', K.CONDITION)
        start = g.product(key('gel_kept'), f'Gel-recovered {arm.upper()} sequencing library', K.LIBRARY)
        matrix = g.product(key('gel_matrix'), 'Spent excised gel matrix', K.WASTE)
        g.react(key('gel_recover'), 'Extract the library from the selected gel fraction', S.EXTRACTION,
                ((excised, R.TEMPLATE), (extraction, R.CONDITION)), (start, matrix), source=SOURCE)
        g.discard(matrix, 'Matrix remaining after library extraction; residual DNA and recovery are unassigned.')
        sequencing_source = 'Published NJU-seq Library construction, PMC10985248 JATS 508'
        sequencer = g.input(key('sequencer'), 'Source Illumina X-Ten acquisition context',
                            K.CONDITION, source=sequencing_source)
        loaded = g.product(key('loading'), f'Gel-recovered {arm.upper()} library sent for sequencing',
                           K.LIBRARY, state=start.state)
        g.react(key('submit'), 'Send the recovered library to Illumina X-Ten', S.GENERIC,
                ((start, R.TEMPLATE), (sequencer, R.CONDITION)), (loaded,),
                changes_molecule=False, source=sequencing_source)
        g.declare_reviewed_scope((sequencer.id, key('submit'), loaded.id), sequencing_source)
        g.sequence(loaded, SequencingPlan(
            limitation='Published Illumina X-Ten submission. The acquired read lengths, '
                       'index cycles and loaded primer geometry remain open.'))
    g.add_source_item(SourceItem('selected',SOURCE,'KnownpolyA-RNAtailorderingand5PNKsourcequalified;sealedend/readstatesunassembled.'));return _publication_coverage(g)

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();sc=tail_inventory()
    c('WholeliteralpolyAtail','p'+TAIL+'p','pAGCUAAAAAAAAAAAAp')
    c('Bothsourcepmarksretained',(sc.strands['polyA_ssRNA'].mod5,sc.strands['polyA_ssRNA'].mod3),('P','P'))
    c('TailprecedesMgR',g.steps['tr_digest'].inputs[0].material,'tr_tailed')
    c('NCcontainsnoMgRenzyme',[(i.material,i.role)for i in g.steps['nc_digest'].inputs if i.role==R.CATALYST],[])
    c('PNKfollowsactualMgRworkup',g.steps['tr_phosphorylate'].inputs[0].material,'tr_rna_clean_kept')
    c('PNKnotdephosphorylation',g.steps['tr_phosphorylate'].kind,S.PHOSPHORYLATION)
    c('TRandNCbothsequenced',sum(t.disposition==Disposition.SEQUENCING for t in g.terminals.values()),2)
    src=Source(sources_root()/'nju-seq__10.1016+j.crmeth.2024.100721'/'j.crmeth.2024.100721_PMC10985248.xml.txt','https://pmc-oa-opendata.s3.amazonaws.com/PMC10985248.1/PMC10985248.1.xml;Methods508')
    if have(c,src):c('Wholemodifiedtailagainstselectedoriginal',TAIL_WRITTEN in src.path.read_text(),True)
    c('Both source PNK reactions consume actual ATP',all(arm+'_atp' in {i.material for i in g.steps[arm+'_phosphorylate'].inputs} for arm in ('tr','nc')),True)
    c('Untransferred fragment stock has unassigned fate',g.terminals['fragment_stock_remainder'].disposition,Disposition.UNRESOLVED)
    c('Source-qualified publication gate',g.publication_problems(),[]);c.report()


PAGE_FILE='nju-seq.html'
SOURCE_TARGETS=(('Publishedmain504/508 selectedHeLatotalRNA/rRNAdepletion/DNase/fragmentation/actualprecipitantamounts/matchedTRNC1ugallocations. 5/3repeatassignment remains sourcequalified, not silentlynormalized.', ('hela_rna', 'rrna_probe', 'rnaseh', 'deplete_condition', 'rrna_hybridize', 'rnaseh_condition', 'rrna_deplete', 'dnase', 'digest_probe', 'deplete_clean_condition', 'deplete_clean', 'fragment_stock', 'fragment', 'fragment_precipitants', 'add_precipitants', 'fragment_precipitate_condition', 'fragment_precipitate', 'allocate_pair')), ('Samepublishedmain508 actualTRtailbeforeMgR/RNAClean/5primePNKATP/historicalNEBsmallRNAkit/PAGE/XTen. Bothliteralterminalpmarks retained; wholeends/kitintermediates/readmaskunassembled.', ('tr_tail', 'tr_tail_ligation_stock', 'tr_tail_ligate', 'tr_mgr', 'tr_digest', 'tr_rna_clean_condition', 'tr_rna_clean', 'tr_pnk', 'tr_atp', 'tr_pnk_buffer', 'tr_phosphorylate', 'tr_gel_condition', 'tr_gel', 'tr_gel_recovery_condition', 'tr_gel_recover', 'tr_gel_kept')), ('Samepublishedmain508 says exactsameprocess forNCwithoutMgRprotein. Separateactualcontrolproducer; no pooling or enzyme introducedintoNC.', ('nc_tail', 'nc_tail_ligation_stock', 'nc_tail_ligate', 'nc_mock', 'nc_digest', 'nc_rna_clean_condition', 'nc_rna_clean', 'nc_pnk', 'nc_atp', 'nc_pnk_buffer', 'nc_phosphorylate', 'nc_gel_condition', 'nc_gel', 'nc_gel_recovery_condition', 'nc_gel_recover', 'nc_gel_kept')))

def _publication_coverage(g):
    g.cover_source_item(SourceCoverage('selected','modelled','tr_gel_kept'))
    for source,targets in SOURCE_TARGETS:
        for target in targets:
            key='reviewed_'+target
            g.add_source_item(SourceItem(key,'Selected source scope: '+target,source))
            g.cover_source_item(SourceCoverage(key,'modelled',target))
    return g.require_publishable()

def walkthrough(graph):
    def state(stage):
        sc=Scene()
        if stage=='tail':
            sc=tail_inventory()
            sc.strand('rna',[role('recipient RNA fragment; actual end handling unassembled',inferred=True)],label='RNA substrate; not a manufactured 3′OH')
        elif stage in ('digested','phosphorylated'):
            parts=[role('retained upstream RNA',inferred=True),role('Nm residue',length_bp=1,inferred=True),role('Nm+1 residue',length_bp=1,inferred=True)]
            sc.strand('tr',parts,label='INFERRED — MgR stop class',mod5='phosphate' if stage=='phosphorylated' else '')
            sc.mark('tr','Nm+1 residue','Accumulated 3′end is one residue after Nm')
            sc.note('tr','MgR degrades 3′ to 5′; exact original RNA and terminal chemistry remain unassigned')
            sc.strand('nc',[role('matched no-MgR RNA population; same tail/other handling',inferred=True)],label='NC comparison',mod5='phosphate' if stage=='phosphorylated' else '')
        elif stage=='library':
            for arm in ('TR','NC'):
                sc.strand(arm,[role('historical kit DNA arm',inferred=True),role('RNA-derived DNA insert',inferred=True),role('opposite DNA arm; exact sequences unassembled',inferred=True)],label='INFERRED — '+arm+' DNA library class')
        else:
            names={'paired':'separate fragmented RNA inputs for MgR and control','tailed':'source tail-ligation product mixture; exact junctions/ends unassembled'}
            sc.strand('rna',[role(names[stage],inferred=True)],label='INFERRED — RNA population class')
        return sc
    w=Workflow(MolecularState('Fragmented RNA for the matched preparations',tuple(state('paired').rows())),track_graph=False)
    def add(action,stage,name,note):w.react(action,state(stage).rows(),name=name,note=note)
    add('Supply the poly(A) RNA tail','tail',
        'Source whole RNA ordering; both terminal p marks retained',
        'Each1 µg RNA contribution is supplied3 µl25 µM pAGCUAAAAAAAAAAAAp. This is a pre-synthesized RNA oligo, not enzymatic polyadenylation or a DNA oligo-dT primer. Both source terminal phosphate marks remain visible; exact recipient ends, ligase/cofactor identity and phosphate handling remain unassembled.')
    add('Ligate the RNA tail','tailed',
        'INFERRED — source-positive preparation; sealed junction geometry unresolved',
        'The source ligates this tail to help MgR engage fragments with complex secondary structure. Whole RNA/adapter occupancy and terminal processing are not established by the ordering string. The diagram does not delete the3′p, manufacture a3′OH or add an undocumented phosphatase to make an imagined reaction work.')
    add('MgR digestion and untreated comparison','digested',
        'INFERRED — selected MgR pausing class at Nm+1',
        'TR:30 µg MgR in60 µl with20 mM Tris-Cl pH8.0,100 mM KCl and0.01 mM ZnCl2;37°C30 min. NC omits MgR protein. The published Results/Fig1 place the accumulated endpoint at Nm+1, one base on the3′side of Nm, during3′to5′degradation. The drawing is a source-supported class, not universal pausing, exact MgR entry chemistry or a fully sequenced tissue RNA.')
    add('Phosphorylate the recovered RNA at its 5′ end','phosphorylated',
        'INFERRED — recovered RNA end classes receive 5′phosphate',
        'RNA Clean & Concentrator5 recovery precedes the PNK reaction:39 µl RNA,5 µl10× T4PNK buffer,5 µl10 mM ATP and1 µl T4PNK3′phosphatase-minus. This step supplies5′phosphate; it does not establish or repair the earlier tail-ligation/MgR entry state and does not remove all3′phosphate ends.')
    cdna = graph.materials['tr_sr_cdna'].state
    w.react('Ligate small-RNA adapters and reverse-transcribe', cdna.rows(),
            name='INFERRED — local vendor-reference first-strand cDNA',
            note='The two preparations each use the named E7580 kit. The treated-branch reference shows '
                 'a copied 5′ adaptor interval after eligible RNA is reverse-transcribed. '
                 'The study lot and native occupied ends remain unassigned.')
    pcr_product = graph.materials['tr_kit_product'].state
    w.react('Amplify and index the separate DNA libraries', pcr_product.rows(),
            name='INFERRED — E7580 SR-primer daughter in the treated-branch mixture',
            note='The same conditional local contact applies to the matched no-MgR library. '
                 'The study lot and native indexed-primer footprint remain open. The '
                 'full workflow shows the SR primer footprint and both production branches.')
    add('Size-select the two libraries separately','library',
        'INFERRED — gel-recovered library classes remain separate',
        'The source specifies fragments smaller than 50 nt without resolving whether this is insert or whole-library size. The recovered material proceeds to sequencing separately from the spent gel.')
    return w


def render_page():
    from page import head,caveat
    from chemdraw import panel
    from protocol_views import assemble_page,WorkflowSection
    from seqprimers import unresolved_read_content_table
    g=protocol_graph()
    content = [
        head('NJU-seq'),
        '<main class="wrap" data-protocol-complete="true"><h1>NJU-seq</h1>',
        '<p><a href="https://doi.org/10.1016/j.crmeth.2024.100721">Defining published article</a> · '
        '<a href="01_chem.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        '<p>Illumina X-Ten reads report surviving RNA endpoints. The selected MgR '
        'accumulation site is one residue 3′ of the Nm site. Run, read and index '
        'cycle counts remain unassigned.</p>',
        '<details><summary>Read settings</summary>',
        unresolved_read_content_table(None, g.sequencing['tr_loading'].limitation, declared_only=True),
        '</details>',
        '<h2 id="preparation">Library preparation</h2>',
        '<p>Matched MgR-treated and untreated preparations share the same poly(A) RNA tail '
        'ligation, 5′ phosphorylation and library construction.</p>',
        caveat('INFERRED — the RNA endpoints and E7580 reference contact are conditional. '
               'The tail order is published. Native recipient ends and whole-library geometry remain open.'),
        workflow_panel(walkthrough(g)),
        '<details><summary>Published RNA tail and E7580 reference</summary>',
        panel(tail_inventory().rows(), caption='Published poly(A)-ssRNA tail with both terminal phosphates'),
        caveat(
            'INFERRED — the common SR primer and copied 5′ adaptor form a local contact '
            f'in the <a href="{NEB_E7580_OLIGOS}">E7580 vendor reference</a>. '
            'Native kit lot and occupancy remain open.'),
        '</details>',
        '<details><summary>Full workflow, stock fractions and source limits</summary>',
        '<p>The published main text at 504/508 says depletion is repeated “5/3” times '
        'without a resolved branch assignment. The PAGE text gives fragments smaller than '
        '50 nt without distinguishing insert and whole-library size. Nm-VAQ and analytical '
        'substrate assays are separate source branches.</p>',
        WorkflowSection('Selected published preparation'),
        '</details></main>',
    ]
    return assemble_page(g,content)

if __name__=='__main__':selftest()
