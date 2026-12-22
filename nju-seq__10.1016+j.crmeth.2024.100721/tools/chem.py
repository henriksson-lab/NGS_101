"""NJU-seq profiling of total HeLa RNA in matched treated and control preparations."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition,SourceCoverage,DetailView
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
import illumina as il
import seqprimers as sp
TITLE='NJU-seq: selected HeLa TR/NC pair'
SOURCE='Published PMC10985248, Fig. 1C–D and STAR Methods library construction. Total HeLa RNA profiling.'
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


KIT_OLIGO_SOURCE = "NEB E7580 Set 2, manual v9.0_07/25, p. 17"
RNA = role("Selected HeLa RNA insert")
ADAPTER_3 = Segment("3′ SR adapter", "AGATCGGAAGAGCACACGTCT", inferred=True)
ADAPTER_5 = Segment("5′ SR adapter", il.TRUSEQ_SMALL_RNA_RA5.replace("T", "U"), inferred=True)
RT_PRIMER = Segment("SR RT primer", "AGACGTGTGCTCTTCCGATCT", inferred=True)
PCR_FOOTPRINT = il.TRUSEQ_SMALL_RNA_RA5[:21]
SR_PRIMER = Construct((
    Segment("P5", il.P5, "p5", inferred=True),
    Segment("SR footprint", PCR_FOOTPRINT, inferred=True),
), name="SR PCR primer")
INDEX_PRIMER = Construct((
    Segment("P7", il.P7, "p7", inferred=True),
    Segment("i7", "NNNNNN", "cbc", inferred=True, feature=feature(
        "nju.e7580.i7", "sample_index", "whitelist", whitelist=KIT_OLIGO_SOURCE)),
    Segment("Index PCR arm", il.TRUSEQ_READ2, "r2", inferred=True),
), name="Set 2 indexed primer family")
READ_PRIMERS = (
    sp.custom("Read 1", "5′ SR adapter-derived Read 1 footprint", il.TRUSEQ_SMALL_RNA_RA5,
              KIT_OLIGO_SOURCE, "Inferred insert-adjacent footprint."),
    sp.custom("Read 2", "Compatible TruSeq Read 2 contact", il.TRUSEQ_READ2,
              KIT_OLIGO_SOURCE, "Inferred contact on the indexed PCR arm."),
)


def adapted_rna(parts, *, primer=None):
    """Show the ligatable and primer-bound kit-family material."""
    scene = Scene()
    scene.strand("insert", parts, mod3="NH2", mod5="" if len(parts) == 3 else "P",
                 label="Inferred kit-adapted RNA")
    scene.junction("insert", RNA.name, ADAPTER_3.name, "3′ adapter ligation")
    if len(parts) == 3:
        scene.junction("insert", ADAPTER_5.name, RNA.name, "5′ adapter ligation")
    else:
        scene.ligation_end("insert", RNA.name, kind="single-strand", polarity="5-prime", owner="substrate")
    if primer is not None:
        scene.anneal("insert primer", [primer], to="insert", pair=(primer.name, ADAPTER_3.name))
        scene.strand("excess adapter", [ADAPTER_3], label="Excess 3′ adapter", mod5="rApp", mod3="NH2")
        scene.anneal("blocking primer", [primer], to="excess adapter", pair=(primer.name, ADAPTER_3.name))
    return scene


def sr_cdna_reference(adapted):
    view = Scene()
    rna = adapted.strands["insert"]
    parts = (RT_PRIMER, RNA, Segment("Copy of 5′ SR adapter", revcomp(il.TRUSEQ_SMALL_RNA_RA5),
                                     inferred=True))
    view.strand("adapted RNA", rna.segs, mod3=rna.mod3)
    view.anneal("first cDNA", parts, to="adapted RNA", pair=(RT_PRIMER.name, ADAPTER_3.name),
                unpaired=(RNA.name,), label="Inferred RNA-derived cDNA")
    return view


def small_rna_library(g, arm, rna):
    """Source-matched kit mechanism on one prepared RNA population."""
    prefix = arm + '_'
    scope = []
    def reagent(suffix, label, kind, port, *, source=NEB_SMALL_RNA, **kwargs):
        key = prefix + suffix
        scope.append(key)
        return (g.input(key, label, kind, source=source, **kwargs), port)

    def react(suffix, start, label, kind, ports, product, **kw):
        key = prefix + suffix
        scope.append(key)
        g.react(key, label, kind, ((start, R.TEMPLATE), *ports), (product,),
                source=NEB_SMALL_RNA, **kw)

    def ligate(suffix, start, rna_end, sequence, state, *, mod5="", mod3=""):
        adapter = Scene()
        adapter.strand("kit adapter", [sequence], mod5=mod5, mod3=mod3)
        adapter.ligation_end("kit adapter", sequence.name, kind="single-strand",
                             polarity="5-prime" if rna_end == 3 else "3-prime", owner="adapter")
        added = reagent(suffix + '_adaptor', f'Inferred NEBNext {rna_end}′ SR adapter',
                        K.ADAPTER, R.STRUCTURAL, state=adapter, inferred=True, source=KIT_OLIGO_SOURCE)
        enzyme = reagent(suffix + '_ligase', f'{rna_end}′ ligation enzyme mix',
                         K.CATALYST, R.CATALYST)
        product = g.product(prefix + suffix + '_product',
                            f'RNA with the {rna_end}′ kit adapter ligated', K.MOLECULAR,
                            state=state, inferred=True, source=KIT_OLIGO_SOURCE)
        react(suffix, start, f'Ligate the {rna_end}′ SR adapter to compatible RNA', S.LIGATION,
              (added, enzyme), product, geometry=AdapterLigationGeometry.known(
                  'single-strand', adapter,
                  statement=f'The named kit ligates the adapter at the RNA {rna_end}′ end. '
                            'The depicted substrate is the compatible end class.'))
        return product

    joined_three = ligate('sr_ligate_three', rna, 3, ADAPTER_3, adapted_rna((RNA, ADAPTER_3)),
                          mod5="rApp", mod3="NH2")
    primer = reagent('sr_rt_primer', 'Inferred SR RT primer', K.OLIGO, R.STRUCTURAL,
                     state=Construct([RT_PRIMER]), inferred=True, source=KIT_OLIGO_SOURCE)
    blocked = g.product(prefix + 'sr_after_annealing',
                        'Adapter-ligated RNA and excess 3′ adapter paired with RT primer', K.MOLECULAR,
                        state=adapted_rna((RNA, ADAPTER_3), primer=RT_PRIMER), inferred=True)
    retained_primer = g.product(prefix + 'sr_retained_rt_primer',
                                'RT primer contribution already present after annealing', K.OLIGO,
                                state=Construct([RT_PRIMER]), inferred=True)
    anneal = prefix + 'sr_anneal_primer'
    scope.append(anneal)
    g.react(anneal, 'Bind the RT primer and mask excess 3′ adapter', S.HYBRIDIZATION,
            ((joined_three, R.TEMPLATE), primer), (blocked, retained_primer),
            source=NEB_SMALL_RNA,
            reason='Primer annealing masks excess 3′ adapter in the same tube. Occupancy remains open.')
    joined_five = ligate('sr_ligate_five', blocked, 5, ADAPTER_5,
                         adapted_rna((ADAPTER_5, RNA, ADAPTER_3), primer=RT_PRIMER), mod3="OH")
    rt = reagent('sr_rt_enzyme', 'ProtoScript II reverse transcriptase', K.CATALYST, R.CATALYST)
    view = sr_cdna_reference(joined_five.state)
    cdna = g.product(prefix + 'sr_cdna', 'RNA-derived cDNA before indexing',
                     K.MOLECULAR, state=view, inferred=True)
    react('sr_reverse_transcribe', joined_five, 'Copy the adapted RNA from the retained primer',
          S.REVERSE_TRANSCRIPTION, ((retained_primer, R.STRUCTURAL), rt), cdna)
    common = reagent('sr_pcr_first', 'Inferred E7580 common SR primer', K.OLIGO, R.STRUCTURAL,
                     state=SR_PRIMER, inferred=True, source=KIT_OLIGO_SOURCE)
    indexed_primer = reagent('sr_pcr_indexed', 'Inferred E7580 Set 2 index-primer family',
                             K.OLIGO, R.STRUCTURAL, state=INDEX_PRIMER, inferred=True, source=KIT_OLIGO_SOURCE)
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
        (PCRStrandContact('first cDNA', common[0].id, SR_PRIMER, len(PCR_FOOTPRINT)),),
        "The common SR primer binds the copied 5′ adapter before the indexed primer can bind its daughter.",
    )
    sr_copy, = geometry.bindings()
    indexed_copy = PrimerExtension(
        sr_copy.product("SR primer daughter"), INDEX_PRIMER, len(RT_PRIMER.top),
        "The indexed primer binds the copied RT-primer interval and adds i7 and P7.",
    )
    final = Construct((
        SR_PRIMER.segments[0],
        Segment("5′ SR adapter copy", il.TRUSEQ_SMALL_RNA_RA5, "r1", inferred=True),
        RNA,
        *complement_segments(INDEX_PRIMER.segments),
    ), name="Inferred E7580 Set 2 library")
    if final.top() != Construct(complement_segments(indexed_copy.product().segments)).top():
        raise ValueError("Both inferred PCR extensions must account for the final library")
    product_view = Scene.duplex(final.segments, unpaired=(RNA.name + "'",))
    product_view.strand("first cDNA", view.strands["first cDNA"].segs,
                        label="First cDNA can remain in the PCR mixture")
    product_view.strand("adapted RNA", view.strands["adapted RNA"].segs, mod3="NH2",
                        label="RNA template can remain in the PCR mixture")
    product_view.strand("SR primer daughter", indexed_copy.template.segments,
                        label="Template for indexed-primer extension")
    indexed = g.product(prefix + 'kit_product', 'Indexed E7580-compatible DNA and PCR companions',
                        K.MOLECULAR, state=product_view, chemical_state=final, inferred=True)
    react('smallrna_kit', cdna, 'Copy both PCR arms to make the indexed library',
          S.PCR, (common, indexed_primer, (polymerase, R.CATALYST),
                  (mix_components, R.STRUCTURAL)), indexed, geometry=geometry)
    if arm == "tr":
        g.annotate(DetailView(prefix + 'smallrna_kit', "Set 2 indexed-primer contact on the SR daughter",
                              indexed_copy.statement, state=indexed_copy.rows()))
    g.declare_reviewed_scope(tuple(scope), NEB_SMALL_RNA)
    return indexed

def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE, representation="published_instance")
    x = g.input("hela_rna", "Total HeLa RNA used for the rRNA endpoint profile",
                K.MOLECULAR, primary=True)
    def clean(key,label):
        nonlocal x
        b=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','SourcephysicallyretainedRNApreparation;yield/carryoverunassigned',K.MOLECULAR);w=g.product(key+'_waste','Actualphysicalworkupfraction',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(b,R.CONDITION)),(y,w));g.discard(w,'Physicalfractionnotcompletechemicalselection');x=y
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
            b=g.input(key(k+'_condition'),label,K.CONDITION);y=g.product(key(k+'_kept'),kept_label,kept_kind,state=start.state,inferred=start.inferred);w=g.product(key(k+'_waste'),'Actualsourcewash/gelunretainedfraction',K.WASTE);g.react(key(k),label,S.CLEANUP,((start,R.TEMPLATE),(b,R.CONDITION)),(y,w));g.discard(w,'Physicalworkupnotperfectmolecularseparation');start=y
        tail=g.input(key('tail'),'Source3ul25uMpolyA-ssRNAadaptor',K.ADAPTER,state=tail_inventory(),chemical_state={'polymer':'RNA','five_prime':'P','three_prime':'P','written':TAIL_WRITTEN,'scope':'Bothliteralpmarksretained;completefragmentendhandling/MgRentrygeometryunassembled'})
        c = g.input(key('tail_ligation_stock'), 'Source tail-ligation mixture; exact catalyst and cofactor open',
                    K.CATALYST)
        tailed = Scene()
        tailed.strand("tailed RNA", (RNA, Segment("Reported RNA tail", TAIL)), mod3="P",
                      label="Reported 3′ tail placement, with printed distal phosphate")
        tailed.junction("tailed RNA", RNA.name, "Reported RNA tail", "Reported ligation")
        y = g.product(key('tailed'), 'RNA with reported tail placement', K.MOLECULAR,
                      state=tailed, inferred=True)
        geom = AdapterLigationGeometry.known(
            'single-strand', end_inventory(tail.state),
            statement='Figure 1C places ligation at the selected fragment 3′ end. Methods '
                      'print the RNA donor with 5′ and 3′ phosphates. Recipient end chemistry, '
                      'catalyst assignment and the full sealed junction remain open.')
        g.react(key('tail_ligate'),'Attach the reported RNA tail before the treated/control comparison',S.LIGATION,((start,R.TEMPLATE),(tail,R.STRUCTURAL),(c,R.CATALYST)),(y,),geometry=geom);start=y
        if arm == "tr":
            c = g.input(key("mgr"), "Source RNA exonuclease treatment", K.CATALYST)
            kind, input_role = S.DIGESTION, R.CATALYST
            label = "Recover RNA ends enriched one residue past Nm"
            processed = stop_scene()
        else:
            c = g.input(key("mock"), "Matched procedure without the exonuclease", K.CONDITION)
            kind, input_role = S.THERMAL_TREATMENT, R.CONDITION
            label = "Carry the matched control without exonuclease"
            processed = tailed
        y = g.product(key("digest_product"), f"{arm.upper()} RNA before cleanup", K.MOLECULAR,
                      state=processed, inferred=True)
        g.react(key("digest"), label, kind, ((start, R.TEMPLATE), (c, input_role)), (y,))
        start = y
        cleanup('rna_clean', 'Recover RNA after the exonuclease or control incubation')
        pnk=g.input(key('pnk'),'Actual1ulT4PNK3prime-phosphatase-minus; source39ulRNAinput',K.CATALYST)
        atp=g.input(key('atp'),'Actual5ul10mM ATP contribution',K.MOLECULAR)
        pnkbuf=g.input(key('pnk_buffer'),'Actual5ul10xT4PNK ReactionBuffer',K.CONDITION)
        phosphorylated = stop_scene() if arm == "tr" else Scene()
        if arm == "tr":
            phosphorylated.strands["RNA"].mod5 = "P"
        else:
            phosphorylated.strand("RNA", tailed.strands["tailed RNA"].segs, mod5="P", mod3="P",
                                  label="5′-phosphorylated control; distal processing remains open")
        y = g.product(key('phosphorylated'), '5′-phosphorylated RNA classes with unresolved 3′ ends',
                      K.MOLECULAR, state=phosphorylated, inferred=True)
        g.react(key('phosphorylate'),'Add the RNA 5′ phosphate before the kit reactions',S.PHOSPHORYLATION,((start,R.TEMPLATE),(pnk,R.CATALYST),(atp,R.STRUCTURAL),(pnkbuf,R.CONDITION)),(y,));start=y
        start = small_rna_library(g, arm, start)
        gel = g.input(key('gel_condition'), '6% PAGE; source specifies “fragments smaller than 50 nt”',
                      K.SELECTION)
        library = start.chemical_state
        selected = Scene.duplex(library.segments, unpaired=(RNA.name + "'",))
        excised = g.product(key('gel_band'), 'Selected sequencing-library fraction in the excised gel',
                            K.MOLECULAR, state=selected, chemical_state=library, inferred=True)
        excluded = g.product(key('gel_excluded'), 'Unselected gel fractions', K.WASTE)
        g.react(key('gel'), 'Select the reported fragment class on 6% PAGE', S.SELECTION,
                ((start, R.TEMPLATE), (gel, R.SELECTION)), (excised, excluded),
                source=SOURCE, reason='The source does not identify whether the threshold denotes insert or whole-library size.')
        g.discard(excluded, 'Gel fractions outside the selected material.')
        extraction = g.input(key('gel_recovery_condition'), 'Gel extraction conditions unresolved', K.CONDITION)
        start = g.product(key('gel_kept'), f'Gel-recovered {arm.upper()} sequencing library', K.LIBRARY,
                          state=excised.state, chemical_state=excised.chemical_state, inferred=True)
        matrix = g.product(key('gel_matrix'), 'Spent excised gel matrix', K.WASTE)
        g.react(key('gel_recover'), 'Extract the library from the selected gel fraction', S.EXTRACTION,
                ((excised, R.TEMPLATE), (extraction, R.CONDITION)), (start, matrix), source=SOURCE)
        g.discard(matrix, 'Matrix remaining after library extraction; residual DNA and recovery are unassigned.')
        sequencing_source = 'Published NJU-seq Library construction, PMC10985248 JATS 508'
        sequencer = g.input(key('sequencer'), 'Source Illumina X-Ten acquisition context',
                            K.CONDITION, source=sequencing_source)
        loaded = g.product(key('loading'), f'Gel-recovered {arm.upper()} library sent for sequencing',
                           K.LIBRARY, state=start.state, chemical_state=start.chemical_state, inferred=True)
        g.react(key('submit'), 'Send the recovered library to Illumina X-Ten', S.GENERIC,
                ((start, R.TEMPLATE), (sequencer, R.CONDITION)), (loaded,),
                changes_molecule=False, source=sequencing_source)
        g.declare_reviewed_scope((sequencer.id, key('submit'), loaded.id), sequencing_source)
        g.sequence(loaded, SequencingPlan(
            library=loaded.chemical_state, primers=READ_PRIMERS,
            acquired_roles=("Read 1", "Read 2"), unassigned_roles=("Index 1 (i7)",),
            read_uses={"Read 1": "undetermined", "Read 2": "undetermined"},
            limitation="The paired layout is verified for the deposited HeLa samples. The exact "
                       "run cycles, i7 acquisition and how mate 2 was used for analysis remain open."))
    g.add_source_item(SourceItem('selected',SOURCE,'KnownpolyA-RNAtailorderingand5PNKsourcequalified;sealedend/readstatesunassembled.'));return _publication_coverage(g)

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();sc=tail_inventory()
    c('WholeliteralpolyAtail','p'+TAIL+'p','pAGCUAAAAAAAAAAAAp')
    c('Bothsourcepmarksretained',(sc.strands['polyA_ssRNA'].mod5,sc.strands['polyA_ssRNA'].mod3),('P','P'))
    c('TailprecedesMgR',g.steps['tr_digest'].inputs[0].material,'tr_tailed')
    c('The total-RNA rRNA profile enters fragmentation without rRNA depletion',
      g.steps['fragment'].inputs[0].material, 'hela_rna')
    c('NCcontainsnoMgRenzyme',[(i.material,i.role)for i in g.steps['nc_digest'].inputs if i.role==R.CATALYST],[])
    c('PNKfollowsactualMgRworkup',g.steps['tr_phosphorylate'].inputs[0].material,'tr_rna_clean_kept')
    c('PNKnotdephosphorylation',g.steps['tr_phosphorylate'].kind,S.PHOSPHORYLATION)
    c('TRandNCbothsequenced',sum(t.disposition==Disposition.SEQUENCING for t in g.terminals.values()),2)
    src=Source(sources_root()/'nju-seq__10.1016+j.crmeth.2024.100721'/'j.crmeth.2024.100721_PMC10985248.xml.txt','https://pmc-oa-opendata.s3.amazonaws.com/PMC10985248.1/PMC10985248.1.xml;Methods508')
    if have(c,src):c('Wholemodifiedtailagainstselectedoriginal',TAIL_WRITTEN in src.path.read_text(),True)
    c('Both source PNK reactions consume actual ATP',all(arm+'_atp' in {i.material for i in g.steps[arm+'_phosphorylate'].inputs} for arm in ('tr','nc')),True)
    c('Untransferred fragment stock has unassigned fate',g.terminals['fragment_stock_remainder'].disposition,Disposition.UNRESOLVED)
    for arm in ("tr", "nc"):
        plan = g.sequencing[arm + "_loading"]
        c(arm + " library has the inferred P5/P7 termini",
          (plan.library.top().startswith(il.P5), plan.library.top().endswith(revcomp(il.P7))),
          (True, True))
        c(arm + " library retains both supported arms through gel and submission",
          plan.library is g.materials[arm + "_kit_product"].chemical_state, True)
    c("Set 2 SR primer matches the printed vendor order",
      SR_PRIMER.top(), "AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA")
    c('Source-qualified publication gate',g.publication_problems(),[]);c.report()


PAGE_FILE='nju-seq.html'
SOURCE_TARGETS = (("Published Results and Fig. 1C–D select total HeLa RNA for rRNA endpoint profiling. "
                   "Methods 508 describes fragmentation, precipitation and shared allocations.",
                   ("hela_rna", "fragment_stock", "fragment", "fragment_precipitants", "add_precipitants",
                    "fragment_precipitate_condition", "fragment_precipitate", "allocate_pair")), ('Samepublishedmain508 actualTRtailbeforeMgR/RNAClean/5primePNKATP/historicalNEBsmallRNAkit/PAGE/XTen. Bothliteralterminalpmarks retained; wholeends/kitintermediates/readmaskunassembled.', ('tr_tail', 'tr_tail_ligation_stock', 'tr_tail_ligate', 'tr_mgr', 'tr_digest', 'tr_rna_clean_condition', 'tr_rna_clean', 'tr_pnk', 'tr_atp', 'tr_pnk_buffer', 'tr_phosphorylate', 'tr_gel_condition', 'tr_gel', 'tr_gel_recovery_condition', 'tr_gel_recover', 'tr_gel_kept')), ('Samepublishedmain508 says exactsameprocess forNCwithoutMgRprotein. Separateactualcontrolproducer; no pooling or enzyme introducedintoNC.', ('nc_tail', 'nc_tail_ligation_stock', 'nc_tail_ligate', 'nc_mock', 'nc_digest', 'nc_rna_clean_condition', 'nc_rna_clean', 'nc_pnk', 'nc_atp', 'nc_pnk_buffer', 'nc_phosphorylate', 'nc_gel_condition', 'nc_gel', 'nc_gel_recovery_condition', 'nc_gel_recover', 'nc_gel_kept')))

def _publication_coverage(g):
    g.cover_source_item(SourceCoverage('selected','modelled','tr_gel_kept'))
    for source,targets in SOURCE_TARGETS:
        for target in targets:
            key='reviewed_'+target
            g.add_source_item(SourceItem(key,'Selected source scope: '+target,source))
            g.cover_source_item(SourceCoverage(key,'modelled',target))
    return g.require_publishable()

def stop_scene():
    scene = Scene()
    scene.strand('RNA', (role('retained upstream RNA', inferred=True),
                         role('Nm', length_bp=1, inferred=True),
                         role('Nm+1', length_bp=1, inferred=True)),
                 label='Inferred MgR-treated endpoint class')
    scene.mark('RNA', 'Nm+1', 'Accumulated 3′ end')
    return scene


def render_page():
    from page import head
    from chemdraw import panel, protocol_graph_panels
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph()
    reads = (
        SourceRead("Read 1", None, "Inferred insert-sense mate entering at the original RNA 5′ end.",
                   "undetermined"),
        SourceRead("Read 2", None, "Opposite mate entering from the RNA 3′ end in the "
                   "inferred kit geometry. Its role in scoring is open.", "undetermined"),
    )
    readouts = [
        SequencingReadout(terminal, caption=f"Inferred E7580 Set 2 duplex and read entries · {label}",
                          reads=reads).render_library(graph)
        for terminal, label in (("tr_loading", "treated"), ("nc_loading", "control"))
    ]
    return assemble_page(graph, [
        head('NJU-seq'), '<main class="wrap" data-protocol-complete="true"><h1>NJU-seq</h1>',
        '<p>Map native HeLa RNA 2′-O-methylation candidates by comparing recovered ends '
        'in treated and untreated material. '
        '<a href="https://doi.org/10.1016/j.crmeth.2024.100721">Published NJU-seq study</a>.</p>',
        '<p class="research-notes"><a href="01_chem.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From the recovered RNA ends to separate libraries</h2>',
        '<p>The substrate ends needed by the E7580 adapters are conditional. The paper prints '
        'the RNA tail with a distal phosphate, while the kit 3′ adapter requires a hydroxyl. '
        'The fate of the phosphate in the control and residual ATP after PNK remain open.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tr_gel_kept", "tr_rna"),
        )),
        '<p>The control follows the same adapter, PCR and gel route after mock treatment. '
        'Its matching workflow is available in the protocol details.</p>',
        '<p>The paper reports “fragments smaller than 50 nt.” The inferred duplex has more '
        'than 50 base pairs of kit sequence alone, so the precise size target remains open.</p>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>The <a href="https://www.ebi.ac.uk/ena/browser/view/PRJNA685323">deposited HeLa runs</a> '
        'confirm paired-end HiSeq X Ten acquisition. Endpoint pile-up one nucleotide past a site '
        'in treated material supports an Nm call using the matched control for comparison. '
        'The authors count the aligned 3′ ends after adapter trimming. Their main profiling '
        'Methods leave the use of each mate open.</p>',
        *readouts, '</section>',
        '<details><summary>Published RNA tail and E7580 primer evidence</summary>',
        panel(tail_inventory().rows(), caption='Published poly(A) RNA tail with two terminal phosphates.'),
        f'<p>The <a href="{NEB_E7580_OLIGOS}">E7580 manual v9.0_07/25</a> supplies the adapter '
        'and primer families. The selected index, exact historical lot and physical sequencing '
        'primer stocks remain open.</p>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        '</details></main>',
    ], collapse_detail_views=True)

if __name__=='__main__':selftest()
