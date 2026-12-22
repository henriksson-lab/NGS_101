"""Published 2OMe-seq Method 1 high- and low-dNTP pair."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from dataclasses import replace
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp, MolecularState, Workflow, workflow_panel
from protocol_model import role
import seqprimers as sp
from illumina import P5, P7, TRUSEQ_SMALL_RNA_PCR_ARM, TRUSEQ_SMALL_RNA_RA3, TRUSEQ_SMALL_RNA_RA5
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import AnnotationSlot, DetailView
TITLE='2OMe-seq Method1 without fragmentation'
SOURCE='PublishedPMC5388417 Methods70/Fig1;publishedSI File006 Method2 lines215–277 inspectedonlyasseparatealternative. Twooriginals; nofullsource/absenceaudit.'
RT_BODY=revcomp(TRUSEQ_SMALL_RNA_RA3)
ADAPTER=revcomp(TRUSEQ_SMALL_RNA_RA5)

def inventory(name):
    sc=Scene()
    if name=='rt':sc.strand('rt',[Segment('source_handle',RT_BODY),Segment('random_hexamer','N'*6,placeholder=True,note='RTprimingdegeneracy,notUMI')])
    else:sc.strand('adapter',[Segment('source_adapter',ADAPTER)],mod5='P',mod3='C3 spacer')
    return sc

def known_ends():
    sc = cdna_class()
    sc.strand('adapter', [Segment('source_adapter', ADAPTER)],
              mod5='P', mod3='C3 spacer')
    sc.ligation_end('adapter', 'source_adapter', kind='single-strand',
                    polarity='5-prime', owner='adapter',
                    text='Adapter 5′ phosphate')
    sc.ligation_end('cdna', 'RNA-derived cDNA to RT stop', kind='single-strand',
                    polarity='3-prime', owner='substrate', text='cDNA 3′ hydroxyl at the RT stop')
    return sc


def cdna_class(*,adapted=False,debris=False,ligation_ready=False,template_retained=False):
    parts=[Segment('RA3-derived RT handle',RT_BODY,'r2',inferred=True),
           Segment('random priming hexamer','N'*6,placeholder=True,inferred=True,note='Primer-derived degeneracy; not a UMI'),
           role('RNA-derived cDNA to RT stop',inferred=True)]
    if adapted:parts.append(Segment('ligated reverse-RA5 adapter',ADAPTER,'r1',inferred=True))
    sc=Scene();sc.strand('cdna',parts,mod3='C3 spacer' if adapted else 'OH',label='INFERRED — selected cDNA class')
    if adapted:
        sc.junction('cdna', 'RNA-derived cDNA to RT stop',
                    'ligated reverse-RA5 adapter', 'CircLigase II cDNA–adapter junction')
    if ligation_ready:
        sc.ligation_end('cdna', 'RNA-derived cDNA to RT stop', kind='single-strand',
                        polarity='3-prime', owner='substrate')
    if template_retained:
        sc.strand('parent RNA', [role('RNA template', inferred=True)],
                  label='Copresent before RNA digestion')
        sc.strand('free RT primer', list(inventory('rt').strands['rt'].segs),
                  label='Possible unincorporated RT primer')
    if debris:sc.strand('debris',[role('RNA cleavage products / free oligos',inferred=True)],label='Copresent until physical cleanup')
    return sc


FINISH_SOURCE = (
    "Published 2OMe-seq Method 1 names standard TruSeq primers. The compatible "
    "RP1 and RPI families are from Illumina Adapter Sequences #1000000002694 v22."
)
READ_PRIMER = sp.SeqPrimer(
    "Read 1", "Candidate RA5 sequencing contact", TRUSEQ_SMALL_RNA_RA5,
    "Illumina TruSeq Small RNA oligo table and the study’s reverse-RA5 ligation",
)


def library_class(first, second):
    reverse_daughter = second.product("RPI-initiated strand")
    final = PrimerExtension(
        reverse_daughter, first.primer, first.anneal_nt,
        "Reciprocal copying carries both TruSeq primer tails into the finished duplex.",
    ).product()
    names = ("P5 outer arm", "RP1 arm", "RA5 continuation", "RT-stop-to-priming insert",
             "Copied random hexamer", "RPI arm complement", "i7", "P7 outer arm complement")
    parts = tuple(replace(part, name=name) for name, part in zip(names, final, strict=True))
    scene = Scene()
    scene.strand("library", parts, label="Inferred Method 1 TruSeq-indexed library")
    other = complement_segments(parts)
    scene.anneal("library complement", other, to="library",
                 pair=(other[-1].name, parts[0].name),
                 unpaired=tuple(part.name for part in other if part.is_role_token()),
                 label="Complementary library strand")
    return scene


def primer_copy_reference(template_state):
    """Compute both contacts for a representative TruSeq Small RNA primer pair."""
    template = Construct(template_state.strands['cdna'].segs,
                         name='Selected single-stranded adapter-ligated cDNA')
    footprint = TRUSEQ_SMALL_RNA_RA5[:21]
    rp1 = Construct((Segment('RP1 P5 tail', P5, inferred=True),
                     Segment('RP1 3′ contact', footprint, inferred=True)))
    first = PrimerExtension(template, rp1, len(footprint),
                            'RP1 can copy the selected cDNA from the distal adapter.',
                            template_mod3='C3 spacer')
    rpi = Construct((
        Segment('RPI P7 tail', P7, inferred=True),
        Segment('Vendor RPI index', 'N' * 6, placeholder=True, inferred=True,
                feature=feature('ome-reference-index', 'sample_index', 'whitelist',
                                whitelist='Illumina TruSeq Small RNA Index Adapters table')),
        Segment('RPI 3′ arm', TRUSEQ_SMALL_RNA_PCR_ARM, inferred=True),
    ))
    second = PrimerExtension(first.product('Conditional RP1 daughter'), rpi, len(RT_BODY),
                             'The indexed primer can copy the RP1 daughter from the copied RT handle.')
    return first, second



def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance');stock=g.input('rna_stock','SourcetotalRNAstock;massunassignedbeyondtwo2ugallocations',K.MOLECULAR,primary=True)
    arms={a:g.product(a+'_rna','Source2ugRNAallocatedfor'+a+'dNTPMethod1library',K.MOLECULAR)for a in ('high','low')};rem=g.product('rna_remainder','UntransferredRNAstock;amountunassigned',K.MOLECULAR);g.react('allocate','Sourcehigh/lowlibraryallocations',S.SPLIT,((stock,R.TEMPLATE),),(*arms.values(),rem));g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Untransferredstock; source storage/fate unassigned'))
    for arm,x in arms.items():
        def key(k):return arm+'_'+k
        def clean(k,label,*,state=None):
            nonlocal x
            b=g.input(key(k+'_condition'),label,K.CONDITION);y=g.product(key(k+'_kept'),'SourcephysicallyretainedDNApreparation;yield/carryoverunassigned',K.MOLECULAR,state=x.state if state is None else state);w=g.product(key(k+'_waste'),'Actualsourcewash/gel/cleanupunretainedfraction',K.WASTE);g.react(key(k),label,S.CLEANUP,((x,R.TEMPLATE),(b,R.CONDITION)),(y,w));g.discard(w,'Physicalfractionnotperfectmolecularselectivity');x=y
        spike=g.input(key('spike'),'Source100nginvitroRNAspikepoolwhereused;selectedspike-containingcase,wholemixturecompositionunassembled',K.MOLECULAR);y=g.product(key('spiked'),'SourcebiologicalRNAplusstudysyntheticRNAcontribution',K.MOLECULAR);g.react(key('spike_mix'),'Source100ngspikeallocation',S.GENERIC,((x,R.TEMPLATE),(spike,R.SPIKE_IN)),(y,),changes_molecule=False);x=y
        primer=g.input(key('rt_primer'),'SourceRA3reversecomplement/randomhexamerRTprimer',K.OLIGO,state=inventory('rt'));enz=g.input(key('amv'),'SourceAMVRT.5Uul/20ulRT',K.CATALYST);nts=g.input(key('dntps'),'Source'+('1mM'if arm=='high'else'.004mM')+'finaldNTPasstated;per-base-versus-totalconventionunassigned',K.MOLECULAR);b=g.input(key('rt_buffer'),'Source42C30min;RTbuffer/primerconcentrationunassigned',K.CONDITION);y=g.product(key('rt_product'),'SourcecDNApopulation/RNA/freeprimerreaction;lowdNTPstopsnotperfectsite-specificconversion',K.MOLECULAR,state=cdna_class(template_retained=True));g.react(key('rt'),'Sourcehigh/lowdNTPRT',S.REVERSE_TRANSCRIPTION,((x,R.TEMPLATE),(primer,R.STRUCTURAL),(nts,R.STRUCTURAL),(enz,R.CATALYST),(b,R.CONDITION)),(y,));x=y
        heat=g.input(key('rt_heat'),'Source95C10minAMVinactivation',K.CONDITION);y=g.product(key('rt_stopped'),'SourceheatedRTmixture',K.MOLECULAR,state=x.state);g.react(key('rt_stop'),'SourceRTenzymeheatstop',S.THERMAL_TREATMENT,((x,R.TEMPLATE),(heat,R.CONDITION)),(y,));x=y
        rnases=g.input(key('rnases'),'Source1ulRNaseH+1ulRNaseCocktail37C30min',K.CATALYST);y=g.product(key('rna_digested'),'SourcecDNAandRNAcleavage/freeprimercompanionsbeforephysicalcleanup',K.MOLECULAR,state=cdna_class(debris=True));g.react(key('digest_rna'),'SourceRNAtemplateenzymaticdegradation',S.DIGESTION,((x,R.TEMPLATE),(rnases,R.CATALYST)),(y,));x=y
        clean('ampure', 'Recover cDNA and separate excess oligos with AMPure XP',
              state=cdna_class())
        clean('gel','Source10percentTBEureaPAGE70–300ntslice')
        elute=g.input(key('diffusion'),'SourceTE10mMTris/1mMEDTA37C16hmoderateshake',K.CONDITION);eluate=g.product(key('gel_eluate'),'Recovered soluble cDNA; one selected RT-derived end class shown',K.MOLECULAR,state=cdna_class(ligation_ready=True));res=g.product(key('gel_residue'),'Remaininggelslice/unrecoveredDNA;laterfateunassigned',K.MOLECULAR);g.react(key('diffuse'),'SourcepassivegelDNArecovery',S.EXTRACTION,((x,R.TEMPLATE),(elute,R.CONDITION)),(eluate,res));g.mark_terminal(Terminal(res.id,Disposition.UNRESOLVED,'Sourcegelrecoverydoesnotestablishcompleterecovery'));x=eluate;clean('precipitate','Sourceethanolprecipitation')
        donor = Scene()
        donor.strand('adapter', [Segment('source_adapter', ADAPTER)], mod5='P', mod3='C3 spacer')
        donor.ligation_end('adapter', 'source_adapter', kind='single-strand',
                           polarity='5-prime', owner='adapter')
        adapter=g.input(key('adapter'),'Source5P/3C3reverseRA5DNAadapter',K.ADAPTER,state=donor,chemical_state={'five_prime':'P','three_prime':'C3 spacer','polymer':'DNA'})
        circ=g.input(key('circligase'),'Source200UCircLigaseII65C6h;othercofactoramountsunassembled',K.CATALYST);y=g.product(key('adapted'),'Adapter-ligated and unligated cDNA classes; selected sealed strand shown',K.MOLECULAR,state=cdna_class(adapted=True));g.react(key('ligate'),'Sourceintermolecularadapter5PtocDNA3OHligation',S.LIGATION,((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(circ,R.CATALYST)),(y,),geometry=AdapterLigationGeometry.known('single-strand',adapter.state,x.state,statement='Published Methods 70 gives the full 5′-phosphorylated, 3′-blocked donor and the cDNA 3′ hydroxyl. Native cDNA varies with the RT stop.'));x=y
        first_reference, second_reference = primer_copy_reference(x.state)
        mix = g.input(key('pcr_mix'), 'Aggregate source PCR supplies with standard TruSeq primers',
                      K.MOLECULAR)
        f = g.product(key('pcr_f'), 'Forward contribution with the standard RP1 footprint',
                      K.OLIGO, state=first_reference.primer, inferred=True, source=FINISH_SOURCE)
        r = g.product(key('pcr_r'), 'Candidate RPI family with unassigned index member',
                      K.OLIGO, state=second_reference.primer, inferred=True, source=FINISH_SOURCE)
        e = g.product(key('pcr_e'), 'Catalyst contribution', K.CATALYST)
        b = g.product(key('pcr_b'), 'Buffer contribution', K.CONDITION)
        pn = g.product(key('pcr_n'), 'Nucleotide contribution', K.MOLECULAR)
        g.react(key('pcr_components'), 'Represent PCR contributions with stock packaging unassigned',
                S.GENERIC, ((mix, R.TEMPLATE),), (f, r, e, b, pn), changes_molecule=False)
        geometry = StrandPCRGeometry(
            x.state, (PCRStrandContact('cdna', f.id, first_reference.primer,
                                      first_reference.anneal_nt),),
            'The standard RP1 reference matches the retained reverse-RA5 adapter. '
            'The RPI contact is on the daughter. The represented duplex uses the vendor '
            'reference index family and leaves the study-selected member unassigned.',
        )
        y = g.product(key('pcr_product'), 'Source 15-cycle indexed amplification mixture',
                      K.MOLECULAR, state=library_class(first_reference, second_reference),
                      inferred=True, source=FINISH_SOURCE)
        g.react(key('pcr'), 'Amplify the Method 1 preparation for 15 cycles', S.PCR,
                ((x, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL), (e, R.CATALYST),
                 (b, R.CONDITION), (pn, R.STRUCTURAL)), (y,), geometry=geometry, source=FINISH_SOURCE)
        g.annotate(DetailView(
            key('pcr'), 'Candidate RPI contact on the RP1 daughter',
            second_reference.statement, state=second_reference.rows(),
        ))
        x = y
        clean('pcr_clean', 'Source AMPure XP excess primer removal')
        selected=g.product(key('pool_aliquot'),'Sourcecontributionnormalizedforequimolarpool;volumeunassigned',K.MOLECULAR,state=x.state);remaining=g.product(key('pool_remainder'),'UntransferredpurifiedPCRstockifany;volume/lateruseunassigned',K.MOLECULAR,state=x.state);g.react(key('pool_allocate'),'Sourceequimolarpoolstockallocation',S.SPLIT,((x,R.TEMPLATE),),(selected,remaining));g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'Normalizationvolumeanduntransferredstockfateunassembled'));arms[arm]=selected
    pool = g.product('equimolar_pool', 'Equimolar high- and low-dNTP library pool',
                     K.MOLECULAR, state=arms['low'].state)
    g.react('pool', 'Combine separately prepared libraries',
            S.POOL, tuple((contribution, R.TEMPLATE) for contribution in arms.values()), (pool,))
    selected = g.product('load_selected', 'Selected pool aliquot for acquisition',
                         K.MOLECULAR, state=pool.state)
    remainder = g.product('load_remainder', 'Untransferred prepared pool',
                          K.MOLECULAR, state=pool.state)
    g.react('load_allocate', 'Select a loading aliquot from the equimolar pool',
            S.SPLIT, ((pool, R.TEMPLATE),), (selected, remainder), changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, 'Amount and later fate are unassigned.'))
    run_source = 'Author-deposited GSE73065 records GSM1881613 (SRX1247365) and GSM1881614 (SRX1247366)'
    instrument = g.input('nextseq500', 'Illumina NextSeq 500', K.CONDITION, source=run_source)
    lib = g.product('library', 'Method 1 library submitted for sequencing', K.LIBRARY,
                    state=selected.state)
    g.react('identity', 'Submit the Method 1 pool on NextSeq 500',
            S.GENERIC, ((selected, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id,), run_source)
    library = Construct(lib.state.strands['library'].segs, name='Inferred Method 1 TruSeq-indexed library')
    g.sequence(lib, SequencingPlan(
        library=library, primers=(READ_PRIMER,), acquired_roles=('Read 1',),
        read_uses={'Read 1': 'include'},
        limitation='The source-matched high- and low-dNTP deposits are single-end and average '
                   '75 bases per spot. The archive average and downstream clipping do not establish '
                   'instrument cycles, index acquisition or native primer occupancy. The displayed '
                   'primer placement and six-base index window apply to the compatible vendor reference.',
    ))
    g.add_source_item(SourceItem('selected', SOURCE,
                                 'Known single-strand ligation ends and a scoped sealed junction; '
                                 'native RT products remain variable.'))
    return _publication_scope(g)

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('WholeRTpattern',RT_BODY+'N'*6,'CCTTGGCACCCGAGAATTCCANNNNNN')
    c('WholemodifiedDNAadapter','/5P/'+ADAPTER+'/3C3/','/5P/GATCGTCGGACTGTAGAACTCTGAAC/3C3/')
    c('Knownligationendroles',[(e.owner,e.polarity)for e in known_ends().ligation_ends],[('adapter','5-prime'),('substrate','3-prime')])
    c('NoMethod1fragmentation',any(x.kind==S.FRAGMENTATION for x in g.steps.values()),False)
    c('BothRNaseworkupsbeforeligation',g.steps['low_ligate'].inputs[0].material,'low_precipitate_kept')
    c('RTdNTPsmolecularsubstrates',[(i.material,i.role)for i in g.steps['low_rt'].inputs if i.material=='low_dntps'],[('low_dntps',R.STRUCTURAL)])
    c('Poolconsumesnormalizedaliquots',[i.material for i in g.steps['pool'].inputs],['high_pool_aliquot','low_pool_aliquot'])
    c('UntransferredPCRstockpreserved',g.terminals['low_pool_remainder'].disposition,Disposition.UNRESOLVED)
    c('Physicalpoolcontainsbothlibraries',len(g.steps['pool'].inputs),2)
    src=Source(sources_root()/'2ome-seq__10.1093+nar+gkw810'/'nar_gkw810_PMC5388417.xml.txt','https://pmc-oa-opendata.s3.amazonaws.com/PMC5388417.1/PMC5388417.1.xml;Methods70')
    if have(c,src):
        t=src.path.read_text();c('WholeRTorderingagainstoriginal',RT_BODY+'N'*6 in t,True);c('Wholeadapteragainstoriginal',ADAPTER in t,True)
    c('Untransferred RNA stock has no invented storage disposition',g.terminals['rna_remainder'].disposition,Disposition.UNRESOLVED);c('Loading consumes selected pool contribution',g.steps['identity'].inputs[0].material,'load_selected');c('PCR nucleotide class derives from same aggregate supplies',g.producer_of('high_pcr_n').id,'high_pcr_components');c('Selected source-qualified publication gate',g.publishable,True)
    plan = g.sequencing['library']
    for arm in ('high', 'low'):
        indexed = g.materials[arm + '_pcr_product'].state.strands['library']
        c(arm + ' finished library carries both inferred TruSeq ends',
          (indexed.segs[0].top, indexed.segs[-1].top), (P5, revcomp(P7)))
    c('Candidate Read 1 enters the variable insert at the ligated RT-stop end',
      sp.locate(plan.library, READ_PRIMER).reads_from, 'RT-stop-to-priming insert')
    c('Only biological Read 1 is assigned from the matched deposit', plan.acquired_roles, ('Read 1',))
    c.report()


PAGE_FILE='2ome-seq.html'
# Source-defined high/low experiment has two distinct preparations. These literal
# suffixes expand that source pair, never discover/auto-account graph nodes.
REVIEWED_ARM_TARGETS=('spike','spike_mix','rt_primer','amv','dntps','rt_buffer','rt','rt_heat','rt_stop','rnases','digest_rna','ampure_condition','ampure','gel_condition','gel','diffusion','diffuse','precipitate_condition','precipitate','adapter','circligase','ligate','pcr_mix','pcr_components','pcr','pcr_clean_condition','pcr_clean','pool_allocate')
def _publication_scope(g):
    g.cover_source_item(SourceCoverage('selected','modelled','library'))
    g.declare_reviewed_scope(('rna_stock','allocate','pool','load_allocate','identity','library'),SOURCE)
    for arm in ('high','low'):
        g.declare_reviewed_scope(tuple(arm+'_'+target for target in REVIEWED_ARM_TARGETS),SOURCE)
    return g.require_publishable()

def library_walkthrough(graph, arm):
    states = graph.materials
    start = Scene()
    start.strand('RNA', [role('RNA with source optional spike-ins')],
                 label='Separate '+arm+'-dNTP RNA preparation')
    workflow = Workflow(MolecularState(states[arm+'_rna'].label, tuple(start.rows())),
                        track_graph=False)
    for action, suffix, note in (
        ('Copy RNA and recover the cDNA stop population', '_precipitate_kept',
         'Random-primed RT records stops. The PAGE-selected cDNA continues after RNA removal.'),
        ('Ligate the adapter to the cDNA stop end', '_adapted',
         'The cDNA 3′ hydroxyl meets the adapter 5′ phosphate. The distal end is blocked.'),
        ('Amplify and recover the indexed library', '_pcr_clean_kept',
         'This library is prepared independently before its contribution joins the sequencing pool.'),
    ):
        workflow.react(action, states[arm+suffix].state.rows(), note=note)
    return workflow


def render_page():
    from page import head
    from chemdraw import panel
    from protocol_views import assemble_page, SequencingReadout, SourceRead, WorkflowSection

    g = protocol_graph()
    return assemble_page(g, (
        head('2OMe-seq'),
        '<main class="wrap" data-protocol-complete="true"><h1>2OMe-seq</h1>'
        '<p>Compare reverse-transcription stops at high and low nucleotide concentrations '
        'to map candidate RNA 2′-O-methylation sites.</p>'
        '<p><a href="https://doi.org/10.1093/nar/gkw810">Incarnato et al.</a></p>',
        '<h2>Retained molecular route</h2>',
        '<p>The open route follows the low-dNTP library. The matched high-dNTP library supplies '
        'the comparison and enters the same sequencing pool after independent preparation.</p>',
        workflow_panel(library_walkthrough(g, 'low')),
        '<details><summary>Independent high-dNTP comparison</summary>',
        workflow_panel(library_walkthrough(g, 'high')), '</details>',
        SequencingReadout(
            'library', caption='Inferred Method 1 library with compatible TruSeq Small RNA finishing arms.',
            note='The candidate RA5 contact faces the RT-stop end. The analysis clips the opposing '
                 'adapter motif, trims five 5′ bases and excludes reads shorter than 25 nucleotides.',
            reads=(SourceRead('Read 1', 'unassigned', 'RNA-derived insert at the RT-stop end',
                              'include'),),
        ),
        '<p>The source places the read start one nucleotide downstream of the RT stop '
        'and accounts for the trim when calculating stop coordinates.</p>',
        '<details><summary>Source oligos and conditional TruSeq contacts</summary>',
        panel(inventory('rt').rows(), caption='Whole source RT primer and random priming hexamer.'),
        panel(inventory('adapter').rows(), caption='Source 5′-phosphorylated, 3′-blocked DNA adapter.'),
        '<p>The contact reference uses the published '
        '<a href="https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm">'
        'Illumina RP1 and RPI orders</a>. Fragmented Method 2 uses separate selection, '
        'adapter-clipping and amplification settings.</p>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Full preparations, pooling, loading and material outcomes</summary>',
        WorkflowSection('High- and low-dNTP preparations'),
        '</details><p class="research-notes"><a href="01_chem.html">Research notes</a></p></main>',
    ))

if __name__=='__main__':selftest()
