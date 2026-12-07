"""Published 2OMe-seq Method1 high/low-dNTP pair; private partial chemistry."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, feature, revcomp, MolecularState, Workflow, workflow_panel
from protocol_model import role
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


def library_class():
    sc=Scene();sc.strand('library',[role('unassembled PCR end',inferred=True),
        Segment('RA3-derived handle',RT_BODY,'r2',inferred=True),Segment('random priming6','N'*6,placeholder=True,inferred=True),
        role('copied RNA-derived interval',inferred=True),Segment('reverse-RA5-derived handle',ADAPTER,'r1',inferred=True),
        role('opposite PCR contribution',inferred=True)],label='INFERRED — adapter-derived library core; PCR endpoints unassembled')
    return sc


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


def walkthrough(arm):
    if arm not in ('high','low'):raise ValueError('Choose the source high/low branch')
    initial=Scene();initial.strand('rna',[role('total RNA plus optional synthetic spike-ins')],label='Source2µg allocation; '+arm+'dNTP')
    w=Workflow(MolecularState('0 · Separate '+arm+'-dNTP RNA preparation',tuple(initial.rows())),track_graph=False)
    def add(action,sc,name,note):w.react(action,sc.rows(),name=name,note=note)
    add('1 · Supply the RA3-handle random-hexamer RT primer',inventory('rt'),
        'Whole source primer; no fragmentation in Method1',
        'Allocate2µg total RNA to this library; where used add100ng of the source in-vitro RNA spike pool. High and low are separate physical preparations, not sequential treatments of the same cDNA. The primer is the reverse complement of TruSeq small-RNA RA3 followed by a primingN6; N6 is not an identifier/UMI. Specific priming sites and spike-mixture composition remain unassigned in this model.')
    add('2 · AMV RT at '+('1mM' if arm=='high' else '0.004mM')+' dNTP',cdna_class(template_retained=True),
        'INFERRED — primer-derived cDNA end class; exact stops unassigned',
        '20µl reaction,0.5U/µl AMV,42°C30min. Concentrations are source-stated; per-base-versus-total convention remains unassigned. '+
        ('This is the high-dNTP processivity comparison, not a guarantee of complete readthrough at every modified or structured site.' if arm=='high' else
         'The source reports enhanced stalling one nucleotide downstream of a2′-O-methylated RNA site at limiting dNTP. A population-level enrichment is not a deterministic conversion of every site into a stop.')+
        ' The diagram leaves RNA-derived sequence and stop location unassigned; no sequence-specific pause is invented.')
    add('3 · Heat-stop RT, then digest the RNA template',cdna_class(debris=True),
        'INFERRED — cDNA plus digestion products, before cleanup',
        '95°C10min inactivates AMV. Add1µl RNaseH and1µl RNase Cocktail Enzyme Mix,37°C30min. These are template-degrading enzymes after RT, distinct from an RNaseH-based methylation-protection assay. RNA cleavage products and free primer are still present until physical recovery; the cDNA3′OH stop end is retained.')
    add('4 · Recover, size-select and elute cDNA',cdna_class(),
        'INFERRED — retained70–300nt cDNA class',
        'AMPureXP recovery removes excess primer without an assumption of perfect selectivity.10%TBE-urea PAGE70–300nt slice; passive diffusion in10mM Tris/1mM EDTA at37°C16h with moderate shaking, then ethanol precipitation. Gel residue/unrecovered DNA remain separate physical fractions; they are not assigned new sequencing ends.')
    add('5 · Add the5′phosphorylated,3′blocked adapter',known_ends(),
        'Known source single-strand donor/acceptor end classes',
        'The DNA adapter is the reverse complement of source small-RNA RA5, with5′phosphate and3′C3 spacer. cDNA3′OH accepts adapter5′P. These modifications distinguish the ligating end from the blocked adapter end; no RNA-ligase/adenylated-adapter recipe from fragmented Method2 is substituted.')
    add('6 · CircLigaseII seals the intermolecular adapter junction',cdna_class(adapted=True),
        'INFERRED — conditional adapter-ligated cDNA core',
        '200U CircLigaseII,65°C6h. Despite the enzyme name, this source step joins two different molecules; it is not cDNA circularization. The expected cDNA–adapter sequence reference retains the original adapter3′C3 block. The marked junction derives from the source donor and the inferred cDNA 3′ end class. Native sequences, ligation occupancy and additional reagent/cofactor doses remain open.')
    add('7 · PCR with source TruSeq primers and remove excess primers',library_class(),
        'INFERRED — adapter-derived core; whole PCR/index polymers unassembled',
        '15cycles using source-described standard Illumina TruSeq primers, thenAMPureXP. Exact loaded primer/index members and their occupied geometry remain unassembled, so the diagram marks both outer PCR contributions as roles. Adapter compatibility alone does not supply complete source PCR polymers. Copying DNA does not propagate the adapterC3 chemical block to a newly synthesized strand.')
    add('8 · Pool normalized contributions and sequence',library_class(),
        'INFERRED — same library core; physical pooling precedes computational comparison',
        'Equimolar high/low library contributions are pooled, leaving untransferred library stocks separate, then select a loading contribution forNextSeq500. Actual read/index mask remains unassigned. The source states reads start one nucleotide downstream of the RT stop; this read-coordinate statement is kept distinct from the source low-dNTP stop relative to methylation. Enrichment/scoring/mapping compare populations computationally and do not remove molecules. Fragmented Method2 and its18PCRcycles remain a separate route.')
    return w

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
        g.annotate(DetailView(x.id, f'INFERRED — {arm}-dNTP RPI conditional daughter',
                              second_reference.statement, state=second_reference.rows()))
        reference_daughter = Scene()
        reference_daughter.strand(
            'RPI daughter', second_reference.product('Representative indexed daughter'),
            label='New indexed strand in the TruSeq reference',
        )
        g.annotate(DetailView(
            x.id, f'INFERRED — {arm}-dNTP indexed strand in the TruSeq reference',
            'This is the conditional RPI daughter computed on the RP1 copy. '
            'The selected index member and full occupied production duplex remain unresolved.',
            state=reference_daughter,
        ))
        mix = g.input(key('pcr_mix'), 'Aggregate source PCR supplies with standard TruSeq primers',
                      K.MOLECULAR)
        f = g.product(key('pcr_f'), 'Forward contribution with the standard RP1 footprint',
                      K.OLIGO, state=first_reference.primer, inferred=True)
        r = g.product(key('pcr_r'), 'Reverse primer contribution with unassigned index member',
                      K.OLIGO)
        e = g.product(key('pcr_e'), 'Catalyst contribution', K.CATALYST)
        b = g.product(key('pcr_b'), 'Buffer contribution', K.CONDITION)
        pn = g.product(key('pcr_n'), 'Nucleotide contribution', K.MOLECULAR)
        g.react(key('pcr_components'), 'Represent PCR contributions with stock packaging unassigned',
                S.GENERIC, ((mix, R.TEMPLATE),), (f, r, e, b, pn), changes_molecule=False)
        geometry = StrandPCRGeometry(
            x.state, (PCRStrandContact('cdna', f.id, first_reference.primer,
                                      first_reference.anneal_nt),),
            'The standard RP1 reference matches the retained reverse-RA5 adapter. '
            'The RPI contact is on a conditional daughter. The selected index and '
            'complete occupied products remain unresolved.',
        )
        y = g.product(key('pcr_product'), 'Source 15-cycle indexed amplification mixture', K.MOLECULAR)
        g.react(key('pcr'), 'Amplify the Method 1 preparation for 15 cycles', S.PCR,
                ((x, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL), (e, R.CATALYST),
                 (b, R.CONDITION), (pn, R.STRUCTURAL)), (y,), geometry=geometry)
        x = y
        clean('pcr_clean', 'Source AMPure XP excess primer removal')
        selected=g.product(key('pool_aliquot'),'Sourcecontributionnormalizedforequimolarpool;volumeunassigned',K.MOLECULAR);remaining=g.product(key('pool_remainder'),'UntransferredpurifiedPCRstockifany;volume/lateruseunassigned',K.MOLECULAR);g.react(key('pool_allocate'),'Sourceequimolarpoolstockallocation',S.SPLIT,((x,R.TEMPLATE),),(selected,remaining));g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'Normalizationvolumeanduntransferredstockfateunassembled'));arms[arm]=selected
    pool = g.product('equimolar_pool', 'Equimolar high- and low-dNTP library pool', K.MOLECULAR)
    g.react('pool', 'Combine separately prepared libraries',
            S.POOL, tuple((contribution, R.TEMPLATE) for contribution in arms.values()), (pool,))
    selected = g.product('load_selected', 'Selected pool aliquot for acquisition', K.MOLECULAR)
    remainder = g.product('load_remainder', 'Untransferred prepared pool', K.MOLECULAR)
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
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Trim five 5′ bases, clip the 3′ adapter, and exclude reads shorter than 25 nt.'},
        limitation='The source-matched high- and low-dNTP deposits are single-end and average '
                   '75 bases per spot. The archive average and downstream clipping do not establish '
                   'instrument cycles, index acquisition or native primer occupancy.',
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
    c('Untransferred RNA stock has no invented storage disposition',g.terminals['rna_remainder'].disposition,Disposition.UNRESOLVED);c('Loading consumes selected pool contribution',g.steps['identity'].inputs[0].material,'load_selected');c('PCR nucleotide class derives from same aggregate supplies',g.producer_of('high_pcr_n').id,'high_pcr_components');c('Selected source-qualified publication gate',g.publishable,True);c.report()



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

def render_page():
    from page import head,caveat,table
    from chemdraw import panel
    from protocol_views import assemble_page,WorkflowSection,PlanLimitationSection
    g=protocol_graph()
    return assemble_page(g,[head('2OMe-seq'),'<main class="wrap" data-protocol-complete="true"><h1>2OMe-seq</h1><p>Compare reverse-transcription stops at high and low nucleotide concentrations to map candidate RNA 2′-O-methylation sites.</p><p><a href="https://doi.org/10.1093/nar/gkw810">Defining published article</a> · <a href="01_chem.html">Research note</a></p>',
      caveat('Selected published Method1, without fragmentation: two separate 2-µg RNA preparations, shown with the optional source spike-in mixture. Native RNA/cDNA populations, exact RT stops, complete ligation/PCR products, index assignments and sequencing-primer landing remain unassembled. Low-dNTP stopping is not a claim of perfect site specificity or quantitative conversion.'),
      '<h2>Preparation</h2>',table(('Stage','Source operation'),(('Reverse transcribe','High 1 mM or low 0.004 mM dNTP as stated; AMV at42°C for30min. The concentration convention is unassigned.'),('Recover cDNA','Heat stop, RNaseH/cocktail digestion, AMPure,70–300nt PAGE and passive diffusion/ethanol recovery.'),('Ligate','CircLigaseII joins the source 5′-phosphorylated,3′-C3-blocked DNA adapter to cDNA3′OH. The marked junction represents the selected sealed strand, with a symbolic cDNA interval.'),('Amplify and load','15PCRcycles, AMPure, normalized contributions pooled equimolarly; select a loading contribution for NextSeq500.'))),
      caveat('INFERRED — the intermediate cDNA/adapter core references below use source primer ends with unassigned RNA/stop intervals. They do not establish actual occupied products, full PCR/index polymers or deterministic methylation-specific stopping.'),
      '<h2>High-dNTP preparation</h2>',workflow_panel(walkthrough('high')),
      '<h2>Low-dNTP preparation</h2>',workflow_panel(walkthrough('low')),
      '<h2>Known molecular parts</h2>',panel(inventory('rt').rows(),caption='Whole source RT primer: constant handle and random priming hexamer, not a UMI'),panel(inventory('adapter').rows(),caption='Whole source DNA adapter;5′ phosphate and3′ C3 block'),
      '<p>The reference uses the published <a href="https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm">Illumina RP1 and RPI orders</a>. The study-selected index and occupied products remain open.</p>',
      AnnotationSlot.AFTER_WORKFLOW,
      '<h2>Read setup and limits</h2><p>The matched HeLa Method 1 NextSeq 500 libraries have single-end deposits averaging 75 bases per spot. The study processes Read 1 with RSF v1.1.0, clipping its Method 1 adapter motif and trimming five bases at the 5′ end before alignment. RSF accounts for 5′ trimming when calculating mapped stop positions. The study places the read start one nucleotide downstream of the RT stop. Physical primer contacts and the acquired index mask remain unresolved.</p><p>Fragmented Method 2 uses different selections, adapter clipping and 18 PCR cycles.</p>',
      '<details><summary>Complete preparation, stocks and unresolved chemistry</summary>',WorkflowSection('High/low physical preparations'),PlanLimitationSection('library'),'</details></main>'])

if __name__=='__main__':selftest()
