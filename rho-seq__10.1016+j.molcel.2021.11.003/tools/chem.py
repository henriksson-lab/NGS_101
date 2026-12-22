"""Rho-seq associated-manuscript chemical R+/R− pair; private partial graph."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow,complement_segments,feature,revcomp,workflow_from_protocol_graph,workflow_panel
from page import head, info
from seqprimers import read_spec, read_spec_table
from illumina import P7, TRUSEQ_P5_FULL, TRUSEQ_READ1,TRUSEQ_READ2
from protocol_views import render_annotations
from protocol_graph import AnnotationSlot, DetailView, SourceCoverage, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from seqprimers import TRUSEQ
from protocol_views import SequencingReadout, SourceRead, assemble_page
PAGE_FILE = 'rho-seq.html'
TITLE='Rho-seq: selected S.pombe R+/R− endogenous-RNA preparation'
SOURCE = ('Finet et al., published STAR Methods, Rho-seq library preparation. '
          'Associated PMC8792297 Methods and Key Resources; STAR Protocols 101369 '
          'supports the inferred RT primer footprint and Silane recovery boundaries.')
RNA_ADAPTER_BODY=revcomp(TRUSEQ_READ1)[:19]
DNA_ADAPTER_BODY=revcomp(TRUSEQ_READ2)[:22]
COMPANION_RT = 'ACACGACGCTCTTCCGA'
COMPANION_SOURCE = 'STAR Protocols Rho-seq, published Key Resources table (PMC9092995)'

SOURCE_ORDERINGS={arm+'_'+kind+'_adapter':{'source':'AssociatedMS keyresources '+('884'if kind=='rna'else'886'),'written':'5′-P-'+('AGATCGGAAGAGCGTCGTG'if kind=='rna'else'AGATCGGAAGAGCACACGTCTG')+'-ddC'}for arm in ('plus','minus')for kind in ('rna','dna')}
SOURCE_OLIGO_EXCEPTIONS={key:'AssociatedMS keyresource wholeordering ends in literal -ddC. Model retains the additional terminal modified C nucleotide; current source-text matching omits that terminal base. Exact whole body, phosphate and ddC are locally checked against selected original, not repaired or declared absent.'for key in SOURCE_ORDERINGS}

def adapter(name):
    if name not in {'rna','dna'}:raise ValueError('ExplicitRNA-targetorDNA-targetadapter')
    body=RNA_ADAPTER_BODY if name=='rna'else DNA_ADAPTER_BODY
    sc=Scene();sc.strand('adapter',[Segment('source_body',body),Segment('terminal_ddC','C',note='Source-ddCisadditionalterminalmodifiedcytidine')],mod5='P',mod3='ddC; no3OH')
    sc.ligation_end('adapter','source_body',through='terminal_ddC',kind='single-strand',
                    polarity='5-prime',owner='adapter',text='Source 5′-phosphorylated donor')
    return sc

def written_ordering(name):
    st=adapter(name).strands['adapter']
    terminal='ddC'if st.segs[-1].top=='C'and st.mod3.startswith('ddC')else'INVALID_TERMINAL'
    return '5′-'+st.mod5+'-'+''.join(x.top for x in st.segs[:-1])+'-'+terminal

def treated_ends():
    scene = Scene()
    scene.strand('RNA', [Segment('fragment', '[fragmented RNA]', placeholder=True)],
                 label='Representative dephosphorylated RNA fragment', mod5='OH', mod3='OH')
    return scene


def before_rna_recovery():
    scene = treated_ends()
    scene.strand('DNA cleavage products', [
        Segment('residual DNA material', '[DNA digestion products]', placeholder=True)
    ], label='Concurrent DNA digestion products before cleanup')
    return scene


def ligated_window(name, *, substrate=None):
    scene = Scene()
    if substrate is None:
        substrate = [Segment('source substrate', 'X' * 24, placeholder=True)]
    adapter_parts = list(adapter(name).strands['adapter'].segs)
    scene.strand('adapted', [*substrate, *adapter_parts], label='Representative ligated strand',
                 mod3='ddC; no 3′ OH')
    scene.junction('adapted', substrate[-1].name, adapter_parts[0].name, 'Source 3′ adapter bond')
    scene.strand('companions', [
        Segment('unresolved companions', '[other ligated and unligated material]', placeholder=True)
    ], label='Other reaction products')
    return scene



PREDECESSOR = ('Engreitz et al. 2013, Science 341:1237973, Supplementary Materials RNA sequencing '
               'and Table S5 (RiL-19, AR17, 3Tr3 and PCR enrichment primers)')
UNIVERSAL_SOURCE = ('Universal PCR primer printed in the companion STAR Protocols Key Resources '
                    '(PMC9092995) and in Engreitz et al. 2013 Table S5')


def indexed_primer(arm):
    """Barcoded PCR primer as printed in the companion Key Resources table."""
    return Construct([
        Segment('P7 arm', P7, inferred=True),
        Segment('Unassigned six-base sample index', 'NNNNNN', placeholder=True,
                feature=feature('rho_'+arm, 'sample_index', 'unknown')),
        Segment('Indexed primer binding arm', TRUSEQ_READ2, inferred=True),
    ], name='Barcoded PCR primer')


def universal_primer():
    return Construct([Segment('Universal PCR primer', TRUSEQ_P5_FULL, inferred=True)],
                     name='Universal PCR primer')

def companion_pcr(arm):
    priming_template = Construct([
        Segment('Transcript RNA', 'X' * 16, placeholder=True),
        Segment('RNA adapter', RNA_ADAPTER_BODY),
        Segment('Terminal ddC', 'C'),
    ])
    rt_primer = Construct([Segment('Companion RT primer', COMPANION_RT)])
    rt = PrimerExtension(priming_template, rt_primer, len(COMPANION_RT) - 1,
                         'The paired 3′ tract leaves the first 5′ base of the RT primer free.',
                         template_mod3='ddC')
    first_strand = rt.product()
    template = Construct([
        *first_strand.segments,
        Segment('Transcript-derived cDNA window', 'X' * 16, placeholder=True),
        Segment('DNA adapter body', DNA_ADAPTER_BODY),
        Segment('Terminal ddC', 'C'),
    ], name='Companion Rho-seq first-strand reference')
    indexed = Construct([
        Segment('P7 arm', P7, inferred=True),
        Segment('Unassigned sample index', 'NNNNNN', placeholder=True,
                feature=feature('rho_'+arm, 'sample_index', 'unknown')),
        Segment('Indexed primer binding arm', TRUSEQ_READ2, inferred=True),
    ], name='STAR Protocols indexed primer reference')
    return PrimerExtension(template, indexed, len(DNA_ADAPTER_BODY),
                           'The indexed primer pairs to the ligated DNA adapter body.',
                           template_mod3='ddC')


def companion_universal_contact(indexed_extension):
    primer = Construct([Segment('Companion universal PCR primer', TRUSEQ_P5_FULL)])
    site = len(COMPANION_RT) + 3
    return PrimerExtension(
        indexed_extension.product(), primer, site,
        'The universal primer pairs to the copied RT primer and three adjacent bases '
        'originally copied from the RNA adapter.',
    )


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance');stock=g.input('rna','Selected wild-type S. pombe total RNA before separation into R+ and R− preparations',K.MOLECULAR,primary=True)
    pair={a:g.product(a+'_input','Source30ugtotalRNAfor'+a+'chemicalcondition',K.MOLECULAR)for a in ('plus','minus')};rem=g.product('rna_remainder','UntransferredstartingRNAstockifany;amountunassigned',K.MOLECULAR);g.react('allocate_pair','Split the RNA into R+ and R− preparations',S.SPLIT,((stock,R.TEMPLATE),),(*pair.values(),rem));g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Actualstockallocationbeyondselectedconditionpairunassembled'))
    for arm,x in pair.items():
        def key(k):return arm+'_'+k
        def op(k,label,kind,stocklabel,product,cat=False,extra=(),reason=None,structural=False,state=None):
            nonlocal x
            c=g.input(key(k+'_stock'),stocklabel,K.CATALYST if cat else K.MOLECULAR if structural else K.CONDITION);y=g.product(key(k+'_product'),product,K.MOLECULAR,state=state);kw={}
            if kind==S.MAGIC:kw['reason']=reason or'Sourceoperationpositive;fullstock/productgeometryunassembled.'
            if kind==S.GENERIC:kw['changes_molecule']=False
            if structural:
                conditions=g.input(key(k+'_conditions'),'Source37C90min dark; acidic formate mixture retained from preceding step',K.CONDITION)
                extra=(*extra,(conditions,R.CONDITION))
            g.react(key(k),label,kind,((x,R.TEMPLATE),(c,R.CATALYST if cat else R.STRUCTURAL if structural else R.CONDITION),*extra),(y,),**kw);x=y
        def clean(k,label,state=None):
            nonlocal x
            c=g.input(key(k+'_buffer'),label,K.CONDITION);y=g.product(key(k+'_kept'),'Sourcephysicallyretainedpreparation;yield/carryoverunassigned',K.MOLECULAR,state=state);w=g.product(key(k+'_waste'),'Actualsourcephysicalwash/organic/cleanupfraction',K.WASTE);g.react(key(k),label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Actualphysicalfractionnotperfectmolecularselection');x=y
        def aliquot(k,label):
            nonlocal x
            take=g.product(key(k+'_selected'),label,K.MOLECULAR);left=g.product(key(k+'_remaining'),'Untransferredstockifany;amount/fateunassigned',K.MOLECULAR);g.react(key(k),'Take the stated amount for the next step',S.SPLIT,((x,R.TEMPLATE),),(take,left));g.mark_terminal(Terminal(left.id,Disposition.UNRESOLVED,'Sourceallocationdoesnotestablishwholestockconsumptionorlaterfate'));x=take
        op('reduce',('Reduce dihydrouridine with sodium borohydride'if arm=='plus'else'Mock-treat the RNA without borohydride'),S.CHEMICAL_CONVERSION,'Source400ul40mMTris7.4, 25 °C 60 min dark 750 rpm/'+('4mgNaBH4freshin1mMKOH'if arm=='plus'else'KOHalonewithoutNaBH4'),'Source'+arm+'chemicallyprocessedRNA;modificationselectivitynotperfect')
        op('quench','Quench the reduction with acetic acid',S.QUENCHING,'Source glacial acetic acid, final approximately 0.3 M','Sourceacid-quenchedRNA/reagentmixture');clean('precip1','Recover the RNA by ethanol precipitation')
        op('resuspend','Resuspend the RNA in formate buffer',S.THERMAL_TREATMENT,'Source 5 ul water + 85 ul 100 mM formate pH 4, 65 °C 7 min','SourceresuspendedRNA')
        op('rhodamine','Label reduced residues with rhodamine 110 in both preparations',S.CHEMICAL_CONVERSION,'Source rhodamine 110 chloride, 10x stock in methanol; 2.2 mM final','SourceRNAwithdifferentialRhoadductsandunmodifiedclasses;notD-specificwithoutgenotypecontrols',structural=True)
        op('neutralize','Neutralize the labelling reaction with Tris',S.QUENCHING,'Source 0.8 M Tris pH 8.5 to pH 7.5','SourceneutralizedRhoRNAmixture');clean('phenol','Phenol-extract the RNA and keep the aqueous phase');clean('precip2','Recover the labelled RNA by ethanol precipitation')
        aliquot('for_ribodepletion','Source2–5ugchemicallyprocessedRNAforlibraryribodepletion')
        op('ribodeplete','Deplete rRNA with the manufacturer-modified Thermo kit',S.MAGIC,'Thermo A15020/K155005 with the S. pombe protocol modified by the manufacturer; modified protocol not public','SourceRNAafterribodepletion;exactphysicalsubsteps/wholeprobepoolunassembled')
        qc=g.product(key('rna_qc'),'SourceQubitRNAHS/BioAnalyzeranalyticalallocations;volumesunassigned',K.QC);prod=g.product(key('postrnaqc'),'SourceproductionribodepletedRNAstock',K.MOLECULAR);g.react(key('rna_qc_split'),'Reserve RNA for analytical QC',S.SPLIT,((x,R.TEMPLATE),),(prod,qc));g.mark_terminal(Terminal(qc.id,Disposition.QC,'Analyticalmaterialnotreturned'));x=prod;aliquot('for_fragment','Source90–125ngribodepletedRNAforzincfragmentation')
        op('fragment', 'Fragment the selected RNA with zinc reagent', S.FRAGMENTATION,
           'Source zinc fragmentation conditions: 70 °C for 15 minutes', 'Fragmented RNA; ends and lengths unresolved')
        op('stop_fragmentation', 'Stop the fragmentation before the bead workup', S.QUENCHING,
           'Stop conditions following the cited Thermo AM8740 instructions', 'Stopped fragmented RNA mixture')
        clean('silane1', 'Recover fragmented RNA by the companion MyONE SILANE procedure')
        dn = g.input(key('dnase'), 'TURBO DNase, 2 U', K.CATALYST)
        ap = g.input(key('fastap'), 'FastAP, 3 U', K.CATALYST)
        b = g.input(key('end_buffer'), 'Source end processing: 37 °C, 30 min; Tris/Mg/Ca/K/Triton/DTT and RNase inhibitor', K.CONDITION)
        y = g.product(key('end_processed'), 'Dephosphorylated RNA and concurrent DNA digestion products',
                      K.MOLECULAR, state=before_rna_recovery(), inferred=True)
        g.react(key('end_process'), 'Dephosphorylate RNA while digesting DNA in the same reaction',
                S.DEPHOSPHORYLATION, ((x,R.TEMPLATE),(dn,R.CATALYST),(ap,R.CATALYST),(b,R.CONDITION)),
                (y,), source='Associated manuscript PMC8792297 JATS line 288')
        x = y
        clean('silane2', 'Recover the end-processed RNA before adapter addition', state=treated_ends())
        a=g.input(key('rna_adapter'),'Source20pmolRNA-targetadapter;targetlabeldoesnotassignallsugarchemistry',K.ADAPTER,state=adapter('rna'),chemical_state={'five_prime':'P','three_prime':'ddC','polymer':'RNA-targetadapter;exactbodiesaswrittenwithT,sugarpartitionunassigned'})
        b=g.input(key('rna_adapter_heat'),'Source70C2min',K.CONDITION);templ=g.product(key('rna_template'),'RNA component of the same heated mixture',K.MOLECULAR,state=x.state);aret=g.product(key('retained_rna_adapter'),'Co-retained20pmoladaptercomponent;notnewaddition',K.ADAPTER,state=adapter('rna'));g.react(key('rna_adapter_prepare'),'Add the RNA adapter and denature',S.THERMAL_TREATMENT,((x,R.TEMPLATE),(a,R.STRUCTURAL),(b,R.CONDITION)),(templ,aret))
        lig=g.input(key('rna_ligase'),'SourceT4RNAligase39U/RNaseinh12U/Ligase1buffer/9percentDMSO/1mMATP/20percentPEG8000; 25 °C 90 min',K.CATALYST);y=g.product(key('rna_adapted'),'Source3adapter-ligated/unligatedRNAclasses;wholejunctionunassembled',K.MOLECULAR,state=ligated_window('rna'),inferred=True);g.react(key('rna_ligate'),'Join the RNA adapter to the RNA 3′ end',S.LIGATION,((templ,R.TEMPLATE),(aret,R.STRUCTURAL),(lig,R.CATALYST)),(y,),geometry=AdapterLigationGeometry.known('single-strand',aret.state,templ.state,statement='Associated manuscript line 288 and Key Resources line 884 establish the selected RNA 3′ acceptor and the 5′-phosphorylated donor. Full RNA and donor sugar assignments remain open.'));x=y;clean('silane3','Recover the adapter-bearing RNA before priming',state=y.state)
        primer = Segment('Companion 2022 RT primer', COMPANION_RT, inferred=True)
        primer_state = Scene()
        primer_state.strand('RT primer', [primer], label='INFERRED — companion RT primer')
        p = g.input(key('rt_primer'), 'RT primer; candidate order from the author follow-up',
                    K.OLIGO, state=primer_state)
        b = g.input(key('rt_heat'), 'Source primer addition and heat', K.CONDITION)
        reference = PrimerExtension(
            Construct(list(x.state.strands['adapted'].segs), name='RNA adapter-bearing substrate'),
            Construct([primer]), len(COMPANION_RT) - 1, 'The published follow-up primer supports this '
            'local contact on the retained RNA adapter. Actual occupancy remains open.',
            template_mod3='ddC')
        templ = g.product(key('rt_template'), 'RNA component after adding the RT primer',
                          K.MOLECULAR, state=x.state)
        pret = g.product(key('retained_rt_primer'), 'Same-tube retained RT primer',
                         K.OLIGO, state=primer_state)
        g.react(key('rt_prepare'), 'Add the DNA primer and prepare the adapted RNA for RT',
                S.THERMAL_TREATMENT, ((x,R.TEMPLATE),(p,R.STRUCTURAL),(b,R.CONDITION)), (templ,pret))
        g.annotate(DetailView(key('rt_prepare'), 'INFERRED — companion RT primer contact',
                              reference.statement, state=reference.rows()))
        rt=g.input(key('ssiii'),'SuperScript III for the library RT',K.CATALYST)
        nts=g.input(key('rt_dntps'),'Source RT dNTPs; per-base versus total concentration unassigned',K.MOLECULAR)
        first_copy = Scene()
        copied = reference.product().segments
        first_copy.strand('cDNA', copied,
                          label='INFERRED — first-strand cDNA from the companion primer contact',
                          mod3='OH')
        first_copy.ligation_end('cDNA', copied[-1].name, kind='single-strand',
                                polarity='3-prime', owner='substrate')
        rt_product = ligated_window('rna')
        rt_product.strand('cDNA', list(first_copy.strands['cDNA'].segs),
                          label='cDNA copy shown separately', mod3='OH')
        cdna=g.product(key('cdna'),'Source RNA and cDNA after reverse transcription',K.MOLECULAR,state=rt_product)
        excess=g.product(key('excess_rt_primer'),'Unincorporated DNA primer from the RT mixture',K.OLIGO)
        g.react(key('rt'),'Reverse-transcribe the adapter-ligated RNA',S.REVERSE_TRANSCRIPTION,
                ((templ,R.TEMPLATE),(pret,R.STRUCTURAL),(nts,R.STRUCTURAL),(rt,R.CATALYST)),
                (cdna,excess))
        exosap=g.input(key('exosap_stock'),'ExoSAP-IT; inactivate after primer digestion',K.CATALYST)
        x=g.product(key('exosap_product'),'cDNA, RNA and primer digestion products in the same mixture',
                    K.MOLECULAR,state=rt_product)
        g.react(key('exosap'),'Digest excess RT primer with ExoSAP-IT',S.DIGESTION,
                ((cdna,R.TEMPLATE),(excess,R.TEMPLATE),(exosap,R.CATALYST)),(x,))
        op('stop_exosap', 'Heat-inactivate ExoSAP-IT after primer digestion',
           S.THERMAL_TREATMENT, 'Source 80 °C for 1 minute',
           'Primer-digested mixture after the thermal stop', state=x.state)
        hydrolysis_products = Scene()
        hydrolysis_products.strand('RNA hydrolysate', [
            Segment('RNA fragments and soluble reaction products', '[reaction products]',
                    placeholder=True)])
        hydrolyzed = MolecularState(
            'First-strand cDNA and products of RNA hydrolysis',
            tuple(first_copy.rows()) + tuple(hydrolysis_products.rows()))
        op('hydrolyze_rna', 'Hydrolyze RNA with NaOH', S.CHEMICAL_CONVERSION,
           'Source 100 mM NaOH at 70 °C for 10 minutes',
           'First-strand DNA and RNA hydrolysis products', state=hydrolyzed)
        op('neutralize2', 'Neutralize the hydrolysis mixture with acetic acid',
           S.QUENCHING, 'Source acetic acid', 'Neutralized cDNA mixture',
           state=x.state)
        clean('silane6', 'Recover cDNA with MyOne SILANE beads in RLT after neutralization',
              state=first_copy)
        g.declare_reviewed_scope(
            (key('stop_exosap'), key('stop_exosap_stock'), key('silane6'), key('silane6_buffer')),
            'Associated PMC8792297 JATS Methods line 288, RT primer digestion, RNA hydrolysis and cleanup')

        a=g.input(key('dna_adapter'),'Source40pmolDNAadapter',K.ADAPTER,state=adapter('dna'),chemical_state={'polymer':'DNA','five_prime':'P','three_prime':'ddC'});b=g.input(key('dna_heat'),'Source75C2min',K.CONDITION);templ=g.product(key('dna_template'),'cDNAcomponentofheatedmixture',K.MOLECULAR,state=x.state);aret=g.product(key('retained_dna_adapter'),'Co-retained40pmolDNAadaptercomponent;notnewaddition',K.ADAPTER,state=adapter('dna'));g.react(key('dna_prepare'),'Add the DNA adapter and denature',S.THERMAL_TREATMENT,((x,R.TEMPLATE),(a,R.STRUCTURAL),(b,R.CONDITION)),(templ,aret))
        lig=g.input(key('dna_ligase'),'SourceT4RNAligase48U/Ligase1buffer/4percentDMSO/1mMATP/23.75percentPEG8000; 25 °C overnight',K.CATALYST);y=g.product(key('dna_adapted'),'Source3adapter-ligatedandunligatedcDNAclasses;wholejunctionunassembled',K.MOLECULAR,state=ligated_window('dna', substrate=templ.state.strands['cDNA'].segs),inferred=True);g.react(key('dna_ligate'),'Join the DNA adapter to the cDNA 3′ end',S.LIGATION,((templ,R.TEMPLATE),(aret,R.STRUCTURAL),(lig,R.CATALYST)),(y,),geometry=AdapterLigationGeometry.known('single-strand', aret.state, templ.state, statement='Published library Methods give the cDNA 3′ ligation and 5′-phosphorylated, ddC-blocked donor. The selected companion primer region continues into the joined product.'));x=y;clean('silane7', 'Recover adapter-ligated cDNA by the companion SILANE procedure', state=y.state)
        mix=g.input(key('pcr_mix'),'Source50ulPCRmixwith25ulNEBNextHiFi2xM0541/1uMbarcodedanduniversalprimers',K.MOLECULAR)
        e=g.product(key('pcr_e'),'CatalystcomponentofsamePCRbulkaddition',K.CATALYST)
        indexed_ref = indexed_primer(arm)
        universal_ref = universal_primer()
        f=g.product(key('pcr_f'),'Barcoded PCR primer; companion order, study index unassigned',K.OLIGO,state=indexed_ref,inferred=True)
        r=g.product(key('pcr_r'),'Universal PCR primer; companion and Engreitz 2013 order',K.OLIGO,state=universal_ref,inferred=True)
        b=g.product(key('pcr_b'),'Buffercomponentofsamebulkaddition',K.CONDITION)
        nt=g.product(key('pcr_nt'),'Molecular dNTP substrate component of same PCR bulk addition; concentration convention unassigned',K.MOLECULAR)
        g.react(key('pcr_components'),'Assemble the PCR mix with both primers',S.GENERIC,((mix,R.TEMPLATE),),(e,f,r,b,nt),changes_molecule=False)
        template = x.state
        adapted = template.strands['adapted']
        first = PrimerExtension(Construct(adapted.segs), indexed_ref, len(DNA_ADAPTER_BODY),
                                'The barcoded primer pairs to the ligated DNA adapter body.',
                                template_mod3=adapted.mod3)
        second = PrimerExtension(first.product('Barcoded-primer daughter'), universal_ref,
                                 len(COMPANION_RT) + 3,
                                 'The universal primer pairs to the copied RT primer and three '
                                 'adjacent bases originally copied from the RNA adapter.')
        geometry = StrandPCRGeometry(template, (
            PCRStrandContact('adapted', f.id, indexed_ref, len(DNA_ADAPTER_BODY)),),
            'The barcoded primer pairs to the retained DNA adapter. The universal primer pairs '
            'to the computed first daughter strand.')
        amplified = Scene.duplex(
            second.product('Rho-seq library strand').segments,
            label='INFERRED — library duplex from the printed RT and PCR primer orders')
        y = g.product(key('pcr_product'), 'Barcoded amplicons', K.MOLECULAR, state=amplified,
                      inferred=True)
        g.react(key('pcr'),'Amplify the adapted cDNA and add the barcoded P7 end',S.PCR,((x,R.TEMPLATE),(e,R.CATALYST),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(nt,R.STRUCTURAL),(b,R.CONDITION)),(y,),geometry=geometry,source=SOURCE + '; ' + PREDECESSOR)
        g.annotate(DetailView(key('pcr'), 'INFERRED — universal primer contact on the first daughter',
                              second.statement + ' ' + UNIVERSAL_SOURCE + '.', state=second))
        x = y
        clean('size1', 'Select the library with AMPure XP beads', state=amplified)
        clean('size2', 'Repeat the AMPure XP selection', state=x.state)
        qc = g.product(key('dna_qc'), 'Qubit and DNA microchip aliquots', K.QC, state=x.state)
        prod = g.product(key('production'), 'Production library after analytical allocation',
                         K.MOLECULAR, state=x.state)
        g.react(key('dna_qc_split'), 'Reserve analytical material from this library',
                S.SPLIT, ((x,R.TEMPLATE),), (prod,qc))
        g.mark_terminal(Terminal(qc.id, Disposition.QC, 'Analytical material is not returned.'))
        library = g.product(key('library'), 'Independent ' + arm + ' Rho-seq sequencing library',
                            K.LIBRARY, state=prod.state)
        run_source = 'Finet et al., published STAR Methods, Rho-seq library preparation'
        instrument = g.input(key('sequencer'), 'HiSeq 2500 or NovaSeq S1; assignment open',
                             K.CONDITION, source=run_source)
        g.react(key('identity'), 'Submit this library for paired-end Illumina sequencing',
                S.GENERIC, ((prod, R.TEMPLATE), (instrument, R.CONDITION)), (library,),
                changes_molecule=False, source=run_source)
        g.declare_reviewed_scope((instrument.id, key('identity'), library.id), run_source)
        g.sequence(library, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
            library=Construct(amplified.strands['top'].segs, name='Rho-seq library'),
            primers=(TRUSEQ['R1'], TRUSEQ['R2']),
            read_lengths={'Read 1': 50, 'Read 2': 50},
            read_uses={'Read 1': 'include', 'Read 2': 'include'},
            limitation='The published Methods report paired 50-base reads on HiSeq 2500 or NovaSeq S1. '
                       'The wild-type yeast R+ and R− examples SRR11139084 and SRR11139085 '
                       'are HiSeq 2500 paired runs with a mean of 100 bases per spot. '
                       'Index acquisition and occupied primers remain unassigned. '
                       'Companion RNA and ribosome profiling libraries are outside this graph.'))
    g.declare_reviewed_scope(
        ('allocate_pair',),
        'Associated Rho-seq PMC8792297 JATS, RNA rhodamine labeling, line 286. '
        'The matched S. pombe reduction and control allocations are modeled separately.',
    )
    for arm in pair:
        g.declare_reviewed_scope(
            tuple(f'{arm}_{step}' for step in (
                'for_ribodepletion', 'rna_qc_split', 'for_fragment', 'fragment_stock',
                'fragment', 'stop_fragmentation_stock', 'stop_fragmentation',
                'dnase', 'fastap', 'end_buffer', 'end_process', 'rna_adapter',
                'rna_adapter_heat', 'rna_adapter_prepare', 'rna_ligase', 'rna_ligate',
                'rt_primer', 'rt_heat', 'rt_prepare', 'ssiii', 'rt_dntps', 'rt',
                'exosap_stock', 'exosap', 'hydrolyze_rna_stock', 'hydrolyze_rna',
                'neutralize2_stock', 'neutralize2', 'dna_adapter', 'dna_heat',
                'dna_prepare', 'dna_ligase', 'dna_ligate', 'pcr_mix', 'pcr_components',
            )),
            'Associated Rho-seq PMC8792297 line 288 and Key Resources adapter rows 884–886. '
            'The scope covers the selected S. pombe library operations and printed adapter bases. '
            'Exact RiboDepletion revision, priming contacts and individual Silane groupings remain open.',
        )
    g.declare_reviewed_scope(('rna',), 'Published Finet et al. STAR Methods, endogenous yeast RNA input')
    for arm in pair:
        g.declare_reviewed_scope(tuple(f'{arm}_{step}' for step in (
            'reduce', 'reduce_stock', 'quench', 'quench_stock', 'precip1', 'precip1_buffer',
            'resuspend', 'resuspend_stock', 'rhodamine', 'rhodamine_stock', 'rhodamine_conditions',
            'neutralize', 'neutralize_stock', 'phenol', 'phenol_buffer', 'precip2', 'precip2_buffer',
            'ribodeplete', 'ribodeplete_stock',
        )), 'Published Finet et al. STAR Methods, RNA rhodamine labeling and downstream input')
        g.declare_reviewed_scope(tuple(f'{arm}_{step}' for step in (
            'silane1', 'silane1_buffer', 'silane2', 'silane2_buffer', 'silane3', 'silane3_buffer',
            'silane7', 'silane7_buffer', 'pcr', 'size1', 'size1_buffer', 'size2', 'size2_buffer',
            'dna_qc_split',
        )), 'Published Finet et al. STAR Methods and companion STAR Protocols steps 7–14, corresponding recoveries')
    g.add_source_item(SourceItem(
        'selected', SOURCE,
        'Published STAR Methods verify the local yeast library handoff and cite '
        'Engreitz et al. 2013, Shishkin et al. 2015 and a modified Thermo yeast ribodepletion '
        'protocol. The later author method places the spike-in before rhodamine labeling '
        'and documents the corresponding SILANE recoveries, RT primer and PCR primers.'))
    g.cover_source_item(SourceCoverage(
        'selected', 'modelled', 'plus_pcr',
        'Reviewed 2026-12-22: Engreitz et al. 2013 Supplementary Materials and Table S5 print '
        'RiL-19, AR17, 3Tr3 and both PCR enrichment primers; Shishkin et al. 2015 '
        'Supplementary Protocol prints the 3Tr3 adapter, SPRI workups and RNAtag PCR; the '
        'companion STAR Protocols Key Resources prints the Rho-seq RT, universal and barcoded '
        'primers. The Finet adapters equal RiL-19 and 3Tr3. The manufacturer-modified Thermo '
        'ribodepletion is not public and stays a labelled open step that does not change '
        'the drawn library sequence. Study index bases remain unassigned.'))
    return g

SUMMARY = ('Rho-seq reduces dihydrouridine with sodium borohydride and labels the product with '
           'rhodamine. The bulky adduct stops reverse transcription. Ligating an adapter to '
           'the cDNA 3′ end keeps that stop position, so the 5′ end of Read 2 reports it. '
           'The R− preparation receives rhodamine without borohydride.')
CAVEAT = ('INFERRED — the Finet Methods print the RNA and DNA adapters only. The RT primer and '
          'both PCR primers come from the companion STAR Protocols Key Resources, matching the '
          'Engreitz et al. 2013 Table S5 orders for the cited library method. The study sample '
          'index bases, the index read and the manufacturer-modified ribodepletion protocol are '
          'not published.')


def render_page():
    graph = protocol_graph().require_publishable()
    return assemble_page(graph, (
        head(TITLE),
        f'<main class="wrap" data-protocol-complete="true"><h1>Rho-seq</h1>',
        info(SUMMARY + ' <a href="#sequencing-readout">Sequencing readout</a>.'),
        '<h2>From adapter ligation on R+ RNA to the library</h2>',
        info(CAVEAT),
        AnnotationSlot.INTRO,
        workflow_panel(workflow_from_protocol_graph(
            graph, 'plus_library', stop_steps={'plus_rna_adapter_prepare'},
            omit_unchanged={'plus_size2', 'plus_identity'})),
        '<details><summary>Full R+ preparation from total RNA</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'plus_library')),
        '</details>',
        '<details><summary>Independent R− control preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'minus_library')),
        '</details>',
        '<details><summary>Universal PCR primer contact</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        SequencingReadout(
            'plus_library',
            caption='INFERRED — R+ library and paired read directions',
            reads=(
                SourceRead('Read 1', 50, 'Other end of the RNA-derived fragment; the pair '
                           'reconstructs the fragment span', 'include'),
                SourceRead('Read 2', 50, 'cDNA 3′ end next to the DNA adapter; the mapped '
                           '5′ end counts reverse-transcription stops', 'include'),
            ),
            note='Published paired 50-base schedule on HiSeq 2500 or NovaSeq S1. The barcoded '
                 'PCR primer carries a six-base sample index whose bases and read are not reported.'),
        '<details><summary>Run evidence</summary>',
        info(graph.sequencing['plus_library'].limitation),
        '</details>',
        '<p class="research-notes"><a href="01_chem.html">Research notes</a></p></main>',
    ), collapse_detail_views=True)

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('WholeRNAadapterordering',RNA_ADAPTER_BODY,'AGATCGGAAGAGCGTCGTG')
    c('WholeDNAadapterordering',DNA_ADAPTER_BODY,'AGATCGGAAGAGCACACGTCTG')
    c('WholeRNAmodelmodordering',written_ordering('rna'),SOURCE_ORDERINGS['plus_rna_adapter']['written'])
    c('WholeDNAmodelmodordering',written_ordering('dna'),SOURCE_ORDERINGS['plus_dna_adapter']['written'])
    c('ddCisadditionalnucleotide',len(''.join(s.top for s in adapter('dna').strands['adapter'].segs)),len(DNA_ADAPTER_BODY)+1)
    c('BotharmsreceiveRhodamine',all(a+'_rhodamine'in g.steps for a in ('plus','minus')),True)
    c('MockhasnoNaBH4',g.materials['minus_reduce_stock'].label.count('withoutNaBH4'),1)
    c('Labelstockallocationexplicit',g.terminals['plus_for_ribodepletion_remaining'].disposition,Disposition.UNRESOLVED)
    c('Fragmentstockallocationexplicit',g.terminals['plus_for_fragment_remaining'].disposition,Disposition.UNRESOLVED)
    c('RTconsumesretainedprimer',[(i.material,i.role)for i in g.steps['plus_rt'].inputs if i.material=='plus_retained_rt_primer'],[('plus_retained_rt_primer',R.STRUCTURAL)])
    c('RNAadapterconsumesretainednotnewstock',[(i.material,i.role)for i in g.steps['plus_rna_ligate'].inputs if i.role==R.STRUCTURAL],[('plus_retained_rna_adapter',R.STRUCTURAL)])
    c('DNAadapterconsumesretainednotnewstock',[(i.material,i.role)for i in g.steps['plus_dna_ligate'].inputs if i.role==R.STRUCTURAL],[('plus_retained_dna_adapter',R.STRUCTURAL)])
    c('RTnucleotidesarestructuralsubstrate',[(i.material,i.role)for i in g.steps['plus_rt'].inputs if i.material=='plus_rt_dntps'],[('plus_rt_dntps',R.STRUCTURAL)])
    c('Knownlocalendgeometry',g.steps['plus_dna_ligate'].geometry.availability,'known')
    src=Source(sources_root()/'rho-seq__10.1016+j.molcel.2021.11.003'/'j.molcel.2021.11.003_PMC8792297.xml.txt','https://pmc-oa-opendata.s3.amazonaws.com/PMC8792297.1/PMC8792297.1.xml;keyadapters884–886')
    if have(c,src):
        t=src.path.read_text();c('WholeRNAadaptermodorderingagainstoriginal',written_ordering('rna')in t,True);c('WholeDNAadaptermodorderingagainstoriginal',written_ordering('dna')in t,True)
    star=Source(sources_root()/'rho-seq__10.1016+j.molcel.2021.11.003'/'PMC9092995_PMC9092995.xml.txt','https://pmc-oa-opendata.s3.amazonaws.com/PMC9092995.1/PMC9092995.1.xml; Key Resources oligonucleotides')
    if have(c,star):
        t=''.join(star.path.read_text().split())
        c('Companion RT primer printed',('RTprimer:'+COMPANION_RT)in t,True)
        c('Companion universal PCR primer printed',('UniversalPCRprimer:'+universal_primer().top())in t,True)
        c('Companion barcoded PCR primer printed',indexed_primer('plus').top() in t,True)
    c('Publishable graph',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
