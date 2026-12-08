"""Protocol-owned selected chemical classes; incomplete source-qualified graph."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, revcomp, feature, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot, DetailView, SourceCoverage, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry
from protocol_model import role
from seqprimers import TRUSEQ

def scene(name,text):
    sc=Scene();sc.strand(name,[Segment(name,text,placeholder=True)]);return sc

def probe_pool_member():
    """Probe-bearing strand of one input pool member, from the authors’ RAP guide §3.1."""
    sc = Scene()
    sc.strand('antisense_probe', [
        Segment('left PCR tag', 'N' * 20, placeholder=True),
        Segment('target-complementary interval', 'N' * 120, placeholder=True),
        Segment('right PCR tag', 'N' * 20, placeholder=True),
    ], label='One tagged ssDNA member of the probe pool')
    return sc

def clean(g,key,x,label,*,library=False,state=None):
    condition=g.input(key+'_condition',label,K.CONDITION)
    kept=g.product(key+'_kept','Source recovered material; no perfect purity or quantitative partition assumed',K.LIBRARY if library else K.MOLECULAR,state=state)
    waste=g.product(key+'_waste','Actually separated cleanup fractions with unquantified molecular carryover',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,waste));g.discard(waste,'Source physical separation, not perfect molecular classification.');return kept

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source mixture',catalyst=False,product=None,state=None,chemical_state=None,molecular=False):
    stock=g.input(key+'_reagent',('Source PCR operating conditions; physical supplies separately inventoried' if kind==S.PCR else reagent),K.CATALYST if catalyst else (K.MOLECULAR if molecular else K.CONDITION))
    y=g.product(key+'_product',product or label+'; all physical reaction companions retained until separation',K.MOLECULAR,state=state,chemical_state=chemical_state)
    kwargs={}
    if kind==S.MAGIC:kwargs['reason']='Source operation established; exact internal chemistry/geometry not assembled from unreviewed historical originals.'
    if kind==S.PCR:kwargs['geometry']=PCRGeometry.unavailable(
        x.state, reason='The terminal tag regions select the probe subset. Study-specific tag sequences and exact primer pairing await Table S5.')
    inputs=[(x,R.TEMPLATE),(stock,R.CATALYST if catalyst else (R.STRUCTURAL if molecular else R.CONDITION))]
    if molecular:
        env=g.input(key+'_environment','Source reaction/workup environment; molecular reagent is a separate physical contribution',K.CONDITION);inputs.append((env,R.CONDITION))
    if kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING} and not catalyst:
        enzyme=g.input(key+'_enzyme','Explicit catalytic component of source mixture: '+reagent,K.CATALYST);inputs.append((enzyme,R.CATALYST))
    if kind==S.PCR:
        supplies=g.input(key+'_supplies','Actual PCR reagent inventory; number/packaging/addition schedule of source stocks unassembled',K.MOLECULAR)
        cat=g.product(key+'_polymerase','Source PCR polymerase functional class; identity/dose unassembled',K.CATALYST)
        nts=g.product(key+'_nts','PCR nucleotide substrates; identities/doses unassembled, no precursor-recipe inheritance',K.MOLECULAR)
        buf=g.product(key+'_buffer','Source PCR buffer components; composition unassembled',K.CONDITION)
        primers=[g.product(key+'_primer_'+arm,'Source PCR primer functional class; body/endpoint unassembled',K.OLIGO,state=scene(key+'_primer_'+arm,'[source primer body/index geometry unassembled]')) for arm in ('f','r')]
        g.react(key+'_inventory','Bookkeeping decomposition of actual PCR supplies; not a documented master-mix factory',S.GENERIC,((supplies,R.STRUCTURAL),),(cat,nts,buf,*primers),changes_molecule=False)
        inputs.extend(((cat,R.CATALYST),(nts,R.STRUCTURAL),(buf,R.CONDITION),*((p,R.STRUCTURAL) for p in primers)))
    g.react(key,label,kind,inputs,(y,),**kwargs);return y

def qc_split(g,key,x,label):
    assay=g.product(key+'_assay','Physically separate source analytical aliquot',K.QC)
    kept=g.product(key+'_retained','Unassayed retained preparation for downstream library work',K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(assay,kept));g.mark_terminal(Terminal(assay.id,Disposition.QC,'Source analytical aliquot never feeds retained library.'));return kept
SOURCE = 'Engreitz et al., Cell 159:188–199, Figure 1A, RAP with AMT Crosslinking and published Extended Experimental Procedures pp. S1–S2. DOI 10.1016/j.cell.2014.08.018.'
AMT_SCOPE = 'Published Cell Extended Experimental Procedures, RAP-RNA with AMT Crosslinking, p. S2'
RNA_LIBRARY_SCOPE = 'Published Cell Extended Experimental Procedures pp. S1–S2, RNA sequencing'
RUN_SCOPE = 'GEO GSM1348348 / ENA SRX490377 / SRR1193456, U1-RAP-RNA-AMT-131108'
PREDECESSOR = 'Engreitz et al. 2013, Science 341:1237973, Supplementary Methods p. 7 and Table S5'
U1_PROBE_SOURCE = 'Engreitz et al. 2014, published Table S4, Sheet1 U1 rows'
U1_PROBES = (
    'CAGGGGAGAGCGCGAACGCAGTCCCCCACTACCACAAATTATGCAGTCGA',
    'GTTTCCCGCATTTGGGGAAATCGCAGGGGTCAGCACACCCCAAAGTGCAA',
    'TGGGTGAGCCTCGCCCTGGGAAAACCACCTTCATGATCATGGTATCTCCC',
)
FIRST_ADAPTER_BODY = 'AGAUCGGAAGAGCGUCGUG'
RT_PRIMER = 'ACACGACGCTCTTCCGA'
SECOND_ADAPTER_BODY = 'AGATCGGAAGAGCACACGTCTG'
UNIVERSAL_PCR_PRIMER = 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT'
INDEX_ARM = 'CAAGCAGAAGACGGCATACGAGAT'
INDEX_SUFFIX = 'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT'

def second_adapter_parts():
    return [Segment('3Tr3 adapter', SECOND_ADAPTER_BODY, inferred=True),
            Segment('Terminal ddC', 'C', inferred=True)]

def ligate_second_adapter(g, copied):
    """Adapt the selected cDNA 3′ end using the cited strand-specific method."""
    base = g.input('cdna_hydrolysis_base', 'Sodium hydroxide for RNA hydrolysis',
                   K.CONDITION, source=PREDECESSOR)
    acid = g.input('cdna_neutralization_acid', 'Acetic acid for neutralization',
                   K.CONDITION, source=PREDECESSOR)
    acceptor = Scene()
    retained_strand = copied.state.strands['selected cDNA'].segs
    acceptor.strand('cDNA', retained_strand, mod3='OH')
    hydrolyzed_view = Scene()
    hydrolyzed_view.strand('cDNA', retained_strand, mod3='OH')
    hydrolyzed_view.strand('RNA products', [role('RNA fragments and possible other carryover')])
    hydrolyzed = g.product('cdna_hydrolyzed', 'cDNA with RNA hydrolysis products',
                            K.MOLECULAR, state=hydrolyzed_view)
    g.react('cdna_hydrolysis','Hydrolyze the retained RNA after RT',S.CHEMICAL_CONVERSION,
            ((copied,R.TEMPLATE),(base,R.CONDITION)),(hydrolyzed,),source=PREDECESSOR)
    neutral = g.product('cdna_neutralized', 'Neutralized cDNA preparation',
                        K.MOLECULAR, state=hydrolyzed_view)
    g.react('cdna_neutralize','Neutralize the hydrolyzed preparation',S.QUENCHING,
            ((hydrolyzed,R.TEMPLATE),(acid,R.CONDITION)),(neutral,),source=PREDECESSOR)
    recovered = clean(g,'cdna_preligation_workup',neutral,
                      'Recover the cDNA on silane beads before second adapter ligation',state=acceptor)
    adapter_scene = Scene()
    adapter_scene.strand('adapter', second_adapter_parts(), mod5='p', mod3='ddC:no3OH')
    adapter_scene.ligation_end('adapter', '3Tr3 adapter', through='Terminal ddC',
                               kind='single-strand', owner='adapter', polarity='5-prime')
    adapter = g.input('cdna_adapter_adapter', '5′-phosphorylated, 3′-ddC-blocked 3Tr3 adapter',
                      K.ADAPTER, state=adapter_scene, source=PREDECESSOR, inferred=True)
    ligase = g.input('cdna_ligase', 'T4 RNA ligase 1', K.CATALYST, source=PREDECESSOR)
    product_state = Scene()
    product_state.strand('cDNA', [*retained_strand, *second_adapter_parts()],
                         mod3='ddC')
    product_state.junction('cDNA', retained_strand[-1].name, '3Tr3 adapter')
    product = g.product('cdna_adapter_product', 'Selected cDNA bearing 3Tr3, with reaction companions',
                        K.MOLECULAR, state=product_state, inferred=True)
    g.react('cdna_adapter', 'INFERRED — ligate 3Tr3 to a cDNA 3′ hydroxyl',
            S.LIGATION, ((recovered, R.TEMPLATE), (adapter, R.STRUCTURAL),
                         (ligase, R.CATALYST)), (product,),
            geometry=AdapterLigationGeometry.known(
                'single-strand', acceptor, adapter_scene,
                statement='Figure 1A specifies the 3′ cDNA ligation. The cited procedure supplies the selected donor and acceptor geometry.'),
            source=PREDECESSOR)
    g.declare_reviewed_scope((
        base.id, acid.id,'cdna_hydrolysis','cdna_neutralize','cdna_preligation_workup',
        'cdna_preligation_workup_condition','cdna_adapter_adapter','cdna_ligase','cdna_adapter',
    ), PREDECESSOR)
    return product


def finish_library(graph, adapted):
    """Compute both PCR extensions of the selected library-forming class."""
    recovered = clean(graph, 'adapter_cleanup', adapted, 'Recover the ligated cDNA on silane beads',
                      state=adapted.state)
    universal_ref = Construct([Segment('Universal PCR primer', UNIVERSAL_PCR_PRIMER)])
    universal = graph.input('universal_primer', 'Table S5 universal PCR primer', K.OLIGO,
                            state=universal_ref, inferred=True, source=PREDECESSOR)
    indexed_ref = Construct([
        Segment('Outer P7 arm', INDEX_ARM),
        Segment('Unassigned eight-base sample index', 'N' * 8, placeholder=True,
                feature=feature('rap.sample.index', 'sample_index', 'unknown')),
        Segment('Fixed inner arm of the indexed PCR primer', INDEX_SUFFIX),
    ])
    indexed = graph.input('indexed_primer', 'Table S5 indexed PCR primer family', K.OLIGO,
                          state=indexed_ref, inferred=True, source=PREDECESSOR)
    polymerase = graph.input('library_polymerase', 'DNA polymerase for the reported library PCR',
                             K.CATALYST, source=PREDECESSOR)
    first = PrimerExtension(Construct(recovered.state.strands['cDNA'].segs),
                            indexed_ref, len(SECOND_ADAPTER_BODY),
                            'The indexed primer pairs to the 3Tr3 DNA adapter.')
    second = PrimerExtension(first.product('Indexed-primer daughter'), universal_ref,
                             len(FIRST_ADAPTER_BODY) + 1,
                             'The universal primer pairs to the RiL-19 region and copied AR17 5′ base.')
    geometry = StrandPCRGeometry(
        recovered.state,
        (PCRStrandContact('cDNA', indexed.id, indexed_ref, first.anneal_nt),),
        'The indexed primer pairs to the retained 3Tr3 end. The universal primer pairs '
        'to the computed first daughter.',
    )
    product_state = Scene.duplex(
        second.product().segments,
        label='INFERRED — selected paired cDNA library from the two printed primer families',
    )
    amplified = graph.product('library_pcr_product', 'Amplified cDNA library',
                              K.MOLECULAR, state=product_state, inferred=True)
    graph.react('library_pcr', 'INFERRED — amplify the adapter-flanked cDNA',
                S.PCR, ((recovered, R.TEMPLATE), (universal, R.STRUCTURAL),
                        (indexed, R.STRUCTURAL), (polymerase, R.CATALYST)),
                (amplified,), geometry=geometry, source=PREDECESSOR)
    graph.annotate(DetailView('library_pcr', 'INFERRED — reciprocal PCR contact',
                              second.statement, state=second))
    purified = clean(graph, 'post_pcr_cleanup', amplified,
                     'Recover the amplified library using AMPure XP beads', state=product_state)
    library = graph.product('library_finish_product', 'Recovered RAP-RNA library for paired acquisition',
                            K.LIBRARY, state=product_state, inferred=True)
    graph.react('library_finish', 'Present the recovered library for paired sequencing',
                S.GENERIC, ((purified, R.TEMPLATE),), (library,), changes_molecule=False,
                source=PREDECESSOR)
    graph.declare_reviewed_scope((
        'adapter_cleanup_condition', 'adapter_cleanup', universal.id, indexed.id,
        polymerase.id, 'library_pcr', 'post_pcr_cleanup_condition', 'post_pcr_cleanup',
        'library_finish', library.id,
    ), PREDECESSOR)
    return library

@dataclass(frozen=True)
class CrosslinkedRNA:
    sequence:str
    mode:str='amt'
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGU') or self.mode not in {'amt','fa','fa_dsg','minus_amt','noncrosslinked'}:raise ValueError('Explicit selected RNA sequence and sourcebranch required')
    def selected_rt_copy(self,copied_residues):
        if type(copied_residues)!=int or not 0<=copied_residues<=len(self.sequence):raise ValueError('Caller-selected copied extent required, no inferredRTkinetics')
        return RetainedRNAWithCopy(self,revcomp(self.sequence[len(self.sequence)-copied_residues:].replace('U','T')))
@dataclass(frozen=True)
class RetainedRNAWithCopy:
    template:CrosslinkedRNA
    dna_extension:str
    def __post_init__(self):
        if set(self.dna_extension)-set('ACGT'):raise ValueError('DNAcopy required')
    def scene(self):
        sc=Scene();sc.strand('original_rna',[Segment('originalRNA',self.template.sequence,note='Original RNA retained; crosslinksite/partnerunassigned')]);sc.strand('cdna_extension',[Segment('DNAextension',self.dna_extension,note='Conditional copiedextension only, primerbody/endgeometryunassembled')]);return sc

def graph_for_branch(branch='amt',short_target=True):
    if branch not in {'amt','fa','fa_dsg','minus_amt','noncrosslinked'}:raise ValueError('Actual sourcecrosslink/control branch required')
    g=ProtocolGraph('RAP-RNA — '+branch,authority=SOURCE,representation='published_instance')
    selected_cells = ('V6.5 mouse ES cells, native U1 RNA capture' if branch == 'amt' and short_target
                      else 'Associated-manuscript mouse ES cells, selected RNA target unassigned')
    x=g.input('cells',selected_cells,K.MOLECULAR,primary=True)
    if branch in {'amt','minus_amt'}:
        x=op(g,'photo',x,'Source0.5mg/mlAMT(orPBSminusAMTcontrol),longwaveUV7min',S.CROSS_LINKING,reagent='AMT+UV' if branch=='amt' else 'SourcePBS+UVcontrol; noAMTintroduced',molecular=True,product='SourceAMT RNAcrosslinkpopulation withunreactedRNA andcellcompanions retained' if branch=='amt' else 'SourceUVcontrolcellpopulation; noinstalledAMTadductasserted')
        enriched = g.product('nuclear_enriched','Nuclear-enriched material retained for TRIzol isolation',
                              K.MOLECULAR)
        excluded = g.product('nuclear_enrichment_other','Material outside the retained nuclear fraction',
                              K.MOLECULAR)
        g.react('nuclear_enrich','Enrich nuclei before TRIzol isolation',S.SPLIT,
                ((x,R.TEMPLATE),),(enriched,excluded),source=SOURCE)
        g.mark_terminal(Terminal(excluded.id,Disposition.UNRESOLVED,
                                 'Exact enrichment conditions and excluded material fate remain open.'))
        x = enriched
        x=op(g,'trizol',x,'SourceAMTTRIzol isolation removesprotein/DNAassociation beforeRNAcapture',S.EXTRACTION,reagent='SourceTRIzolworkup',molecular=True)
        x=clean(g,'trizol_recover',x,'SourceAMTnucleicacidextraction/recovery')
        x=op(g,'fragment',x,'Fragment the extracted RNA to a median near 100 nt',
             S.FRAGMENTATION,reagent='Ambion RNA Fragmentation Buffer, published AMT procedures')
        x=op(g,'dnase',x,'SourceAMTdigestresidualDNA afterfragmentation',S.DIGESTION,reagent='SourceDNase, completeends unassembled',product='SourcecrosslinkedRNA plusdigestedDNAproducts andotherreactioncompanions retained')
        x=clean(g,'capture_input',x,'Recover purified RNA after DNase treatment')
        selected=g.product('capture_rna_2ug','Actual 2 ug purified RNA allocation for capture',K.MOLECULAR)
        remainder=g.product('capture_rna_remainder','Untransferred purified RNA stock if any; amount and later fate unassigned',K.MOLECULAR)
        g.react('capture_allocate','Allocate source 2 ug RNA before capture; original stock amount unassigned',S.SPLIT,((x,R.TEMPLATE),),(selected,remainder))
        g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'Amount and later fate of this local stock remainder remain unassembled.'))
        g.declare_reviewed_scope(
            ('cells', 'photo', 'photo_reagent', 'nuclear_enrich', 'trizol', 'trizol_reagent',
             'trizol_recover', 'fragment', 'dnase', 'dnase_enzyme', 'capture_input',
             'capture_allocate'),
            'Engreitz et al. published Cell Experimental Procedures, RAP with AMT Crosslinking, and '
            'Extended Experimental Procedures p. S2. This scope identifies the operations '
            'and selected 2 µg allocation.')
        x=selected
    else:
        if branch=='fa_dsg':x=op(g,'dsg',x,'Source2mMDSG before3%FA',S.CROSS_LINKING,reagent='SourceDSG',molecular=True,product='Sourceprotein-proteincrosslinkedcellclasses plusunreactedcompanions')
        if branch!='noncrosslinked':x=op(g,'fa',x,'Source2%FA (FAbranch) or3%FA (FA-DSGbranch)',S.CROSS_LINKING,reagent='Sourceformaldehyde',molecular=True,product='SourceRNA-protein/proteincomplexes plusunreactedcellmaterial; no directRNA-RNApsoralenbridgeasserted')
        x=op(g,'solubilize',x,'SourceFAstrongsonication orFA-DSGlightsonication',S.FRAGMENTATION,reagent='Sourcechosenbranchsonication; captureinputworkupgeometryunassembled')
        if branch=='fa_dsg':x=op(g,'dsg_dnase',x,'SourceFA-DSGDNaseI afterlights sonication',S.DIGESTION,reagent='SourceDNaseI',product='SourceRNA/proteincomplexes plusDNAcleavageproducts untilactualworkup')
    if short_target:
        if branch in {'amt','minus_amt'}:
            probe_state = Scene()
            for number, sequence in enumerate(U1_PROBES, start=1):
                probe_state.strand(f'U1 probe {number}',
                                   [Segment(f'Ordered U1 probe {number}', sequence)], mod5='biotin')
            probe=g.input('antisense_probe','Three ordered 50 nt 5′-biotinylated U1 probes',
                          K.OLIGO,state=probe_state,source=U1_PROBE_SOURCE)
            g.annotate(DetailView(probe.id,'Three ordered U1 capture probes',
                                  'Each probe is a separate 5′-biotinylated DNA strand.',
                                  slot=AnnotationSlot.BEFORE_WORKFLOW))
            g.declare_reviewed_scope((probe.id,), U1_PROBE_SOURCE)
        else:
            probe=g.input('antisense_probe','Ordered 50 nt 5′-biotinylated probes for the selected short RNA',
                          K.OLIGO,state=scene('biotin_probe','[5′-biotinylated antisense DNA probe]'))
    else:
        precursor=g.input('probe_templates','Source tiled probe pool with 120-nt targets and terminal PCR tags',
                          K.MOLECULAR,state=probe_pool_member(),
                          source='Published Experimental Procedures, Probe Design and Generation; authors’ 141018 RAP Protocol §3.1')
        p=op(g,'probe_amplify',precursor,'SourcePCRamplifiedprobesubsets',S.PCR,reagent='SourceprobePCRcomponentsunassembled')
        p=op(g,'probe_transcribe',p,'Sourceprobeproduction IVT',reagent='SourceIVTreagents/polymeraseunreviewed')
        p=op(g,'probe_reverse',p,'Source5primebiotinDNAprimerRT generatesantisensessDNAprobes',reagent='SourceprobeRTreagents/biotinprimerunreviewed')
        probe=p
    hyb=g.product('hybridized','RNAcomplexes withbiotinDNAhybridprobe plusunboundRNA/DNAprobe/reactioncompanions',K.MOLECULAR)
    condition=g.input('hyb_conditions','Published AMT LiCl hybridization buffer with urea at 55 °C' if branch in {'amt','minus_amt'} else 'Source37C2h denaturingbuffer;5millioncells/50pmolprobe',K.CONDITION)
    g.react('hybridize','SourcespecificRNAantisensehybridization',S.HYBRIDIZATION,((x,R.TEMPLATE),(probe,R.STRUCTURAL),(condition,R.CONDITION)),(hyb,))
    beads=g.input('beads','SourceFig1/method159streptavidin captureofbiotinDNAprobecomplexes',K.SELECTION);bound=g.product('bound','Probe/bead-associatedRNAcomplexpopulation; no transferofprobeBiotin ontoRNA',K.MOLECULAR);rest=g.product('unbound','Physically separatedcapturefraction; specificcomposition/laterfateunresolved',K.MOLECULAR)
    g.react('capture','Sourcecaptureandwashinterface',S.AFFINITY_CAPTURE,((hyb,R.TEMPLATE),(beads,R.SELECTION)),(bound,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Sourceworkupcompanionfraction; no perfectspecificity ordownstreamuse inferred.'))
    if branch in {'amt','minus_amt'}:
        low = clean(g,'amt_low_wash',bound,'Wash captured RNA complexes three times in the AMT low-stringency buffer')
        washed = clean(g,'amt_high_wash',low,'Wash retained complexes three times in the AMT high-stringency buffer')
        released = op(g,'amt_release',washed,'Use RNase H to release captured RNA complexes',
                      S.DIGESTION,reagent='RNase H named by the published AMT supplement',catalyst=True,
                      product='Released RNA complexes and RNA–DNA hybrid cleavage products before recovery')
        retained = Scene()
        retained.strand('captured RNA', [Segment('Recovered RNA interval', 'N' * 24, placeholder=True)],
                         label='Selected RNA bearing a retained AMT crosslink')
        x = clean(g,'amt_silane_recovery',released,'Recover released RNA with silane-coated beads',state=retained)
        seal_ready = Scene()
        seal_ready.strand('captured RNA', retained.strands['captured RNA'].segs, mod3='OH')
        end_repair_enzymes = (
            g.input('amt_fastap', 'FastAP phosphatase', K.CATALYST, source=RNA_LIBRARY_SCOPE),
            g.input('amt_pnk', 'T4 polynucleotide kinase', K.CATALYST, source=RNA_LIBRARY_SCOPE),
            g.input('amt_end_dnase', 'TURBO DNase', K.CATALYST, source=RNA_LIBRARY_SCOPE),
            g.input('amt_exoi', 'Exonuclease I', K.CATALYST, source=RNA_LIBRARY_SCOPE),
        )
        repaired = g.product('amt_library_end_prep_product','RNA with prepared ends and companion products',
                             K.MOLECULAR,state=seal_ready,inferred=True)
        g.react('amt_library_end_prep','INFERRED — prepare RNA ends and digest residual DNA',
                S.END_REPAIR,((x,R.TEMPLATE),*((enzyme,R.CATALYST) for enzyme in end_repair_enzymes)),
                (repaired,),source=RNA_LIBRARY_SCOPE)
        x = repaired
        x = clean(g,'amt_library_end_recovery',x,'Recover the RNA for 3′ adapter ligation',state=seal_ready)
        adapter_prefix = Segment('RiL-19 bases before the RT contact', FIRST_ADAPTER_BODY[:3])
        adapter_bind = Segment('RiL-19 RT footprint', FIRST_ADAPTER_BODY[3:])
        terminal_ddc = Segment('RiL-19 terminal ddC', 'C')
        adapter_parts = [adapter_prefix, adapter_bind, terminal_ddc]
        first_adapter_view = Scene()
        first_adapter_view.strand('RiL-19', adapter_parts, mod5='P', mod3='ddC')
        first_adapter_view.ligation_end('RiL-19', adapter_prefix.name, kind='single-strand',
                                       polarity='5-prime')
        seal_ready.ligation_end('captured RNA','Recovered RNA interval',kind='single-strand',
                                polarity='3-prime',owner='substrate')
        first_adapter = g.input('amt_rna_adapter','RiL-19 RNA adapter, 5′ phosphate and 3′ ddC',
                                K.ADAPTER,state=first_adapter_view,source=PREDECESSOR,inferred=True)
        ligase = g.input('amt_rna_ligase','T4 RNA ligase 1',K.CATALYST,source=PREDECESSOR)
        adapted = Scene()
        adapted_parts = [*seal_ready.strands['captured RNA'].segs,*adapter_parts]
        adapted.strand('captured RNA', adapted_parts,mod3='ddC')
        adapted.junction('captured RNA','Recovered RNA interval',adapter_prefix.name)
        ligated = g.product('amt_library_entry_product','3′-adapted RNA and reaction companions',
                            K.MOLECULAR,state=adapted,inferred=True)
        g.react('amt_library_entry','Attach a 3′ adapter before reverse transcription',S.LIGATION,
                ((x,R.TEMPLATE),(first_adapter,R.STRUCTURAL),(ligase,R.CATALYST)),(ligated,),
                geometry=AdapterLigationGeometry.known(
                    'single-strand',seal_ready,first_adapter_view,
                    statement='The selected RNA 3′ hydroxyl joins the 5′ phosphate of RiL-19.'),
                source=PREDECESSOR)
        x = clean(g,'amt_first_adapter_recovery',ligated,
                  'Recover RiL-19-adapted RNA on silane beads',state=adapted)
        g.declare_reviewed_scope((
            'photo_environment', 'trizol_environment', 'trizol_recover_condition',
            'fragment_reagent', 'dnase_reagent', 'capture_input_condition', 'hyb_conditions',
            'hybridize', 'beads', 'capture',
            'amt_low_wash','amt_low_wash_condition','amt_high_wash','amt_high_wash_condition',
            'amt_release','amt_release_reagent','amt_silane_recovery','amt_silane_recovery_condition',
        ), AMT_SCOPE)
        g.declare_reviewed_scope((
            'amt_library_end_prep','amt_fastap','amt_pnk','amt_end_dnase','amt_exoi',
            'amt_library_end_recovery','amt_library_end_recovery_condition',
        ), RNA_LIBRARY_SCOPE)
        rt_cat=g.input('rt_catalyst','AffinityScript Reverse Transcriptase',K.CATALYST,source=PREDECESSOR)
        rt_primer_ref = Construct([Segment('AR17 5′ overhang',RT_PRIMER[:1]),
                                   Segment('AR17 paired 3′ tract',RT_PRIMER[1:])])
        rt_primer=g.input('rt_primer','AR17 RT primer',K.OLIGO,
                          state=rt_primer_ref,source=PREDECESSOR)
        template_ref = Construct([
            Segment(part.name,part.top.replace('U','T'),placeholder=part.placeholder)
            for part in adapted_parts
        ])
        rt_copy = PrimerExtension(template_ref,rt_primer_ref,len(adapter_bind.top),
                                  'AR17 matches the RiL-19 body. Its 5′ A remains unpaired at the ddC end.')
        rt_state = Scene()
        rt_state.strand('retained RNA',x.state.strands['captured RNA'].segs,mod3='ddC')
        rt_state.anneal('selected cDNA',rt_copy.product().segments,to='retained RNA',
                        pair=('AR17 paired 3′ tract',adapter_bind.name),mod3='OH',
                        unpaired=('AR17 5′ overhang',),
                        label='INFERRED — cDNA with unassigned stop position')
        copied=g.product('rt_product','Stopped/runoff cDNA with original RNA/crosslinks/primers and companions; no deletion of RNA',K.MOLECULAR,state=rt_state)
        g.react('rt', 'Reverse-transcribe the captured AMT-crosslinked RNA',
                S.REVERSE_TRANSCRIPTION,
                ((x,R.TEMPLATE),(rt_cat,R.CATALYST),(rt_primer,R.STRUCTURAL)),
                (copied,),source=PREDECESSOR + '; crosslinks are retained per published Cell Figure 1A.')
        g.declare_reviewed_scope((
            'amt_rna_adapter','amt_rna_ligase','amt_library_entry','amt_first_adapter_recovery',
            'amt_first_adapter_recovery_condition','rt_catalyst','rt_primer','rt',
        ), PREDECESSOR)
        x=copied
        x=ligate_second_adapter(g,x)
    else:
        x=clean(g,'wash',bound,'SourceFAbranches six45C washes')
        x=op(g,'rnaseh_elute',x,'SourceFAbranchesRNaseHelution oftargetRNA/co-purifyingcomplexes',S.DIGESTION,reagent='SourceRNaseH',product='Releasedcomplexes withRNA-DNAhybridcleavageproducts/probe/beads andenzymes untilactualseparation')
        x=op(g,'proteinase',x,'SourceFAbranchesProteinaseKdigestion',S.DEPROTEINIZATION,reagent='SourceProteinaseK',product='RNA/probe/DNA/proteinremnantmixture; exactsourcecrosslinkreversalunassembled')
        x=clean(g,'recover_rna',x,'Sourceisolationofnucleicacids afterRNaseH/ProteinaseK')
    library_scope = 'Engreitz et al., published Cell Figure 1A, Sequencing and Alignment, and Extended Experimental Procedures'
    if branch in {'amt', 'minus_amt'}:
        library = finish_library(g, x)
    else:
        finishing = g.input('library_finish_reagent', 'Study-specific downstream library assembly supplies',
                            K.CONDITION, source=library_scope)
        library = g.product('library_finish_product', 'Prepared RAP-RNA library for paired acquisition',
                            K.LIBRARY, source=library_scope)
        g.react('library_finish', 'Complete the library for paired acquisition', S.MAGIC,
                ((x, R.TEMPLATE), (finishing, R.CONDITION)), (library,),
                reason='The sequenced library is source-reported. Actual finishing geometry and '
                       'the reagent identity remain open.',
                source=library_scope)
        g.declare_reviewed_scope(('library_finish', library.id), library_scope)
    mate_uses = {'Read 1': 'include', 'Read 2': 'include'}
    matched = branch == 'amt' and short_target
    if matched:
        instrument = g.input('u1_amt_hiseq', 'Illumina HiSeq 2500 for the selected U1 AMT library',
                             K.CONDITION, source=RUN_SCOPE)
        submitted = g.product('amt_library_submitted', 'Native U1 AMT library submitted for paired acquisition',
                              K.LIBRARY,state=library.state)
        g.react('submit_amt_library','Submit the selected U1 AMT library for paired acquisition',
                S.GENERIC,((library,R.TEMPLATE),(instrument,R.CONDITION)),(submitted,),
                changes_molecule=False,source=RUN_SCOPE)
        g.declare_reviewed_scope((instrument.id,'submit_amt_library',submitted.id),RUN_SCOPE)
        library = submitted
        acquisition = ('GSM1348348 / SRR1193456 is the matched paired HiSeq 2500 U1 AMT library. '
                       'The first 2,048 deposited pairs contain 31 bases per mate. Canonical '
                       'Illumina Read 1 and Read 2 sites pair in full on the inferred duplex. '
                       'Exact acquisition cycles, index acquisition and native occupancy remain open.')
    else:
        acquisition = ('The article reports read pairs. Sequencer, individual cycles, and '
                       'primer assignments for this preparation remain open.')
    library_ref = (Construct(library.state.strands['top'].segs, name='Inferred paired U1 library')
                   if matched else None)
    g.sequence(library, SequencingPlan(
        acquired_roles=('Read 1','Read 2'), read_uses=mate_uses, limitation=acquisition,
        library=library_ref,primers=(TRUSEQ['R1'],TRUSEQ['R2']) if matched else ()))
    if matched:
        g.add_source_item(SourceItem(
            'u1_library_contacts', SOURCE + '; ' + PREDECESSOR,
            'Reported U1 probe and library oligos and checked contacts for the selected inferred route.',
        ))
        g.cover_source_item(SourceCoverage(
            'u1_library_contacts', 'modelled', 'submit_amt_library',
            'The U1 pool is transcribed from Table S4. The referred 2013 Table S5 orders '
            'supply RT and both PCR contacts. Canonical sequencing primer footprints pair '
            'on the loaded inferred product. Exact occupancies and acquisition cycles remain open.',
        ))
    return g

def protocol_graph():
    return graph_for_branch()


PAGE_FILE = 'rap-rna.html'


def render_page():
    from protocol_views import render_annotations, sequencing_limitation
    from seqprimers import diagram, read_spec, read_spec_table

    graph = protocol_graph().require_publishable()
    endpoint = 'amt_library_submitted'
    plan = graph.sequencing[endpoint]
    recovered = graph.materials['amt_silane_recovery_kept']
    workflow = Workflow(MolecularState('Recovered U1-associated RNA',
                                       tuple(recovered.state.rows())), track_graph=False)
    for material, title in (
        ('amt_library_entry_product', 'Attach a 3′ adapter to the recovered RNA'),
        ('rt_product', 'Copy RNA while the AMT crosslink is still present'),
        ('cdna_adapter_product', 'INFERRED — add the second adapter at the copied cDNA end'),
        (endpoint, 'INFERRED — amplify and recover the paired-read library'),
    ):
        workflow.react(title, graph.materials[material].state.rows())
    return "\n".join((
        head('RAP-RNA'), '<main class="wrap" data-protocol-complete="true"><h1>RAP-RNA</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', '31 deposited', 'Other end of the captured RNA fragment',
                      plan.read_uses['Read 1']),
            read_spec('Read 2', '31 deposited', 'Mapped 5′ base reports the RT stop used to locate nearby 5′ splice sites',
                      plan.read_uses['Read 2']),
        ), 'Paired HiSeq 2500. Both mates are 31 bases in the previously checked '
           '2,048 deposited pairs. Original acquisition cycles remain open.'),
        diagram(plan.library, plan.primers,
                caption='INFERRED — U1 AMT library and paired read directions'),
        '<p>Canonical sequencing primers have checked contacts on the inferred duplex. '
        'The loaded primer species and acquired index roles remain open. '
        '<a href="https://www.ebi.ac.uk/ena/browser/view/SRR1193456">Deposited run SRR1193456</a></p>',
        '<h2>How the captured RNA leaves a stop in the library</h2>',
        '<p>The AMT crosslinks remain during reverse transcription. The library then '
        'preserves the stop by attaching an adapter to the copied cDNA end.</p>',
        workflow_panel(workflow),
        '<details><summary>Full native U1 capture and preparation</summary>',
        info('The published AMT procedures specify RNase H release and silane RNA recovery. '
             'The cited 2013 method supplies RiL-19, AR17 and 3Tr3. Both printed PCR '
             'primer families have checked contacts on the selected molecular route.'),
        sequencing_limitation(plan), workflow_panel(workflow_from_protocol_graph(graph, endpoint)), '</details>',
        '<details><summary>U1 capture probe inventory</summary>',
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW), '</details>',
        '<details><summary>Reciprocal PCR contact</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        "</main>",
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();rna=CrosslinkedRNA('ACGUUGCA');copy=rna.selected_rt_copy(3)
    c('SelectedRTstopretainsfullphysicalRNA',copy.template.sequence,'ACGUUGCA')
    c('ConditionalRTcopiesthreeRNApositionsintoDNA',copy.dna_extension,'TGC')
    c('NoRTbasescopiedproducesemptyextensionnotdeletedtemplate',rna.selected_rt_copy(0).dna_extension,'')
    a=graph_for_branch();f=graph_for_branch('fa');d=graph_for_branch('fa_dsg')
    c('AMTproteinremovalprecedesRNAcapture',tuple(a.steps).index('trizol_recover')<tuple(a.steps).index('capture'),True)
    c('Each source elution has its own branch',
      'rnaseh_elute' in f.steps and 'rnaseh_elute' not in a.steps
      and 'amt_release' in a.steps and 'amt_release' not in f.steps,True)
    c('DSGbranchalonehasprotein-proteinprestep','dsg' in d.steps and 'dsg' not in f.steps,True)
    c('UVcontrolcontainsnoAMTinput','noAMTintroduced' in graph_for_branch('minus_amt').materials['photo_reagent'].label,True)
    p=Source(sources_root()/'rap-rna__10.1016+j.cell.2014.08.018'/'j.cell.2014.08.018_PMC4177037.xml.txt','get_sources --slugs rap-rna__10.1016+j.cell.2014.08.018')
    if have(c,p,label='associatedMSsource'):
        t=p.path.read_text();c('SourcecDNAadapterrecoverywithoutRNAcrosslinkreversal','without reversal of crosslinks' in t and '3’ end of the cDNA' in t,True)
    c('Actual capture allocation follows recovery',a.producer_of('capture_rna_2ug').id,'capture_allocate')
    c('Untransferred capture stock does not feed hybridization','capture_rna_remainder' not in tuple(z.material for z in a.steps['hybridize'].inputs),True)
    c('AMT physical reagent is molecular',a.materials['photo_reagent'].kind,K.MOLECULAR)
    c('RT consumes the referred AffinityScript catalyst',
      (a.materials['rt_catalyst'].label,'rt_catalyst' in tuple(z.material for z in a.steps['rt'].inputs)),
      ('AffinityScript Reverse Transcriptase',True))
    c('TRIzol physical workup reagent is molecular',a.materials['trizol_reagent'].kind,K.MOLECULAR)
    c('AMT silane recovery follows RNase H release',
      a.steps['amt_silane_recovery'].inputs[0].material,'amt_release_product')
    c('The modeled RNA adapter ligation precedes RT',
      a.steps['rt'].inputs[0].material,'amt_first_adapter_recovery_kept')
    c('Matched archive describes two acquired mates',
      a.sequencing['amt_library_submitted'].acquired_roles,('Read 1','Read 2'))
    c('The three U1 probes are separate strands and biotinylated',
      [(len(strand.segs[0].top),strand.mod5) for strand in a.materials['antisense_probe'].state.strands.values()],
      [(50,'biotin')] * 3)
    rt_binding = a.materials['rt_product'].state.strands['selected cDNA']
    c('AR17 5′ base is explicitly unpaired',rt_binding.unpaired,('AR17 5′ overhang',))
    c('The recovered U1 route meets the graph gate',a.publication_problems(),[])
    c.report()
if __name__=='__main__':selftest()
