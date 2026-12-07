"""Protocol-owned selected chemical classes; incomplete source-qualified graph."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, revcomp, feature, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry
from protocol_model import role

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
SOURCE='Associated accepted-manuscript PMC4177037 Methods137–163,overview69–91 andFig1caption403; finalpublicationapplicability unverified, actualSIgated. DOI10.1016/j.cell.2014.08.018.'
RNA_LIBRARY_GUIDE = 'Authors’ 141018 RAP protocol, §§8.1.1 and 8.1.4–8.1.6'
SECOND_ADAPTER_BODY = 'AGATCGGAAGAGCACACGTCTG'
GUIDE_PCR_SOURCE = 'Authors’ 141018 RAP protocol, §§8.1.1 and 8.1.7, pp. 29 and 31–32'
GUIDE_UNIVERSAL_PRIMER = 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT'
GUIDE_INDEXED_PRIMER = 'CAAGCAGAAGACGGCATACGAGATCCTGGTAGGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT'

def second_adapter_parts():
    return [Segment('3Tr3 adapter', SECOND_ADAPTER_BODY, inferred=True),
            Segment('Terminal ddC', 'C', inferred=True)]

def ligate_second_adapter(g, copied):
    """Source-guide local route for adapting the selected AMT cDNA 3′ end."""
    guide = g.input('cdna_preligation_supplies', 'Guide’s excess-primer/probe removal and cDNA recovery supplies',
                    K.CONDITION, source=RNA_LIBRARY_GUIDE)
    acceptor = Scene()
    acceptor.strand('cDNA', [role('Selected cDNA with an unassigned endpoint')], mod3='OH')
    recovered = g.product('cdna_ligation_input', 'Guide-scoped single-stranded cDNA after probe and RNA removal',
                          K.MOLECULAR, state=acceptor, inferred=True)
    g.react('cdna_preligation_workup', 'INFERRED — guide’s pre-ligation cDNA workup', S.MAGIC,
            ((copied, R.TEMPLATE), (guide, R.CONDITION)), (recovered,),
            reason='The author guide describes primer digestion, probe removal and RNA hydrolysis before cDNA adapter ligation. '
                   'This inferred recovery hands the cDNA to the ligation. Which companion species '
                   'persist in the selected study preparation remains unassigned.',
            source=RNA_LIBRARY_GUIDE)
    adapter_scene = Scene()
    adapter_scene.strand('adapter', second_adapter_parts(), mod5='p', mod3='ddC:no3OH')
    adapter_scene.ligation_end('adapter', '3Tr3 adapter', through='Terminal ddC',
                               kind='single-strand', owner='adapter', polarity='5-prime')
    adapter = g.input('cdna_adapter_adapter', 'Guide 5′-phosphorylated, 3′-ddC-blocked 3Tr3 adapter',
                      K.ADAPTER, state=adapter_scene, source=RNA_LIBRARY_GUIDE, inferred=True)
    ligase = g.input('cdna_ligase', 'Guide T4 RNA ligase 1', K.CATALYST, source=RNA_LIBRARY_GUIDE)
    conditions = g.input('cdna_ligase_conditions', 'Guide 3Tr3 ligation reaction supplies',
                         K.CONDITION, source=RNA_LIBRARY_GUIDE)
    product_state = Scene()
    product_state.strand('cDNA', [role('Selected cDNA with an unassigned endpoint'), *second_adapter_parts()],
                         mod3='ddC')
    product_state.junction('cDNA', 'Selected cDNA with an unassigned endpoint', '3Tr3 adapter')
    product = g.product('cdna_adapter_product', 'Selected cDNA bearing the guide’s 3′ adapter, with reaction companions',
                        K.MOLECULAR, state=product_state, inferred=True)
    g.react('cdna_adapter', 'INFERRED — ligate the guide’s 3Tr3 adapter to a cDNA 3′ hydroxyl',
            S.LIGATION, ((recovered, R.TEMPLATE), (adapter, R.STRUCTURAL),
                         (ligase, R.CATALYST), (conditions, R.CONDITION)), (product,),
            geometry=AdapterLigationGeometry.known(
                'single-strand', acceptor, adapter_scene,
                statement='Figure 1A specifies the 3′ cDNA ligation. The author guide supplies the selected donor and acceptor geometry.'),
            source=RNA_LIBRARY_GUIDE)
    return product


def finish_guide_library(graph, adapted):
    """Follow the guide's final stages without assigning native study primer occupancy."""
    recovered = clean(graph, 'guide_adapter_cleanup', adapted, 'INFERRED — recover the ligated cDNA',
                      state=adapted.state)
    universal = graph.input('guide_universal_primer', 'Guide universal PCR primer', K.OLIGO,
                            state=Construct([Segment('Universal primer', GUIDE_UNIVERSAL_PRIMER)]),
                            inferred=True, source=GUIDE_PCR_SOURCE)
    example = Construct([Segment('Guide barcoded primer example', GUIDE_INDEXED_PRIMER)])
    indexed = graph.input('guide_indexed_primer', 'Guide example barcoded PCR primer', K.OLIGO,
                          state=example, inferred=True, source=GUIDE_PCR_SOURCE)
    polymerase = graph.input('guide_pcr_polymerase', 'Polymerase in the guide NEBNext HiFi mix',
                             K.CATALYST, inferred=True, source=GUIDE_PCR_SOURCE)
    geometry = StrandPCRGeometry(
        recovered.state,
        (PCRStrandContact('cDNA', indexed.id, example, len(SECOND_ADAPTER_BODY)),),
        'The barcoded primer’s 3′ end is complementary to the 3Tr3 body. The remaining '
        'adapter end and universal primer contact on the actual library remain open.',
    )
    product_state = Scene()
    product_state.strand('library core', (role('Selected amplified cDNA'),
                                          Segment('Copied 3Tr3 interval', SECOND_ADAPTER_BODY, inferred=True),
                                          role('Outer library end; physical sequence unresolved')),
                         label='INFERRED — retained cDNA and 3Tr3 region of the amplified library')
    amplified = graph.product('guide_pcr_product', 'Guide-scoped amplified cDNA library',
                              K.MOLECULAR, state=product_state, inferred=True)
    graph.react('guide_library_pcr', 'INFERRED — amplify the 3Tr3-ligated cDNA',
                S.PCR, ((recovered, R.TEMPLATE), (universal, R.STRUCTURAL),
                        (indexed, R.STRUCTURAL), (polymerase, R.CATALYST)),
                (amplified,), geometry=geometry, source=GUIDE_PCR_SOURCE)
    once = clean(graph, 'guide_first_post_pcr_cleanup', amplified,
                 'INFERRED — first SPRI cleanup of the amplified library', state=product_state)
    twice = clean(graph, 'guide_second_post_pcr_cleanup', once,
                  'INFERRED — second SPRI cleanup and recovery', state=product_state)
    library = graph.product('library_finish_product', 'Recovered RAP-RNA library for paired acquisition',
                            K.LIBRARY, state=product_state, inferred=True)
    graph.react('library_finish', 'Present the recovered guide-scoped library for paired sequencing',
                S.GENERIC, ((twice, R.TEMPLATE),), (library,), changes_molecule=False,
                source=GUIDE_PCR_SOURCE)
    graph.declare_reviewed_scope((
        'guide_adapter_cleanup_condition', 'guide_adapter_cleanup', universal.id, indexed.id,
        polymerase.id, 'guide_library_pcr', 'guide_first_post_pcr_cleanup_condition',
        'guide_first_post_pcr_cleanup', 'guide_second_post_pcr_cleanup_condition',
        'guide_second_post_pcr_cleanup', 'library_finish', library.id,
    ), GUIDE_PCR_SOURCE)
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
        x=op(g,'nuclear_enrich',x,'Enrich nuclei before TRIzol isolation',S.EXTRACTION,
             reagent='Nuclear-enrichment conditions delegated to the Extended Experimental Procedures',
             product='Nuclear-enriched preparation retained for TRIzol isolation')
        x=op(g,'trizol',x,'SourceAMTTRIzol isolation removesprotein/DNAassociation beforeRNAcapture',S.EXTRACTION,reagent='SourceTRIzolworkup',molecular=True)
        x=clean(g,'trizol_recover',x,'SourceAMTnucleicacidextraction/recovery')
        x=op(g,'fragment',x,'SourceAMTRNAfragmentation tosource100ntmedian',S.FRAGMENTATION,reagent='Sourcefragmentationconditions unreviewedSI')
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
            'PMC4177037 JATS line 155. This scope identifies the source operations and '
            '2 µg allocation. Outstanding Extended Experimental Procedures govern their details.')
        x=selected
    else:
        if branch=='fa_dsg':x=op(g,'dsg',x,'Source2mMDSG before3%FA',S.CROSS_LINKING,reagent='SourceDSG',molecular=True,product='Sourceprotein-proteincrosslinkedcellclasses plusunreactedcompanions')
        if branch!='noncrosslinked':x=op(g,'fa',x,'Source2%FA (FAbranch) or3%FA (FA-DSGbranch)',S.CROSS_LINKING,reagent='Sourceformaldehyde',molecular=True,product='SourceRNA-protein/proteincomplexes plusunreactedcellmaterial; no directRNA-RNApsoralenbridgeasserted')
        x=op(g,'solubilize',x,'SourceFAstrongsonication orFA-DSGlightsonication',S.FRAGMENTATION,reagent='Sourcechosenbranchsonication; captureinputworkupgeometryunassembled')
        if branch=='fa_dsg':x=op(g,'dsg_dnase',x,'SourceFA-DSGDNaseI afterlights sonication',S.DIGESTION,reagent='SourceDNaseI',product='SourceRNA/proteincomplexes plusDNAcleavageproducts untilactualworkup')
    if short_target:
        probe=g.input('antisense_probe','Source 15 pmol capture input from 3–4 purchased 50 nt 5prime-biotin DNA probes to short RNA; exacttargets/sequencesunreviewedTableS4',K.OLIGO,state=scene('biotin_probe','[5primebiotin antisenseDNAprobe; exactstudysequenceunassembled]'))
    else:
        precursor=g.input('probe_templates','Source tiled probe pool with 120-nt targets and terminal PCR tags',
                          K.MOLECULAR,state=probe_pool_member(),
                          source='Published Experimental Procedures, Probe Design and Generation; authors’ 141018 RAP Protocol §3.1')
        p=op(g,'probe_amplify',precursor,'SourcePCRamplifiedprobesubsets',S.PCR,reagent='SourceprobePCRcomponentsunassembled')
        p=op(g,'probe_transcribe',p,'Sourceprobeproduction IVT',reagent='SourceIVTreagents/polymeraseunreviewed')
        p=op(g,'probe_reverse',p,'Source5primebiotinDNAprimerRT generatesantisensessDNAprobes',reagent='SourceprobeRTreagents/biotinprimerunreviewed')
        probe=p
    hyb=g.product('hybridized','RNAcomplexes withbiotinDNAhybridprobe plusunboundRNA/DNAprobe/reactioncompanions',K.MOLECULAR)
    condition=g.input('hyb_conditions','SourceAMTalternate denaturingbuffers (SIunread)' if branch in {'amt','minus_amt'} else 'Source37C2h denaturingbuffer;5millioncells/50pmolprobe',K.CONDITION)
    g.react('hybridize','SourcespecificRNAantisensehybridization',S.HYBRIDIZATION,((x,R.TEMPLATE),(probe,R.STRUCTURAL),(condition,R.CONDITION)),(hyb,))
    beads=g.input('beads','SourceFig1/method159streptavidin captureofbiotinDNAprobecomplexes',K.SELECTION);bound=g.product('bound','Probe/bead-associatedRNAcomplexpopulation; no transferofprobeBiotin ontoRNA',K.MOLECULAR);rest=g.product('unbound','Physically separatedcapturefraction; specificcomposition/laterfateunresolved',K.MOLECULAR)
    g.react('capture','Sourcecaptureandwashinterface',S.AFFINITY_CAPTURE,((hyb,R.TEMPLATE),(beads,R.SELECTION)),(bound,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Sourceworkupcompanionfraction; no perfectspecificity ordownstreamuse inferred.'))
    x=clean(g,'wash',bound,'SourceFAbranches six45C washes;AMTalternatewashbufferdetailsunread')
    if branch in {'amt','minus_amt'}:
        x=op(g,'amt_release',x,'SourceAMTcapturedRNArecoveryinterface; releasechemistryunreviewedSI',reagent='ExactAMTrelease/endgeometrynotread; noRNaseHelutionborrowedfromFA')
        x=op(g,'amt_library_entry',x,'SourceAMTRNAtoRTsubstrate preparation; completeprimer/adapterorder inSIunreviewed',reagent='SourceRNAadapter/primerinventoryunreviewed')
        rt_supplies=g.input('rt_supplies','Actual RT supplies; packaging and identities unassembled',K.MOLECULAR)
        rt_cat=g.product('rt_catalyst','Reverse transcriptase functional class; identity/dose unreviewed',K.CATALYST)
        rt_nt=g.product('rt_nts','RT nucleotide substrates; identities/doses unreviewed',K.MOLECULAR)
        rt_primer=g.product('rt_primer','RT priming oligo class; source body/end geometry unreviewed',K.OLIGO)
        rt_buffer=g.product('rt_buffer','RT reaction buffer components; recipe unreviewed',K.CONDITION)
        g.react('rt_inventory','Bookkeeping of actual RT supplies; no master-stock packaging asserted',S.GENERIC,((rt_supplies,R.STRUCTURAL),),(rt_cat,rt_nt,rt_primer,rt_buffer),changes_molecule=False)
        copied=g.product('rt_product','Stopped/runoff cDNA with original RNA/crosslinks/primers and companions; no deletion of RNA',K.MOLECULAR)
        g.react('rt', 'Reverse-transcribe the captured AMT-crosslinked RNA',
                S.REVERSE_TRANSCRIPTION,
                ((x, R.TEMPLATE), (rt_cat, R.CATALYST), (rt_nt, R.STRUCTURAL),
                 (rt_primer, R.STRUCTURAL), (rt_buffer, R.CONDITION)),
                (copied,), source='Associated manuscript Figure 1A. Crosslinks remain during RT. '
                                  'Exact primer binding and stop locations are unassigned.')
        x=copied
        x=ligate_second_adapter(g,x)
    else:
        x=op(g,'rnaseh_elute',x,'SourceFAbranchesRNaseHelution oftargetRNA/co-purifyingcomplexes',S.DIGESTION,reagent='SourceRNaseH',product='Releasedcomplexes withRNA-DNAhybridcleavageproducts/probe/beads andenzymes untilactualseparation')
        x=op(g,'proteinase',x,'SourceFAbranchesProteinaseKdigestion',S.DEPROTEINIZATION,reagent='SourceProteinaseK',product='RNA/probe/DNA/proteinremnantmixture; exactsourcecrosslinkreversalunassembled')
        x=clean(g,'recover_rna',x,'Sourceisolationofnucleicacids afterRNaseH/ProteinaseK')
    library_scope = 'Associated manuscript PMC4177037, Sequencing and Alignment, line 163'
    if branch in {'amt', 'minus_amt'}:
        library = finish_guide_library(g, x)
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
    paired_alignment = ('Filter reads aligning to abundant transcripts and repeat elements. Align '
                        'remaining RNA-library reads to mouse RefSeq and mm9 with TopHat.')
    mate_uses = {'Read 1': paired_alignment, 'Read 2': paired_alignment}
    if branch == 'amt':
        mate_uses['Read 2'] += (' The 5′ mapped base of the second mate is the cDNA stop landmark '
                                'used to compare with annotated 5′ splice sites.')
    g.sequence(library, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
        read_uses=mate_uses,
        limitation='The associated manuscript reports read pairs. Sequencer, cycles, '
                   'and primer assignment remain open. AMT-associated cDNA stops report proximity. '
                   'Final published applicability remains open.'))
    g.add_source_item(SourceItem(
        'pending', 'Published Supplemental Experimental Procedures, Tables S4/S5 and remaining RAP originals',
        'The authors’ guide supports a local 3Tr3 PCR contact in the selected AMT route, '
        'with documented enrichment and recovery. The defining study member, full PCR geometry '
        'and instrument settings remain open. The supplemental procedures, study tag tables '
        'and scoped predecessor applicability still require review.'))
    return g

def protocol_graph():
    return graph_for_branch()


PAGE_FILE = 'rap-rna.html'


def render_page():
    from page import table
    from protocol_views import sequencing_limitation

    graph = protocol_graph()
    endpoint = 'library_finish_product'
    return "\n".join((
        head('RAP-RNA'), '<main class="wrap"><h1>RAP-RNA</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        table(('Mapped read', 'Reported use'), (
            ('Paired reads', 'Identify mouse RNA regions recovered with the selected U1 RNA.'),
            ('Read 2 mapped 5′ end', 'Locate the cDNA stop for comparison with annotated 5′ splice sites in the AMT experiment.'),
        )),
        sequencing_limitation(graph.sequencing[endpoint]),
        info('Private preview of native U1 RNA capture and AMT-associated cDNA readout. '
             'The authors’ later guide supports the conditional second-adapter contact, PCR and library recovery. '
             'Study-specific primer occupancy and exact sequencer settings remain open.'),
        info(SOURCE),
        '<h2>Copy captured U1-associated RNA and attach the second adapter</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, endpoint, stop_steps={'capture'})),
        '<details><summary>Full native U1 capture and preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, endpoint)), '</details>',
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
    c('FARNaseHelutiondoesnotgetborrowedintoAMT','rnaseh_elute' in f.steps and 'rnaseh_elute' not in a.steps,True)
    c('DSGbranchalonehasprotein-proteinprestep','dsg' in d.steps and 'dsg' not in f.steps,True)
    c('UVcontrolcontainsnoAMTinput','noAMTintroduced' in graph_for_branch('minus_amt').materials['photo_reagent'].label,True)
    p=Source(sources_root()/'rap-rna__10.1016+j.cell.2014.08.018'/'j.cell.2014.08.018_PMC4177037.xml.txt','get_sources --slugs rap-rna__10.1016+j.cell.2014.08.018')
    if have(c,p,label='associatedMSsource'):
        t=p.path.read_text();c('SourcecDNAadapterrecoverywithoutRNAcrosslinkreversal','without reversal of crosslinks' in t and '3’ end of the cDNA' in t,True)
    c('Actual capture allocation follows recovery',a.producer_of('capture_rna_2ug').id,'capture_allocate')
    c('Untransferred capture stock does not feed hybridization','capture_rna_remainder' not in tuple(z.material for z in a.steps['hybridize'].inputs),True)
    c('AMT physical reagent is molecular',a.materials['photo_reagent'].kind,K.MOLECULAR)
    c('RT consumes its actual supply-derived catalyst',a.producer_of('rt_catalyst').id=='rt_inventory' and 'rt_catalyst' in tuple(z.material for z in a.steps['rt'].inputs),True)
    c('TRIzol physical workup reagent is molecular',a.materials['trizol_reagent'].kind,K.MOLECULAR)
    c.report()
if __name__=='__main__':selftest()
