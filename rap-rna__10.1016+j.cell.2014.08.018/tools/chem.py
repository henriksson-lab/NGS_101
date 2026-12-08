"""Protocol-owned selected chemical classes; incomplete source-qualified graph."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, revcomp, feature, workflow_from_protocol_graph, workflow_panel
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
SOURCE = 'Engreitz et al., Cell 159:188–199, Figure 1A, RAP with AMT Crosslinking and published Extended Experimental Procedures pp. S1–S2. DOI 10.1016/j.cell.2014.08.018.'
AMT_SCOPE = 'Published Cell Extended Experimental Procedures, RAP-RNA with AMT Crosslinking, p. S2'
RNA_LIBRARY_SCOPE = 'Published Cell Extended Experimental Procedures pp. S1–S2, RNA sequencing'
RUN_SCOPE = 'GEO GSM1348348 / ENA SRX490377 / SRR1193456, U1-RAP-RNA-AMT-131108'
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
    retained_strand = copied.state.strands['selected cDNA'].segs
    acceptor.strand('cDNA', retained_strand, mod3='OH')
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
    product_state.strand('cDNA', [*retained_strand, *second_adapter_parts()],
                         mod3='ddC')
    product_state.junction('cDNA', retained_strand[-1].name, '3Tr3 adapter')
    product = g.product('cdna_adapter_product', 'Selected cDNA bearing the guide’s 3′ adapter, with reaction companions',
                        K.MOLECULAR, state=product_state, inferred=True)
    g.react('cdna_adapter', 'INFERRED — ligate the guide’s 3Tr3 adapter to a cDNA 3′ hydroxyl',
            S.LIGATION, ((recovered, R.TEMPLATE), (adapter, R.STRUCTURAL),
                         (ligase, R.CATALYST), (conditions, R.CONDITION)), (product,),
            geometry=AdapterLigationGeometry.known(
                'single-strand', acceptor, adapter_scene,
                statement='Figure 1A specifies the 3′ cDNA ligation. The author guide supplies the selected donor and acceptor geometry.'),
            source=RNA_LIBRARY_GUIDE)
    g.declare_reviewed_scope((
        'cdna_preligation_supplies', 'cdna_preligation_workup', 'cdna_adapter_adapter',
        'cdna_ligase', 'cdna_ligase_conditions', 'cdna_adapter',
    ), RNA_LIBRARY_GUIDE + '; conditional later-guide reference')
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
    product_state = Scene.duplex(
        [*recovered.state.strands['cDNA'].segs[:-2],
         Segment('Copied 3Tr3 interval', SECOND_ADAPTER_BODY, inferred=True),
         Segment('Outer library end; physical sequence unresolved', 'N' * 8, placeholder=True)],
        label='INFERRED — paired cDNA and 3Tr3 interval of the amplified library',
    )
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
        probe_label = ('Three ordered 50 nt 5′-biotinylated U1 probes; exact Table S4 orders deferred'
                       if branch in {'amt','minus_amt'} else
                       'Ordered 50 nt 5′-biotinylated probes for the selected short RNA')
        probe=g.input('antisense_probe',probe_label,
                      K.OLIGO,state=scene('biotin_probe','[5′-biotinylated antisense DNA probe]'))
        if branch in {'amt','minus_amt'}:
            g.declare_reviewed_scope((probe.id,), AMT_SCOPE + '; see Probe Design and Generation p. S1')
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
        first_adapter = g.input('amt_rna_adapter','RNA 3′ ligation adapter; study order unassigned',
                                K.ADAPTER, source=RNA_LIBRARY_SCOPE)
        ligase = g.input('amt_rna_ligase','RNA 3′ adapter ligation reagent; study stock unassigned',
                         K.CATALYST, source=RNA_LIBRARY_SCOPE)
        adapted = Scene()
        adapted.strand('captured RNA', [*seal_ready.strands['captured RNA'].segs,
                                         role('Attached 3′ adapter, order unresolved')])
        ligated = g.product('amt_library_entry_product','3′-adapted RNA and reaction companions',
                            K.MOLECULAR,state=adapted,inferred=True)
        g.react('amt_library_entry','Attach a 3′ adapter before reverse transcription',S.LIGATION,
                ((x,R.TEMPLATE),(first_adapter,R.STRUCTURAL),(ligase,R.CATALYST)),(ligated,),
                geometry=AdapterLigationGeometry.unavailable(
                    'The published procedure enters the RNA sequencing method at 3′ ligation. '
                    'The study donor order and exact join remain open.', seal_ready),
                source=RNA_LIBRARY_SCOPE)
        x = ligated
        g.declare_reviewed_scope((
            'photo_environment', 'trizol_environment', 'trizol_recover_condition',
            'fragment_reagent', 'dnase_reagent', 'capture_input_condition', 'hyb_conditions',
            'hybridize', 'beads', 'capture',
            'amt_low_wash','amt_low_wash_condition','amt_high_wash','amt_high_wash_condition',
            'amt_release','amt_release_reagent','amt_silane_recovery','amt_silane_recovery_condition',
        ), AMT_SCOPE)
        g.declare_reviewed_scope((
            'amt_library_end_prep','amt_fastap','amt_pnk','amt_end_dnase','amt_exoi',
            'amt_library_end_recovery','amt_library_end_recovery_condition','amt_rna_adapter',
            'amt_rna_ligase','amt_library_entry',
        ), RNA_LIBRARY_SCOPE)
        rt_supplies=g.input('rt_supplies','Actual RT supplies; packaging and identities unassembled',K.MOLECULAR)
        rt_cat=g.product('rt_catalyst','Reverse transcriptase functional class; identity/dose unreviewed',K.CATALYST)
        rt_nt=g.product('rt_nts','RT nucleotide substrates; identities/doses unreviewed',K.MOLECULAR)
        rt_primer=g.product('rt_primer','RT priming oligo class; source body/end geometry unreviewed',K.OLIGO)
        rt_buffer=g.product('rt_buffer','RT reaction buffer components; recipe unreviewed',K.CONDITION)
        g.react('rt_inventory','Bookkeeping of actual RT supplies; no master-stock packaging asserted',S.GENERIC,((rt_supplies,R.STRUCTURAL),),(rt_cat,rt_nt,rt_primer,rt_buffer),changes_molecule=False)
        rt_state = Scene()
        rt_state.strand('selected cDNA',[
            Segment('RNA-derived cDNA with an unassigned stop', 'N' * 24, placeholder=True),
        ],mod3='OH')
        rt_state.strand('retained RNA', x.state.strands['captured RNA'].segs)
        copied=g.product('rt_product','Stopped/runoff cDNA with original RNA/crosslinks/primers and companions; no deletion of RNA',K.MOLECULAR,state=rt_state)
        g.react('rt', 'Reverse-transcribe the captured AMT-crosslinked RNA',
                S.REVERSE_TRANSCRIPTION,
                ((x, R.TEMPLATE), (rt_cat, R.CATALYST), (rt_nt, R.NUCLEOTIDES),
                 (rt_primer, R.STRUCTURAL), (rt_buffer, R.CONDITION)),
                (copied,), source='Published Cell Figure 1A. Crosslinks remain during RT. '
                                  'Exact primer binding and stop locations are unassigned.')
        g.declare_reviewed_scope(('rt',), 'Published Cell Figure 1A, cDNA stops at retained AMT crosslinks.')
        x=copied
        x=ligate_second_adapter(g,x)
    else:
        x=clean(g,'wash',bound,'SourceFAbranches six45C washes')
        x=op(g,'rnaseh_elute',x,'SourceFAbranchesRNaseHelution oftargetRNA/co-purifyingcomplexes',S.DIGESTION,reagent='SourceRNaseH',product='Releasedcomplexes withRNA-DNAhybridcleavageproducts/probe/beads andenzymes untilactualseparation')
        x=op(g,'proteinase',x,'SourceFAbranchesProteinaseKdigestion',S.DEPROTEINIZATION,reagent='SourceProteinaseK',product='RNA/probe/DNA/proteinremnantmixture; exactsourcecrosslinkreversalunassembled')
        x=clean(g,'recover_rna',x,'Sourceisolationofnucleicacids afterRNaseH/ProteinaseK')
    library_scope = 'Engreitz et al., published Cell Figure 1A, Sequencing and Alignment, and Extended Experimental Procedures'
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
                       'The archive reports 62 deposited bases per spot in aggregate. Individual '
                       'mate lengths, acquisition cycles, index read and occupied primers remain open.')
    else:
        acquisition = ('The article reports read pairs. Sequencer, individual cycles, and '
                       'primer assignments for this preparation remain open.')
    g.sequence(library, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
        read_uses=mate_uses, limitation=acquisition))
    g.add_source_item(SourceItem(
        'pending', 'Direct U1 probe orders and the original strand-specific library geometry',
        'Published Supplemental Experimental Procedures support the AMT wash, RNase H release '
        'and silane recovery. Table S4 supplies the direct U1 probes. The referred Engreitz 2013 '
        'library protocol, exact RT primer and reciprocal PCR/read-primer contacts remain open.'))
    return g

def protocol_graph():
    return graph_for_branch()


PAGE_FILE = 'rap-rna.html'


def render_page():
    from page import table
    from protocol_views import sequencing_limitation

    graph = protocol_graph()
    endpoint = 'amt_library_submitted'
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
        head('RAP-RNA'), '<main class="wrap"><h1>RAP-RNA</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        table(('Mapped read', 'Reported use'), (
            ('Paired HiSeq 2500 reads', 'Identify mouse RNA regions recovered with the selected U1 RNA.'),
            ('Read 2 mapped 5′ end', 'Locate the cDNA stop for comparison with annotated 5′ splice sites in the AMT experiment.'),
        )),
        sequencing_limitation(graph.sequencing[endpoint]),
        info('The published AMT procedures specify RNase H release and silane RNA recovery. '
             'The authors’ later guide supplies a conditional second-adapter and PCR reference. '
             'Study-specific primer contacts remain open.'),
        '<h2>Copy captured U1-associated RNA and attach the second adapter</h2>',
        workflow_panel(workflow),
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
    c('RT consumes its actual supply-derived catalyst',a.producer_of('rt_catalyst').id=='rt_inventory' and 'rt_catalyst' in tuple(z.material for z in a.steps['rt'].inputs),True)
    c('TRIzol physical workup reagent is molecular',a.materials['trizol_reagent'].kind,K.MOLECULAR)
    c('AMT silane recovery follows RNase H release',
      a.steps['amt_silane_recovery'].inputs[0].material,'amt_release_product')
    c('The modeled RNA adapter ligation precedes RT',
      a.steps['rt'].inputs[0].material,'amt_library_entry_product')
    c('Matched archive describes two acquired mates',
      a.sequencing['amt_library_submitted'].acquired_roles,('Read 1','Read 2'))
    c.report()
if __name__=='__main__':selftest()
