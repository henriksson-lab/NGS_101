"""Protocol-owned source-qualified incomplete molecular graph."""
from copy import deepcopy
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, revcomp,
                      feature, panel, workflow_from_protocol_graph, workflow_panel)
from protocol_graph import (AnnotationSlot, DetailView, ProtocolGraph, SourceClaim, SourceCoverage, SourceDiscrepancy, MaterialKind as K,
                            DepositedReadLayout, InputRole as R, StepKind as S, SourceItem, SequencingPlan)
from protocol_views import render_annotations
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry

def clean(g,key,x,label,*, drawing=None, kind=K.MOLECULAR, chemical_state=None):
    condition=g.input(key+'_condition',label,K.CONDITION)
    kept=g.product(key+'_kept','Source recovered preparation; exact carryover unquantified',kind,state=drawing,
                   chemical_state=chemical_state)
    rest=g.product(key+'_rest','Actual physically separated workup fractions; no perfect molecular partition inferred',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,rest));g.discard(rest,'Actual source workup separation.');return kept

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; precise geometry unassembled',catalyst=False,molecular=False,additional=(),product=None,reason='Source operation known; internal molecular geometry and remnant fates unassembled.'):
    stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else K.MOLECULAR if molecular else K.CONDITION)
    out=g.product(key+'_product',product or label+'; accompanying physical reaction remnants retained',K.MOLECULAR)
    ports=((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.STRUCTURAL if molecular else R.CONDITION))+tuple(additional)
    if molecular and kind in {S.CHEMICAL_CONVERSION,S.QUENCHING}:
        condition=g.input(key+'_conditions',label+'; source exposure, not an extra reagent dose',K.CONDITION);ports+=((condition,R.CONDITION),)
    g.react(key,label,kind,ports,(out,),reason=reason);return out

def oligo_scene(name,sequence,*,mod5='',mod3=''):
    sc=Scene();sc.strand(name,[Segment(name,sequence)],mod5=mod5,mod3=mod3);return sc


from protocol_graph import Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from circular import CircularizationGeometry, circularize_ssdna
from illumina import P5,P7
PAGE_FILE = 'mod-seq.html'
TITLE = 'Mod-seq — RNA structure probing library'
SOURCE='Talkish et al.2014 DOI10.1261/rna.042218.113 publishedPMC3988572 Methods98–116/Fig1; official2019corrigendum DOI10.1261/rna.072405.119 primary publisher indexed text inspected, local XML retrievalHTTP500.'
ORIGINAL_REVERSE_ARM='TGTACTGGAGTTCAGACGTGTGCTCTTCCG'
CORRECTED_REVERSE_ARM='GTGACTGGAGTTCAGACGTGTGCTCTTCCG'
WT_DMS_READS = DepositedReadLayout('SRR955864', (('Read 1', 50),),
                                   'https://www.ncbi.nlm.nih.gov/sra/SRR955864')
WT_CONTROL_READS = DepositedReadLayout('SRR955862', (('Read 1', 50),),
                                       'https://www.ncbi.nlm.nih.gov/sra/SRR955862')
CORRECTION=('Official 2019 corrigendum (DOI 10.1261/rna.072405.119) changes the reverse PCR arm from '
            'TGTACTGG… to GTGACTGG…; the model uses the corrected value. The PMC3988572 archive copy retains '
            'the original arm; the corrected publisher PDF (user-supplied 2026-12-20) prints the corrected arm '
            'and carries the corrigendum page.')
@dataclass(frozen=True)
class NucleotideBlock:
    name:str
    sequence:str
    def __post_init__(self):
        if not self.name or not self.sequence or set(self.sequence)-set('ACGT'):raise ValueError('named exact DNAblock required')
@dataclass(frozen=True)
class CarbonSpacer:
    name:str
    code:str='SpC18'
    def __post_init__(self):
        if not self.name or self.code!='SpC18':raise ValueError('source C18 node required')
@dataclass(frozen=True)
class RNAOriginCopy:
    name:str='cdna'
    origin:str='source RNA-derived DNA extension; selected stop/runoff endpoint unassigned'
@dataclass(frozen=True)
class Backbone:
    nodes:tuple
    circular:bool=False
    def __post_init__(self):
        if not isinstance(self.nodes,tuple) or not self.nodes or not all(isinstance(n,(NucleotideBlock,CarbonSpacer,RNAOriginCopy)) for n in self.nodes) or len({n.name for n in self.nodes})!=len(self.nodes):raise ValueError('ordered unique nucleotide/spacer/copy nodes required')
    def extend(self):
        if self.circular or any(isinstance(n,RNAOriginCopy) for n in self.nodes):raise ValueError('source primer must be linear before RT extension')
        return replace(self,nodes=self.nodes+(RNAOriginCopy(),))
    def close(self):
        if self.circular or not isinstance(self.nodes[-1],RNAOriginCopy):raise ValueError('closure needs extended source linear5phosphateDNA/3OH class')
        return replace(self,circular=True)
    def sequence(self):
        if any(not isinstance(n,NucleotideBlock) for n in self.nodes):raise ValueError('cannot flatten a C18 backbone into DNA sequence')
        return ''.join(n.sequence for n in self.nodes)
    def scene(self):
        sc=Scene();sc.strand('backbone',[Segment(n.name,n.sequence) if isinstance(n,NucleotideBlock) else Segment(n.name,'[C18 non-nucleotide linker]' if isinstance(n,CarbonSpacer) else '['+n.origin+']',placeholder=True) for n in self.nodes],mod5='' if self.circular else 'phosphate',label='source circle opened for display' if self.circular else 'source primer/cDNA');return sc

def rt_primer():return Backbone((NucleotideBlock('five','AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGC'),CarbonSpacer('spacer1'),NucleotideBlock('middle','CACTCA'),CarbonSpacer('spacer2'),NucleotideBlock('three','TTCAGACGTGTGCTCTTCCGATCTATTGATGGTGCCTACAG')))
@dataclass(frozen=True)
class MixedLinker:
    dna:str='ATCGT'
    rna:str='AGGCACCUGAAA'
    def __post_init__(self):
        if set(self.dna)-set('ACGT') or set(self.rna)-set('ACGU'):raise ValueError('source linker sugar blocks required')
    def scene(self):
        sc=Scene();sc.strand('five_linker',[Segment('DNA',self.dna),Segment('RNA',self.rna,note='source lower-caseaggcaccugaaa is RNA')],label='5prime EndAcceptor17.93R: ATCGTaggcaccugaaa');return sc
    def capture_probe(self):return revcomp((self.dna+self.rna).replace('U','T'))
@dataclass(frozen=True)
class RTMixture:
    dna:Backbone
    def scene(self):
        sc=self.dna.scene();sc.strand('original_rna',[Segment('retained_rna','[modified/end-ligated RNA templates still present before NaOH]',placeholder=True)]);sc.strand('companions',[Segment('carryover','[unextended primers/reagents/remnants]',placeholder=True)]);return sc

THREE_LINKER = "CTGTAGGCACCATCAAT"


def rt_linker_contact():
    """Local source-stated priming site on the ligated 3′ cloning linker."""
    sequence = rt_primer().nodes[-1].sequence
    flank, contact = sequence[:-len(THREE_LINKER)], sequence[-len(THREE_LINKER):]
    scene = Scene()
    linker = Segment('ligated 3′ cloning linker', THREE_LINKER)
    site = Segment('RT primer 3′ contact', contact)
    scene.strand('linker', (linker,), mod3='NH2')
    scene.anneal('rt', (Segment('adjacent 3′ DNA block', flank), site), to='linker',
                 pair=(site.name, linker.name))
    return scene


def edited_rna(*, three_ligated=False, five_ligated=False):
    sc = Scene()
    body = Segment("RNA fragment", "[modified RNA with variable ends]", placeholder=True)
    parts = [body]
    if three_ligated:
        parts.append(Segment("3′ DNA linker", THREE_LINKER))
    if five_ligated:
        mixed = MixedLinker()
        parts[:0] = [Segment("5′ linker DNA", mixed.dna), Segment("5′ linker RNA", mixed.rna)]
    sc.strand("selected RNA", parts, mod5="" if five_ligated else "phosphate",
              mod3="NH2" if three_ligated else "OH", label="representative selected RNA")
    if three_ligated:
        sc.junction("selected RNA", "RNA fragment", "3′ DNA linker")
    if five_ligated:
        sc.junction("selected RNA", "5′ linker RNA", "RNA fragment")
    return sc


def named_ligation(retained, *, to_five_prime=False):
    substrate = deepcopy(retained)
    substrate.ligation_end("selected RNA", "RNA fragment", kind="single-strand",
                          polarity="5-prime" if to_five_prime else "3-prime", owner="substrate")
    if to_five_prime:
        donor = MixedLinker().scene()
        donor.ligation_end("five_linker", "RNA", kind="single-strand", polarity="3-prime")
        statement = "The source mixed linker supplies the terminal RNA 3′ hydroxyl. The prepared target supplies the 5′ phosphate."
    else:
        donor = oligo_scene("three linker", THREE_LINKER, mod5="rApp", mod3="NH2")
        donor.ligation_end("three linker", "three linker", kind="single-strand", polarity="5-prime")
        statement = "The target RNA 3′ hydroxyl joins the preadenylated DNA linker. The linker retains its 3′ amino block."
    return AdapterLigationGeometry.known("single-strand", substrate, donor, statement=statement)

def probe_capture_scene():
    sc = edited_rna(three_ligated=True, five_ligated=True)
    mixed = MixedLinker()
    probe = mixed.capture_probe()
    sc.anneal("capture probe", [
        Segment("complement of linker RNA", probe[:-len(mixed.dna)]),
        Segment("complement of linker DNA", probe[-len(mixed.dna):]),
    ], to="selected RNA", pair=("complement of linker DNA", "5′ linker DNA"),
       label="source capture probe", mod3="Biotin-TEG")
    return sc

def depletion_contact():
    """Local probe duplex on a circular cDNA copy that reached the 5′ RNA linker."""
    probe = Segment('5′ linker depletion probe', DEPLETION_PROBE)
    copied_linker = Segment('DNA copy of the complete 5′ linker', MixedLinker().capture_probe())
    scene = Scene()
    scene.strand('runoff_cDNA', [
        Segment('Upstream cDNA', '[copied RNA]', placeholder=True),
        copied_linker,
    ], label='Local window of a circular cDNA containing the copied 5′ linker')
    scene.anneal('depletion_probe', [probe], to='runoff_cDNA',
                 pair=(probe.name, copied_linker.name), mod5='Biotin-TEG',
                 label='5′-biotinylated probe supplied for subtraction')
    return scene


DEPLETION_PROBE = 'ATCGTAGGCACCTGAAA'


def reverse_primer():
    sc=Scene();sc.strand('corrected_reverse',[Segment('p7',P7),Segment('sampleindex','N'*6,placeholder=True,feature=feature('modseq.sample_index','sample_index','unknown')),Segment('correctedarm',CORRECTED_REVERSE_ARM)],label='corrected2019 reversePCR family; study index unassigned');return sc
SOURCE_OLIGO_EXCEPTIONS={'reverse':CORRECTION+' No claim of absence; local main archived pre-correction value.'}

def copied_circle_path(circle, forward, reverse):
    """Follow one selected first PCR copy from the forward site to the next C18 spacer."""
    parts = circle.linear.segments
    before_first_spacer = (part for part in parts if part.name == 'five')
    after_last_spacer = (part for part in parts if part.name in {'three', 'cdna'})
    around_closure = Construct((*after_last_spacer, *before_first_spacer),
                               name='Copyable circle path across the closure')
    first_copy = PrimerExtension(
        around_closure, forward, 20,
        'The forward copy crosses the circle closure and can reach the last DNA block.').product()
    return PrimerExtension(first_copy, reverse, 20,
                           'The corrected reverse primer contacts the selected first copy.')


def graph_for_control(control='dms'):
    if control not in {'dms','none','stop'}:raise ValueError('source DMS/noDMS/postquenchDMScontrol required')
    g=ProtocolGraph('Mod-seq — '+control,authority=SOURCE,representation='published_instance')
    x=g.input('cells','Source WT orrpl26-deletion yeast population',K.BIOLOGICAL,primary=True)
    if control=='dms':x=op(g,'probe',x,'Source100mMDMS30°C2min',S.CHEMICAL_CONVERSION,reagent='Actual DMS/ethanol molecular contribution',molecular=True,product='RNA/cell material with chemically methylated RNA classes; stop probabilities/site occupancy not predicted')
    x=op(g,'quench',x,'Source ice and0.6Mbeta-mercaptoethanol/isoamylalcohol quench',S.QUENCHING,reagent='Actual source molecular quenching solution',molecular=True)
    if control=='stop':x=op(g,'postquench_dms',x,'Source STOPcontrol receivesDMS only after quencher addition',S.CHEMICAL_CONVERSION,reagent='Actual sourceDMS afterquencher; no assumed zero residual reaction',molecular=True)
    harvest_source = 'Published Mod-seq Materials and Methods, DMS probing (PMC3988572, line 98)'
    extraction_source = harvest_source + '; Horsey et al. 2004, Analysis of RNA, p. 823'
    x = clean(g, 'harvest', x, 'Pellet yeast cells, wash with cold β-mercaptoethanol and repellet')
    phenol = g.input('rna_extract_phenol', 'Source phenol extraction reagent', K.MOLECULAR,
                     source=extraction_source)
    phase_separation = g.input('rna_extract_phase_separation', 'Recover the RNA-containing phase',
                               K.CONDITION, source=extraction_source)
    aqueous = g.product('phenol_extracted_rna', 'RNA-containing fraction from the washed cell pellet',
                        K.MOLECULAR)
    other = g.product('phenol_other_fractions', 'Physically separated phenol extraction fractions',
                      K.MOLECULAR)
    g.react('extract_yeast_rna', 'Extract total RNA from the washed cell pellet',
            S.EXTRACTION, ((x, R.TEMPLATE), (phenol, R.STRUCTURAL),
                           (phase_separation, R.CONDITION)), (aqueous, other),
            changes_molecule=False, source=extraction_source)
    g.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED,
                             'The study does not assign individual fractions or their later fates.'))
    x = clean(g, 'rna_recovery', aqueous, 'Ethanol-precipitate the extracted RNA and recover it in RNase-free water')
    g.declare_reviewed_scope((phenol.id, phase_separation.id, 'extract_yeast_rna', 'rna_recovery'),
                             extraction_source)
    x=op(g,'fragment',x,'Source3µgtotalRNA AmbionFragmentationReagents70°C3min',S.FRAGMENTATION,reagent='source historicalfragmentation reagents')
    x=clean(g,'fragment_cleanup',x,'SourceZymoRNAclean>17ntprotocol')
    inhibitor=g.input('end_rnase_inhibitor','Actual20U SUPERase-In in first PNK reaction',K.MOLECULAR)
    x=op(g,'dephosphorylate',x,'SourceT4PNK37°C1h phosphatase reaction for fragmentedRNA2prime/3primecyclicphosphates',S.DEPHOSPHORYLATION,catalyst=True,reagent='Actual initial15U T4PNK dose; fullenddistribution unassembled',additional=((inhibitor,R.STRUCTURAL),))
    atp=g.input('end_atp','Actual ATP addition to1mM for second PNK stage',K.MOLECULAR)
    supplement=g.input('end_supplement','Actual12.5uLwater and2uL10xPNKbuffer additions; stock packaging unassigned',K.MOLECULAR)
    x=op(g,'phosphorylate',x,'SourceT4PNK/ATP1mM37°C1h5primephosphorylation',S.PHOSPHORYLATION,catalyst=True,reagent='Actual second15U T4PNK dose; first enzyme remains in preparation',additional=((atp,R.STRUCTURAL),(supplement,R.STRUCTURAL)))
    x=clean(g,'end_cleanup',x,'SourceZymoRNAclean column',drawing=edited_rna())
    a=g.input('three_adapter','Source universalmiRNA linker5-rAppCTGTAGGCACCATCAAT-NH2-3; NH2block not an extra nucleotide',K.ADAPTER,state=oligo_scene('three_adapter',THREE_LINKER,mod5='rApp',mod3='NH2'))
    heat=g.input('lig3_heat','Source RNA+3prime linker80C2min thenice',K.CONDITION)
    warmed=g.product('lig3_heated_rna','Same source RNA preparation after copresent linker heating',
                     K.MOLECULAR,state=x.state)
    heated_adapter=g.product('lig3_heated_adapter','Same copresent3prime linker after heating; not a fresh addition',K.ADAPTER,state=a.state)
    g.react('lig3_coheat','Source heats RNA and3prime linker together',S.THERMAL_TREATMENT,((x,R.TEMPLATE),(a,R.STRUCTURAL),(heat,R.CONDITION)),(warmed,heated_adapter))
    ligation_source = 'Published Mod-seq library preparation, PMC3988572 JATS lines 106–108'
    cat = g.input('rnl2', 'Truncated T4 RNA ligase 2', K.CATALYST, source=ligation_source)
    lig3_conditions = g.input('lig3_conditions', 'Source PEG, DMSO and T4 RNA ligase reaction buffer',
                              K.CONDITION, source=ligation_source)
    lig3_inhibitor = g.input('lig3_inhibitor', 'SUPERase-In for the 3′ linker reaction',
                             K.MOLECULAR, source=ligation_source)
    y = g.product('lig3_mix', '3′ adapter-ligated RNA and possible reaction companions',
                  K.MOLECULAR, state=edited_rna(three_ligated=True))
    g.react('lig3', 'Attach the 3′ cloning linker after heating and cooling',
            S.LIGATION, ((warmed,R.TEMPLATE),(heated_adapter,R.STRUCTURAL),(cat,R.CATALYST),
                         (lig3_conditions,R.CONDITION),(lig3_inhibitor,R.STRUCTURAL)),
            (y,), geometry=named_ligation(warmed.state), source=ligation_source)
    x=clean(g,'lig3_clean',y,'SourceZymo>200ntprotocol',drawing=y.state)
    a=g.input('five_adapter','Source mixed-sugar5primeEndAcceptor17.93R',K.ADAPTER,state=MixedLinker().scene(),chemical_state=MixedLinker())
    heat=g.input('lig5_heat','Source5prime linker alone70C2min thenice, before RNA addition',K.CONDITION)
    heated_adapter=g.product('lig5_heated_adapter','Same source mixed-sugar linker after separate heating',K.ADAPTER,state=a.state,chemical_state=a.chemical_state)
    g.react('lig5_linker_heat','Source heats5prime linker separately',S.THERMAL_TREATMENT,((a,R.TEMPLATE),(heat,R.CONDITION)),(heated_adapter,))
    cat = g.input('rnl1', 'T4 RNA ligase 1', K.CATALYST, source=ligation_source)
    lig5_conditions = g.input('lig5_conditions', 'Source DMSO and Quick Ligase Buffer',
                              K.CONDITION, source=ligation_source)
    lig5_inhibitor = g.input('lig5_inhibitor', 'SUPERase-In for the 5′ linker reaction',
                             K.MOLECULAR, source=ligation_source)
    y = g.product('lig5_mix', '5′ linker-bearing RNA and possible reaction companions',
                  K.MOLECULAR, state=edited_rna(three_ligated=True,five_ligated=True))
    g.react('lig5', 'Attach the separately heated 5′ linker',
            S.LIGATION, ((x,R.TEMPLATE),(heated_adapter,R.STRUCTURAL),(cat,R.CATALYST),
                         (lig5_conditions,R.CONDITION),(lig5_inhibitor,R.STRUCTURAL)),
            (y,), geometry=named_ligation(x.state,to_five_prime=True), source=ligation_source)
    g.declare_reviewed_scope((lig3_conditions.id, lig3_inhibitor.id,
                             lig5_conditions.id, lig5_inhibitor.id), ligation_source)
    x=clean(g,'lig5_clean',y,'SourceZymo>200ntprotocol',drawing=y.state)
    probe=g.input('rna_capture_probe','Source5-TTTCAGGTGCCTACGAT-3-BiotinTEG',K.OLIGO,state=oligo_scene('rna_probe',MixedLinker().capture_probe(),mod3='Biotin-TEG'))
    anneal=g.input('rna_probe_conditions','Source RNA+0.67uMprobe90C90sec in1.3xSSC then37C→RT3C/min',K.CONDITION)
    hybrid=g.product('rna_probe_mixture','Source RNA/probe annealing mixture, with unbound/nonspecific classes unassigned',K.MOLECULAR,state=probe_capture_scene())
    g.react('rna_probe_anneal','Source copresent RNA/probe denaturation and cooling',S.HYBRIDIZATION,((x,R.TEMPLATE),(probe,R.STRUCTURAL),(anneal,R.CONDITION)),(hybrid,))
    bead=g.input('capture_beads','Source streptavidinMyOneC1beads',K.SELECTION)
    bound=g.product('rna_bound','5linker-enriched RNA/bead/probe population, not perfectspecificity',K.MOLECULAR,state=hybrid.state);unbound=g.product('rna_unbound','Separatedcaptureflowthrough; exact composition/fateunassembled',K.MOLECULAR)
    g.react('rna_capture','Source streptavidin capture of actual RNA/probe mixture',S.AFFINITY_CAPTURE,((hybrid,R.TEMPLATE),(bead,R.SELECTION)),(bound,unbound));g.mark_terminal(Terminal(unbound.id,Disposition.UNRESOLVED,'Actual removed capturefraction, no downstreamfate inferred.'))
    x=g.product('rna_eluted','Source80°C2minTEmagnet-recovered RNA-supernatant',K.MOLECULAR,state=edited_rna(three_ligated=True,five_ligated=True));beads=g.product('elution_beads','Separatedbead/probe/retainedRNAcompanion, dispositionunassembled',K.MOLECULAR)
    condition=g.input('elution','SourceTE/80°C2min/immediatemagnet',K.CONDITION);g.react('rna_elute','Source thermalRNAelution and magnetseparation',S.CLEANUP,((bound,R.TEMPLATE),(condition,R.CONDITION)),(x,beads));g.mark_terminal(Terminal(beads.id,Disposition.UNRESOLVED,'No perfect release or beadfate inferred.'))
    p=g.input('rt_primer','Source5phosphateDNAprimer withtwoC18nodes; specificBrar2012component cited',K.OLIGO,state=rt_primer().scene(),chemical_state=rt_primer());rt=g.input('ssii','SourceSuperScriptII50°C',K.CATALYST)
    mix=RTMixture(rt_primer().extend());y=g.product('rt_mix','Actual RTmixture retaining RNA and spacer-containing cDNA class',K.MOLECULAR,state=mix.scene(),chemical_state=mix)
    g.react('rt','Source reverse transcription',S.REVERSE_TRANSCRIPTION,((x,R.TEMPLATE),(p,R.STRUCTURAL),(rt,R.CATALYST)),(y,))
    source = 'Published Mod-seq Methods, reverse transcription and size selection, JATS line 112.'
    naoh = g.input('rna_hydrolysis_naoh', 'Sodium hydroxide for RNA hydrolysis', K.CONDITION,
                   source=source)
    heat = g.input('rna_hydrolysis_heat', 'Published thermal incubation for RNA hydrolysis',
                   K.CONDITION, source=source)
    post_hydrolysis = mix.dna.scene()
    post_hydrolysis.strand('hydrolysis_products', [
        Segment('RNA hydrolysis products', '[RNA-derived fragments; exact composition unassigned]',
                placeholder=True)])
    x = g.product('hydrolyze_product', 'Spacer-bearing cDNA and RNA hydrolysis products',
                  K.MOLECULAR, state=post_hydrolysis, chemical_state=mix.dna)
    g.react('hydrolyze', 'Hydrolyse RNA templates before cDNA precipitation',
            S.CHEMICAL_CONVERSION, ((y, R.TEMPLATE), (naoh, R.CONDITION), (heat, R.CONDITION)),
            (x,), source=source)
    g.declare_reviewed_scope(('hydrolyze', naoh.id, heat.id), source)
    x = clean(g, 'cdna_precipitate', x, 'Ethanol-precipitate cDNA and resuspend in 10 µL TE',
              drawing=mix.dna.scene())
    gel = g.input('cdna_size_gel', '8% denaturing urea gel', K.SELECTION, source=source)
    selected = g.product('cdna_size_slice', 'Gel fraction containing the 150–330 bp targets',
                         K.MOLECULAR, state=x.state)
    excluded = g.product('cdna_size_excluded', 'Material outside the retained gel interval',
                         K.WASTE)
    g.react('cdna_size_select', 'Select cDNA in the reported 150–330 bp size range',
            S.SELECTION, ((x, R.TEMPLATE), (gel, R.SELECTION)), (selected, excluded),
            changes_molecule=False, source=source)
    g.discard(excluded, 'Gel material outside the retained interval.')
    x = clean(g, 'cdna_size', selected, 'Extract the selected cDNA and resuspend in 15 µL TE',
              drawing=selected.state)
    cat = g.input('circligase', 'Source CircLigase 100 U at 60 °C for 1.5 h', K.CATALYST)
    circle = rt_primer().extend().close()
    circular_backbone = Construct(circle.scene().strands['backbone'].segs,
                                  name='Closed DNA with two C18 spacers')
    closed_view = circularize_ssdna(circular_backbone, five_prime_phosphate=True)
    y = g.product('cdna_circle', 'Selected circular cDNA with C18 spacers and possible unclosed material',
                  K.MOLECULAR, state=closed_view, chemical_state=circle)
    g.react('circularize','SourcecDNAcircularization',S.CIRCULARIZATION,((x,R.TEMPLATE),(cat,R.CATALYST)),(y,),geometry=CircularizationGeometry.known('single-strand intramolecular ligation',statement='SourceMethods114; exactpriming/spacertraversalPCRpath unassembled.'))
    depletion_source = 'Talkish et al., published Methods, cDNA circularization and subtraction'
    probe = g.input('cdna_depletion_probe', 'Published 5′-biotinylated DNA depletion probe',
                    K.OLIGO, state=oligo_scene('cdna_probe', DEPLETION_PROBE, mod5='Biotin-TEG'),
                    source=depletion_source)
    annealed = g.product('cdna_depletion_hybrids',
                         'Circular cDNA and probe mixture with a selected full-runoff duplex',
                         K.MOLECULAR, state=depletion_contact())
    g.react('cdna_depletion_anneal', 'Anneal the biotinylated probe to copied 5′ linker sites',
            S.HYBRIDIZATION, ((y, R.TEMPLATE), (probe, R.STRUCTURAL)),
            (annealed,), source=depletion_source)
    bead = g.input('depletion_beads', 'Dynabeads MyOne C1 streptavidin beads', K.SELECTION,
                   source=depletion_source)
    kept = g.product('depleted_cdna', 'Remaining cDNA enriched against 5′ linker-complete copies',
                     K.MOLECULAR, state=y.state, chemical_state=circle)
    bound = g.product('depletion_bound', 'Removed bead fraction with captured probe and cDNA',
                      K.WASTE, state=annealed.state)
    g.react('subtractive', 'Remove bead-bound probe complexes by streptavidin capture',
            S.AFFINITY_CAPTURE, ((annealed, R.TEMPLATE), (bead, R.SELECTION)),
            (kept, bound), source=depletion_source)
    g.discard(bound, 'The physically separated bead fraction leaves the library preparation.')
    x=clean(g,'depletion_recover',kept,'Sourceethanolprecipitation ofremainingcDNA',
            drawing=kept.state, chemical_state=kept.chemical_state)
    pcr_input=g.product('pcr_input','1 µL of source circular cDNA preparation',K.MOLECULAR,state=x.state,
                        chemical_state=x.chemical_state)
    remainder = g.product('pcr_remainder', 'Untransferred circular cDNA preparation',
                          K.MOLECULAR, state=x.state, chemical_state=x.chemical_state)
    g.react('allocate_pcr', 'Take a 1 µL circular cDNA aliquot for PCR', S.SPLIT,
            ((x, R.TEMPLATE),), (pcr_input, remainder), changes_molecule=False,
            source='Talkish et al. published PMC3988572 Methods, lines 114–116')
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'Outside the selected PCR aliquot.'))
    forward = Construct((Segment('Source P5 forward PCR primer', P5),),
                        name='Universal forward PCR primer')
    f=g.input('forward','SourceP5forwardPCRprimer',K.OLIGO,state=oligo_scene('forward',P5),
              chemical_state=forward)
    r=g.input('reverse','Corrected2019 reversePCRfamily; exactsampleindexunassigned. '+CORRECTION,K.OLIGO,state=reverse_primer())
    pcr_source = ('Talkish et al. Methods, with published 2019 primer correction; '
                  'Finnzymes F-530 Phusion guide, reference stock format')
    poly = g.input('phusion', 'Source Finnzymes Phusion DNA polymerase', K.CATALYST,
                   source=pcr_source)
    dntps = g.input('pcr_dntps', 'Separate study dNTP mix', K.MOLECULAR, source=pcr_source)
    buffer = g.input('pcr_buffer', 'Separate Phusion HF buffer', K.CONDITION, source=pcr_source)
    reverse = Construct(r.state.strands['corrected_reverse'].segs, name='Corrected indexed primer')
    reverse_contact = copied_circle_path(pcr_input.state, forward, reverse)
    daughter = reverse_contact.product()
    duplex = Scene.duplex(
        tuple(Segment('RNA-derived DNA interval', 'N' * 16, placeholder=True,
                      note='Schematic span. The number of copied nucleotides is unassigned.')
              if part.is_role_token() else part for part in daughter),
        label='INFERRED — selected indexed duplex without C18 spacers')
    amp=g.product('amp','PCR products and original spacer-containing templates',K.MOLECULAR,
                  state=duplex)
    g.react('pcr','Amplify with the corrected reverse-primer family',S.PCR,
            ((pcr_input,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(poly,R.CATALYST),
             (dntps,R.STRUCTURAL),(buffer,R.CONDITION)),(amp,), source=pcr_source,
            geometry=StrandPCRGeometry(
                pcr_input.state, (PCRStrandContact('circle', f.id, forward, 20),),
                'The universal forward primer binds the first DNA block of the selected closed cDNA. '
                'The C18 spacers remain non-nucleotide segments. The reverse primer requires a '
                'first copy reaching its contact; the full amplicon remains unresolved.'))
    g.annotate(DetailView(
        'pcr', 'INFERRED — indexed reverse-primer contact on a first copy',
        'The cited Ingolia, Brar et al. protocol uses the same spacer-bearing RT primer and corrected PCR arms. '
        'Forward copying proceeds around the circular closure toward this contact without needing to cross '
        'a C18 spacer. The model leaves the exact first-copy endpoint and complete amplicon open.',
        state=reverse_contact))
    purified=clean(g,'final_cleanup',amp,'Purify amplified library on MinElute',kind=K.LIBRARY,
                   drawing=amp.state)
    g.declare_reviewed_scope((
        'circligase', 'circularize', 'cdna_depletion_probe', 'cdna_depletion_anneal',
        'depletion_beads', 'subtractive', 'depletion_recover_condition', 'depletion_recover',
    ), depletion_source)
    g.declare_reviewed_scope(('allocate_pcr', 'forward', 'reverse', 'phusion',
                              'pcr_dntps', 'pcr_buffer', 'pcr'), pcr_source)
    acquisition_source = 'Talkish et al. 2014, Methods, PMC3988572 JATS line 116'
    g.declare_reviewed_scope(('final_cleanup_condition', 'final_cleanup'), acquisition_source)
    x=g.product('sequencing_contribution','Purified library contribution to the source pool',
                K.LIBRARY,state=purified.state)
    qc=g.product('tapestation_qc','TapeStation analytical material',K.QC,state=purified.state)
    g.react('allocate_library_qc','Reserve library material for TapeStation',S.SPLIT,
            ((purified,R.TEMPLATE),),(x,qc),changes_molecule=False,source=acquisition_source)
    tapestation=g.input('tapestation','Agilent 2200 TapeStation',K.CONDITION,source=acquisition_source)
    assessed = g.product('assessed_library_qc', 'Assayed library aliquot', K.QC, state=qc.state)
    report = g.product('library_qc_report', 'Library quality and quantity assessment', K.QC)
    g.react('assess_library_qc', 'Assess and quantify the analytical library material', S.GENERIC,
            ((qc, R.TEMPLATE), (tapestation, R.CONDITION)), (assessed, report),
            changes_molecule=False, source=acquisition_source)
    g.mark_terminal(Terminal(assessed.id, Disposition.QC, 'Outside the sequenced contribution.'))
    g.mark_terminal(Terminal(report.id, Disposition.QC, 'TapeStation measurement.'))
    other_libraries=g.input('other_libraries','Other prepared library contributions; pool membership unresolved',
                            K.MOLECULAR,source=acquisition_source)
    pool=g.product('library_pool','Physical pool of prepared sequencing libraries',K.LIBRARY,state=x.state)
    g.react('pool_libraries','Combine the retained production libraries',S.POOL,
            ((x,R.TEMPLATE),(other_libraries,R.TEMPLATE)),(pool,),
            changes_molecule=False,source=acquisition_source)
    hiseq=g.input('hiseq','Illumina HiSeq 2000',K.CONDITION,source=acquisition_source)
    loaded=g.product('loaded_library_pool','Production pool presented for acquisition',
                     K.LIBRARY,state=pool.state)
    g.react('load_pool','Present the production pool for sequencing',S.GENERIC,
            ((pool,R.TEMPLATE),(hiseq,R.CONDITION)),(loaded,),
            changes_molecule=False,source=acquisition_source)
    g.declare_reviewed_scope(('allocate_library_qc','tapestation','assess_library_qc','other_libraries',
                              'pool_libraries','hiseq','load_pool',loaded.id),acquisition_source)
    archived = ({'dms': (WT_DMS_READS,), 'none': (WT_CONTROL_READS,)}.get(control, ()))
    # Standard vendor chemistry (user decision 2026-12-20): the circularized RT primer
    # supplies the complete TruSeq Read 1 site next to the RT stop, so the standard
    # HiSeq Read 1 primer is drawn as inferred.
    import seqprimers as sp
    library = Construct(loaded.state.strands['top'].segs, name='Selected indexed Mod-seq copy')
    read1 = sp.TRUSEQ['R1']
    if sp.locate(library, read1, n=9, min_anneal=len(read1.seq)) is None:
        raise ValueError('standard Read 1 no longer lands on the selected Mod-seq copy')
    g.sequence(loaded, SequencingPlan(
        library=library, primers=(read1,), acquired_roles=('Read 1',),
        read_uses={'Read 1': 'include'}, deposited_reads=archived,
        limitation='The published Methods identify HiSeq 2000 but give no cycle count; the matched '
                   'runs store one fixed 50-base read. The standard Read 1 primer is inferred from the '
                   'TruSeq Read 1 site that the RT primer places next to the RT stop. Whether the '
                   'six-base sample barcode was read as a separate index read is not reported.'))
    g.declare_reviewed_scope(('end_rnase_inhibitor','dephosphorylate_reagent','dephosphorylate','end_atp','end_supplement','phosphorylate_reagent','phosphorylate','three_adapter','lig3_heat','lig3_coheat','rnl2','lig3','five_adapter','lig5_heat','lig5_linker_heat','rnl1','lig5','rna_capture_probe','rna_probe_conditions','rna_probe_anneal','capture_beads','rna_capture'),'Published archived main PMC3988572 Methods106–112. Literal inspected end-preparation, heating and capture scope only; whole junctions and historical/predecessor obligations not fulfilled.')
    g.declare_reviewed_scope((
        'cells', 'quench', 'quench_reagent', 'quench_conditions', 'harvest', 'harvest_condition',
        'rna_recovery_condition',
    ), harvest_source)
    if control == 'dms':
        g.declare_reviewed_scope(('probe', 'probe_reagent', 'probe_conditions'), harvest_source)
    if control == 'stop':
        g.declare_reviewed_scope(('postquench_dms', 'postquench_dms_reagent', 'postquench_dms_conditions'),
                                 harvest_source)
    g.declare_reviewed_scope((
        'fragment', 'fragment_reagent', 'fragment_cleanup_condition', 'fragment_cleanup',
        'end_cleanup', 'end_cleanup_condition', 'lig3_clean', 'lig3_clean_condition',
        'lig5_clean', 'lig5_clean_condition', 'elution', 'rna_elute', 'ssii', 'rt_primer', 'rt',
        'cdna_precipitate', 'cdna_precipitate_condition', 'cdna_size_gel', 'cdna_size_select',
        'cdna_size_condition', 'cdna_size',
    ), 'Published Mod-seq Materials and Methods, Library preparation, PMC3988572 JATS lines 106–112; '
       'directly named reactions, recovery and RT steps with native kit details still open.')
    g.annotate(SourceDiscrepancy(
        'reverse', 'Reverse PCR primer arm corrected after publication',
        (SourceClaim('Talkish et al. 2014, Materials and Methods (PMC3988572 archive copy)',
                     'CAAGCAGAAGACGGCATACGAGAT-(6 nt barcode)-' + ORIGINAL_REVERSE_ARM),
         SourceClaim('Corrigendum, RNA 25:840–856 (2019), DOI 10.1261/rna.072405.119, and the corrected online article',
                     'CAAGCAGAAGACGGCATACGAGAT-(6 nt barcode)-' + CORRECTED_REVERSE_ARM)),
        'The model uses the corrected arm.',
        'The authors identify the original as a typographical error. The corrected arm matches the cited '
        'Ingolia et al. 2012 primer and the standard TruSeq index-read site.',
        'The six-base barcodes used for each sample are not printed.',
        slot=AnnotationSlot.INTRO))
    g.add_source_item(SourceItem('pending','Publisher supplemental package and unresolved historic kit chemistry',
        'Reviewed 2026-12-20. The user supplied the corrected publisher PDF with the corrigendum page and '
        'Supplemental Tables S1, S2 (replacement) and S3 (replacement); SuppFigLegends.docx was read earlier. '
        'S1 lists total, 5′-adapter and Mod-stop read counts per sample, matching the modelled read classes; '
        'S2 and S3 list DMS-dependent sites. None adds an oligo or reaction. The Mod-seeker python code is an '
        'analysis implementation whose read handling (cutadapt trimming, 5′-adapter read removal, untemplated '
        'base trimming) the published Data analysis section states; it is outside the library chemistry. '
        'CircLigase, Phusion and HiSeq 2000 Read 1 are standard vendor chemistry.'))
    g.cover_source_item(SourceCoverage('pending', 'modelled', 'loaded_library_pool'))
    return g

def protocol_graph():return graph_for_control()


def render_page():
    from page import head

    graph = protocol_graph()
    plan = graph.sequencing['loaded_library_pool']
    start = graph.materials['end_cleanup_kept']
    retained = Workflow(MolecularState(
        'End-prepared RNA fragments from the DMS-treated yeast sample',
        tuple(start.state.rows())), track_graph=False)
    for key, action, caption in (
        ('lig3_mix', 'Attach the fixed 3′ cloning linker',
         'The DNA linker provides the priming site for reverse transcription.'),
        ('lig5_mix', 'Mark the original RNA 5′ end',
         'A cDNA copy that reaches the fragment end can carry the mixed DNA/RNA linker sequence.'),
        ('rt_mix', 'Copy toward the RNA 5′ end',
         'The selected cDNA can stop before a DMS-adduct site. The stop position becomes a DNA '
         'endpoint, while the adduct remains on the original RNA.'),
        ('cdna_circle', 'Close the recovered cDNA into a circle',
         'After RNA removal and size selection, the cDNA end joins back to its phosphorylated '
         'primer end. Both C18 spacers remain part of the circle.'),
        ('depleted_cdna', 'Deplete circles carrying a copy of the RNA 5′ linker',
         'A capture probe removes some copies that ran to the fragment end. The retained circle '
         'can carry an internal RT stop.'),
        ('loaded_library_pool', 'Amplify the selected cDNA with a sample barcode',
         'The modeled copy crosses the circle closure and reaches the corrected reverse-primer '
         'site without crossing either C18 spacer. The duplex retains the RNA-derived interval.'),
    ):
        state = graph.materials[key].state
        retained.react(action, state.rows(), name=action, note=caption)

    from protocol_views import SequencingReadout
    complete = not graph.publication_problems()
    marker = ' data-protocol-complete="true"' if complete else ''
    return '\n'.join((
        head(TITLE), f'<main class="wrap"{marker}><h1>{TITLE}</h1>',
        '<p><a href="01_mod_seq.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p>Mod-seq maps RNA accessibility by comparing reverse-transcription stops in '
        'DMS-treated and untreated yeast samples. The view follows one DMS-treated wild-type '
        'yeast RNA fragment. The PCR view uses the reverse primer from the '
        '<a href="https://doi.org/10.1261/rna.072405.119">published correction</a>.</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From probed RNA to an indexed copy of its stop position</h2>',
        workflow_panel(retained),
        '<details><summary>Full yeast RNA and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'loaded_library_pool')), '</details>',
        '<details><summary>Library assessment before pooling</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'assessed_library_qc', stop_steps={'allocate_library_qc'}), reference=True),
        '</details>',
        '<details><summary>Reverse-primer contact on the inferred first copy</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        SequencingReadout(
            'loaded_library_pool',
            caption='INFERRED — selected indexed copy with the standard Read 1 primer',
            after_html=(
                '<p>Read 1 starts at the cDNA end. For a DMS stop, the analysis shifts the mapped '
                'start one nucleotide toward the RNA 5′ end to nominate the modified base. Reads that '
                'contain the 5′ linker come from copies that ran to the fragment end and are removed. '
                'The library carries a six-base sample barcode next to the reverse PCR primer.</p>'
                f'<p>The matched untreated wild-type replicate 1 is <a href="{WT_CONTROL_READS.source_url}">'
                f'{WT_CONTROL_READS.accession}</a>, which stores the same fixed 50-base Read 1.</p>'),
        ).render(graph),
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();link=MixedLinker();circle=rt_primer().extend().close()
    g=protocol_graph()
    c('3prime ligation carries the copresent heated adapter',g.producer_of(g.steps['lig3'].inputs[1].material).id,'lig3_coheat')
    c('Ligation inhibitors are two separately reported stock additions',
      tuple(g.steps[step].inputs[-1].material for step in ('lig3', 'lig5')),
      ('lig3_inhibitor', 'lig5_inhibitor'))
    c('5prime heating has only the adapter as molecular template',tuple(g.materials[p.material].kind for p in g.steps['lig5_linker_heat'].inputs if p.role is R.TEMPLATE),(K.ADAPTER,))
    c('Capture receives actual annealed RNA/probe mixture without a fresh probe dose',(g.producer_of(g.steps['rna_capture'].inputs[0].material).kind,any(p.role is R.STRUCTURAL for p in g.steps['rna_capture'].inputs)),(S.HYBRIDIZATION,False))
    c('mixedsugarRNAacceptor yields complementaryDNAcaptureprobe',link.capture_probe(),'TTTCAGGTGCCTACGAT')
    c('RNAcaptureprobe3biotin is distinct from cDNAdepletion5biotin',graph_for_control().materials['rna_capture_probe'].state.strands['rna_probe'].mod3,'Biotin-TEG')
    c('closure retains two actual non-nucleotideC18nodes',len([n for n in circle.nodes if isinstance(n,CarbonSpacer)]),2)
    try:circle.sequence();bad=False
    except ValueError:bad=True
    c('C18circle cannotbe erasedintoordinaryDNA',bad,True)
    c('postquenchDMScontrol differs fromnoDMS','postquench_dms' in graph_for_control('stop').steps and 'postquench_dms' not in graph_for_control('none').steps,True)
    c('physicalsubtraction removesboundfraction,notremaininglibrary',graph_for_control().steps['subtractive'].outputs,('depleted_cdna','depletion_bound'))
    c('originalandformalcorrectedPCRarms retaineddistinct',ORIGINAL_REVERSE_ARM!=CORRECTED_REVERSE_ARM,True)
    selected = g.materials['loaded_library_pool'].state.strands['top'].segs
    c('The selected indexed daughter contains the retained cDNA interval and no C18 spacer',
      (tuple(part.feature.id for part in selected if part.feature),
       any(part.name == 'RNA-derived DNA interval' for part in selected),
       any('spacer' in part.name for part in selected)),
      (('modseq.sample_index',), True, False))
    p=Source(sources_root()/'mod-seq__10.1261+rna.042218.113'/'rna.042218.113_PMC3988572.xml.txt','get_sources --slugs mod-seq__10.1261+rna.042218.113;publishedMethods108/112/116')
    if have(c,p,label='sourceoligomodificationguard'):
        text=p.path.read_text();c('source printsNH2block andmixedDNA/RNA5linker','rAppCTGTAGGCACCATCAAT–NH2' in text and 'ATCGTaggcaccugaaa' in text,True)
        c('source prints twoC18backbonenodes','(SpC18)-CACTCA-(SpC18)' in text,True)
    corrected=Source(sources_root()/'mod-seq__10.1261+rna.042218.113'/'user_modseq_RNA-2014-Talkish-713-20.pdf.txt','corrected publisher PDF with corrigendum')
    if have(c,corrected,label='corrected publisher PDF'):
        text=''.join(corrected.path.read_text().split())
        c('Corrected publisher Methods print the corrected reverse arm',CORRECTED_REVERSE_ARM in text,True)
    c('Supplement review leaves no publication hold',g.publication_problems(),[])
    c.report()
if __name__=='__main__':selftest()
