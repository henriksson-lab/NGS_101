"""CoLa-seq accepted-version preparation; real molecules stay source-qualified."""
from pathlib import Path
from dataclasses import replace
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from illumina import P5, P7
from protocol_graph import AnnotationSlot
from protocol_graph import SourceCoverage
from adapter_ligation import AdapterLigationGeometry
from circular import CircularizationGeometry, circularize_ssdna
from pcr import PCRStrandContact, StrandPCRGeometry
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            Disposition as D, Terminal, SourceItem, SequencingPlan)
from rna_lariat import RNALariatTopology

AUTHORITY = ('Accepted author manuscript NIHMS1854138/PMC10448999, DOI10.1016/j.molcel.2022.11.004; '
             'introduction72/workflow90–94/STARMethods216–230. Final publication equivalence unverified. '
             'Published Table S5 now supplies the library oligo inventory.')
UMI_LENGTH = 6
READ_LENGTH = 100


ADAPTER_BODY = 'AGATCGGAAGAGCACACGTCTGAA'
TABLE_S5 = 'https://ars.els-cdn.com/content/image/1-s2.0-S1097276522010668-mmc6.xlsx'
TABLE_S4 = 'https://ars.els-cdn.com/content/image/1-s2.0-S1097276522010668-mmc5.xlsx'
RT_5P = 'AGATCGGAAGAGCGTCGTGTA'
RT_3P = 'TTCAGACGTGTGCTC'
PCR_F = P5 + 'TCTTTCCCTACACGACGCTC'
PCR_R_ARM = 'GTGACTGGAGTTCAGACGTGTG'
TABLE_S4_DEPLETION_OLIGOS = (  # published Table S4 (mmc5.xlsx); every row ends /3BioTEG/
    ('U1', 'CCACAAATTATGCAGTCGAGTTTCCCACATTTG'),
    ('U1', 'CCACAAATTATGCAGTCGAGTTTCCCACATTTG'),
    ('U4', 'CAGTCTCCGTAGAGACTGTCAAAAATTGCCAATGC'),
    ('U3', 'GAGAGAAGAACGATCATCAATGGCTGACGGCAGTT'),
    ('U3', 'TCAGGAGAAAACGCTACCTCTCTTCCTCG'),
    ('U3', 'AACGATCATCAATGGCTGACGGCAGTTGCA'),
    ('U3', 'GAGAGAAGAACGATCATCAATGGCTGACGGCAGTT'),
    ('U3', 'TCAGGAGAAAACGCTACCTCTCTTCCTCG'),
    ('snora61', 'CAAGACCAGTGTTCAGATCCGATGGGAAAGGGATC'),
    ('snora61', 'AACATTTAGGCCAGCTTCACTATTACTTTT'),
    ('snora48', 'AAGCTGGGATGAACAAGGAGTTGCTTTGTC'),
    ('snora73A/B', 'ACGAGGCCCAGCTTTATTTCCAACGTTGTG'),
    ('snora73A/B', 'GAAAGGGACTGTACATCATGGGGCAGAGCC'),
    ('snora71B', 'ATTGATTCCTCTCCCTGCACTATCAATGACCAGGG'),
    ('snora71B', 'GTTTGGAAGGGATAGGAGTGGACCCTTCAAACACG'),
    ('snord17', 'TAGAACAGGAACTGAGGCTTGGAAGAAGGTCAGTG'),
    ('U2', 'ACGTATCAGATATTAAACTGATAAGAACAGATACTACACTTG'),
    ('U2', 'ATACCAGGTCGATGCGTGGAGTGGA'),
    ('U5', 'CTCTCCACGGAAATCTTTAGTAAAAGGCGAAAGA'),
    ('scaRNA2', 'CCAGGCCGCTCTCCCTCCCTAAAAC'),
    ('RMRP', 'GGGAGGAACAGAGTCCTCAGTGTGTAG'),
    ('7SK', 'TCGTATACCCTTGACCGAAGACCGGTCCTC'),
    ('28S rRNA', 'TTTCCAGCCGCGCCCCGTTTCCCAGGACGA'),
    ('28S rRNA', 'TTCCCCACGAACGTGCGGTGCGTGACGGGC'),
    ('45S rRNA', 'GAGGAAGACGAACGGAAGGACGGACGGCGCCGGAC'),
    ('45S rRNA', 'GTGAACGGGGAGGAGGCGGGAACCGAAGAAGCGGG'),
    ('5.8S rRNA', 'TCGACGCACGAGCCGAGTGATCCACCGCTAAGAGTC'),
    ('5.8S rRNA', 'AGCGACGCTCAGACAGGCGTAGCCCCGGGAGG'),
)

# The published Table S4 workbook (mmc5.xlsx) is cached in the source bundle but is
# not yet declared in catalogue/extra_sources.tsv, so the locator filter hides it.
# selftest() pins every row against that workbook's text twin instead.
SOURCE_OLIGO_EXCEPTIONS = {
    "asos": "Verbatim from published Table S4 (1-s2.0-S1097276522010668-mmc5.xlsx, cached in the "
            "source bundle); all 28 rows pinned by selftest(). The workbook still needs a "
            "catalogue/extra_sources.tsv row for the text-match guard to see it.",
}


def depletion_oligo_scene():
    """Published Table S4 biotinylated ncRNA depletion oligos, one strand per distinct order."""
    sc = Scene()
    seen = []
    for target, sequence in TABLE_S4_DEPLETION_OLIGOS:
        if sequence in seen:
            continue
        seen.append(sequence)
        key = f'depletion oligo {len(seen)}'
        sc.strand(key, [Segment(f'{target} antisense oligo', sequence)], mod3='BioTEG',
                  label=f'{target} depletion oligo')
    return sc


def rna_acceptor_scene():
    scene = Scene()
    tail = Segment('RNA tail', '[RNA tail from enriched mixture]', placeholder=True)
    scene.strand('RNA acceptor', [tail], mod3='OH', label='Representative ligatable RNA tail')
    scene.ligation_end('RNA acceptor', tail.name, kind='single-strand',
                       polarity='3-prime', owner='substrate')
    scene.note('RNA acceptor', 'Local tail view. The upstream lariat branch and surviving background classes are omitted.')
    return scene


def adapter_scene(*, ligated=False):
    sc = Scene()
    adapter = [
        Segment('source UMI', 'N' * UMI_LENGTH, placeholder=True,
                feature=feature('cola.umi', 'umi', 'random', note='Source six-base 5′ UMI.')),
        Segment('Table S5 adapter body', ADAPTER_BODY),
    ]
    if ligated:
        tail = Segment('RNA tail', '[RNA tail from enriched mixture]', placeholder=True)
        sc.strand('ligated tail', [tail, *adapter], mod3='ddC')
        sc.junction('ligated tail', tail.name, 'source UMI', 'RNA 3′ end joined to the adapter 5′ end')
        sc.note('ligated tail', 'Local RNA–adapter junction; upstream RNA topology and individual UMI unassigned.')
    else:
        sc.strand('adapter', adapter, mod5='App', mod3='ddC')
        sc.ligation_end('adapter', 'source UMI', kind='single-strand', polarity='5-prime', owner='adapter',
                        text='Methods specify preadenylation; Table S5 specifies the ordered adapter and ddC')
    return sc


def rt_scene(*, bound=False):
    """Table S5 RT primer with an internal non-nucleotide spacer."""
    sc = Scene()
    tail = Segment('RT primer 3′ arm',RT_3P)
    parts = [Segment('RT primer 5′ arm',RT_5P),tail]
    if bound:
        site = Segment('adapter RT site', ADAPTER_BODY[-len(RT_3P):])
        sc.strand('adapter-ligated RNA',[
            Segment('RNA tail','[RNA]',placeholder=True),
            Segment('source UMI','N' * UMI_LENGTH,placeholder=True,
                    feature=feature('cola.umi','umi','random')),
            Segment('adapter 5′ interval',ADAPTER_BODY[:-len(RT_3P)]),
            site,
        ],mod3='ddC')
        sc.anneal('RT primer',parts,to='adapter-ligated RNA',
                  pair=(tail.name,site.name),unpaired=('RT primer 5′ arm',),mod5='P')
    else:
        sc.strand('RT primer',parts,mod5='P')
    sc.junction('RT primer','RT primer 5′ arm',tail.name,'internal iSp18 spacer')
    return sc


def first_strand_cdna():
    adapter_prefix = ADAPTER_BODY[:-len(RT_3P)]
    return Construct([
        Segment('RT primer 5′ arm', RT_5P),
        Segment('RT primer internal spacer', '[iSp18]', placeholder=True),
        Segment('RT primer 3′ arm', RT_3P),
        Segment('Copied adapter prefix', revcomp(adapter_prefix), inferred=True),
        Segment('Copied UMI', 'N' * UMI_LENGTH, placeholder=True, inferred=True,
                feature=feature('cola.umi', 'umi', 'random')),
        Segment('RNA-derived DNA', '[cDNA sequence unresolved]', placeholder=True),
    ])


def cdna_scene(cdna, *, prepared_for_circle=False):
    scene = Scene()
    termini = {'mod5': 'p', 'mod3': 'OH'} if prepared_for_circle else {}
    scene.strand('cDNA', list(cdna),
                 label='INFERRED — representative first-strand cDNA', **termini)
    scene.junction('cDNA', 'RT primer 3′ arm', 'Copied adapter prefix', 'RT extension starts here')
    scene.note('cDNA', 'Copying through the adapter places its UMI before the RNA-derived DNA. '
               'The insert sequence and full product distribution remain unassigned.'
               + (' Terminal groups follow the CircLigase substrate requirements.'
                  if prepared_for_circle else ''))
    return scene


def indexed_pcr_stock():
    sc = Scene()
    sc.strand('indexed stock',[
        Segment('P7',P7),
        Segment('six-base source index','NNNNNN',placeholder=True,
                feature=feature('cola.sample','sample_index','whitelist',
                                whitelist='Published Table S5 V2 index-primer rows')),
        Segment('common arm',PCR_R_ARM,note='Phosphorothioate bond before terminal G'),
    ],label='Table S5 V2 indexed reverse PCR primer')
    return sc


def lariat_example():
    """Invented sequence/coordinate for topology illustration, not a K562 molecule."""
    return RNALariatTopology('GUGCGAACUUAGU', 6, 'invented RNA example')


def cola_tail_copy(reference):
    """Source-specific copied interval only; excludes unavailable RT-primer bodies.

    This pre-adapter example copies only natural RNA tail; it excludes adapter/UMI
    and unavailable RT-primer tracts, not a complete cDNA. The accepted source's
    observed read starts are BP+1. This is not a generic
    prediction that every reverse transcriptase stops at every RNA branch.
    """
    reference.validate_connectivity()
    return revcomp(reference.tail_sequence)


def lariat_example_graph():
    g = ProtocolGraph('Illustrative RNA lariat connectivity', representation='illustrative_example',
                      example_description='RNA sequence and branch index are invented; only topology is illustrated.')
    rna = g.input('example_rna', 'Invented reference, not an experimental CoLa substrate', K.MOLECULAR,
                  primary=True, chemical_state=lariat_example())
    g.mark_terminal(Terminal(rna.id, D.UNRESOLVED, 'Topology component only, not a complete library.'))
    return g


def library_duplex():
    """Product of successful amplification with the published V2 reference pair."""
    indexed_primer = indexed_pcr_stock().strands['indexed stock'].segs
    region = Segment('Unassigned amplicon interior', 'N' * 26, placeholder=True,
                     note='Schematic width; fragment sizes vary')
    forward = Segment('V2 forward primer-derived arm', PCR_F, inferred=True)
    indexed_arm = [replace(part, inferred=True, note='Copied from the V2 reverse primer')
                   for part in complement_segments(indexed_primer)]
    strand = [forward, region, *indexed_arm]
    opposite = complement_segments(strand)
    view = Scene()
    view.strand('library strand', strand, label='INFERRED — successful V2 primer-derived duplex')
    view.anneal('library complement', opposite, to='library strand',
                pair=(opposite[-1].name, forward.name))
    view.note('library strand', 'Primer-derived arms are shown for a successful V2 amplicon. '
              'The selected sample index, amplicon interior and occupied sites on the original circle remain open.')
    view.footer('The source-derived six-base UMI is retained. Its position within this duplex remains open.',
                'library strand')
    return view


class Prep:
    def __init__(self):
        self.g = ProtocolGraph('CoLa-seq accepted-manuscript K562 preparation', authority=AUTHORITY,
                               representation='published_instance')
        self.x = self.g.input('cells', 'K562 starting cell cohort for chromatin isolation', K.BIOLOGICAL,
                              primary=True, source=AUTHORITY + ' Methods: chromatin RNA isolation and enrichment',
                              chemical_state={'reference_batch': 'Methods fractionation recipe uses50million cells; actual array multiplicity/scaling unassigned.',
                                                           'scope': 'RNA from 200 million cells per library is a downstream cohort allocation. This input represents unfractionated cells; source isolation precedes RNA enrichment.'})
    def supply(self, key, label, kind=K.CATALYST, role=R.CATALYST, **kw):
        return self.g.input(key, label, kind, **kw), role
    def condition(self, key, label):
        return self.supply(key, label, K.CONDITION, R.CONDITION)
    def op(self, key, label, inputs=(), *, kind=S.MAGIC, geometry=None, state=None, chemical_state=None):
        y = self.g.product(key+'_product', label+'; whole occupied molecules/recovery unassembled', K.MOLECULAR, state=state, chemical_state=chemical_state)
        kw = {'reason': 'Positive accepted-source operation; complete molecular input/output classes, historical formulations and yields unassembled.'} if kind==S.MAGIC else {}
        if kind==S.GENERIC: kw['changes_molecule']=False
        if geometry is not None: kw['geometry']=geometry
        self.g.react(key, label, kind, ((self.x, R.TEMPLATE),)+tuple(inputs), (y,), **kw)
        self.x = y
    def analytical(self, key, label):
        sample = self.g.product(key+'_sample', label, K.QC)
        rest = self.g.product(key+'_rest', 'Actual stock after analytical allocation; amount unassigned', K.MOLECULAR)
        self.g.react(key, label, S.SPLIT, ((self.x, R.TEMPLATE),), (sample,rest))
        self.g.mark_terminal(Terminal(sample.id,D.QC,'Analytical fraction excluded from production.'))
        self.x=rest
    def select(self,key,label,remainder,*,state=None):
        sample=self.g.product(key+'_selected',label,K.MOLECULAR,state=state,
                              chemical_state=self.x.chemical_state if state is self.x.state else None)
        rest=self.g.product(key+'_rest',remainder,K.MOLECULAR,state=self.x.state,
                            chemical_state=self.x.chemical_state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(sample,rest))
        self.g.mark_terminal(Terminal(rest.id,D.UNRESOLVED,remainder));self.x=sample
    def workup(self,key,label,inputs=(),*,removed=None,state=None):
        kept=self.g.product(key+'_kept',label+': actual retained fraction; no perfect specificity claim',K.MOLECULAR,state=state,
                            chemical_state=self.x.chemical_state if state is self.x.state else None)
        other=self.g.product(key+'_other',removed or 'Actual removed workup fractions',K.MOLECULAR if removed else K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.condition(key+'_conditions',label))+tuple(inputs),(kept,other))
        if removed:
            qc=self.g.product(key+'_other_qc','Source roughly5percent removed biological fraction for QC',K.QC)
            rest=self.g.product(key+'_other_stock','Other biological stock outside selected CoLa production',K.MOLECULAR)
            self.g.react(key+'_other_qc_allocate','Actual analytical allocation from removed subcellular fraction',S.SPLIT,((other,R.TEMPLATE),),(qc,rest))
            self.g.mark_terminal(Terminal(qc.id,D.QC,'Source western/RNA-fragment QC.'))
            self.g.mark_terminal(Terminal(rest.id,D.UNRESOLVED,'Outside selected chromatin RNA production; not claimed destroyed.'))
        else:self.g.discard(other,'Removed source workup fraction; composition/recovery unassigned.')
        self.x=kept


def protocol_graph():
    p=Prep();g=p.g
    p.workup('wash','Source100g3min harvest/two15mlPBS andone1mlPBS washes per50M reference',
             (p.supply('pbs','Actual aggregate ice-coldPBS wash stocks; aggregate volume/scaling unassigned',K.MOLECULAR,R.STRUCTURAL),))
    p.op('lysis','BufferA Triton lysis9min ice',
         (p.supply('buffer_a','Actual bufferA aggregate allocation; source1ml per50M reference',K.CONDITION,R.CONDITION,
                   chemical_state={'reference_composition':'0.1percentTriton;10mMHEPESpH7.5/10mMKCl/10percentglycerol/0.116g-mlsucrose/1mMDTT/1xproteaseinhibitor/2mMEDTA; no addedMgCl2'}),),
         kind=S.EXTRACTION)
    p.workup('nuclei','Source800g5min4C retain nuclei',removed='Actual removed cytoplasmic fraction')
    p.op('resuspend_nuclei_nrb', 'Resuspend the retained nuclei in NRB',
         (p.supply('nrb', 'Source NRB allocation to the retained nuclei', K.MOLECULAR, R.STRUCTURAL),),
         kind=S.GENERIC)
    p.op('nrb_nun', 'Add NUN slowly to the NRB suspension, invert and incubate on ice',
         (p.supply('nun','Actual aggregateNUN allocation;250ul per50M reference',K.MOLECULAR,R.STRUCTURAL),
          p.condition('buffer_formulas','NRB20mMHEPESpH7.5/75mMNaCl/50percentglycerol/0.5mMEDTA/1mMDTT/PI;NUN50mMHEPESpH7.5/300mMNaCl/0.2mMEDTA/1Murea/1mMDTT/1percentNP40')),
         kind=S.EXTRACTION)
    p.workup('chromatin','Source800g5min4C retain chromatin',removed='Actual removed nucleoplasmic fraction')
    p.workup('chromatin_wash','Source500ul1:1NRB/NUN wash per50M reference',
             (p.supply('wash_premix','Actual aggregate premixedNRB/NUN wash stock; no extra separate components',K.MOLECULAR,R.STRUCTURAL),))
    p.analytical('chromatin_qc','Source roughly5percent chromatin fraction for western/RNA QC; cohort count convention unassigned')
    p.op('resuspend','Chromatin pellet resuspension inNRB',
         (p.condition('pellet_nrb', 'Actual NRB stock; accepted JATS prints 200 mL, intended unit and aggregate amount unassigned'),),
         kind=S.GENERIC)
    p.workup('trizol','SourceTrizol extraction followed by phenol/chloroform/isopropanol recovery',
             (p.supply('extraction_reagents','Actual source extraction/precipitation reagent allocations; volumes unassigned',K.MOLECULAR,R.STRUCTURAL),))
    p.op('genomic_dnase','SourceTurboDNase removal of residual genomicDNA',
         (p.supply('dnase_genome','Actual firstTurboDNase allocation; historical formulation unassembled'),),
         kind=S.DIGESTION)
    p.workup('dnase_workup','Source phenol/chloroform extraction after genomicDNase')
    p.workup('size1','SourceSPRI1:1.2 beads:sample removes short RNA roughly200nt; some valid short lariats lost',
             (p.supply('spri1','Actual firstSPRI bead allocation',K.SELECTION,R.SELECTION),))
    rz=g.input('ribozero_kit','Actual historicalRiboZeroMagneticGold inventory; packaging/formulation unassembled',K.MOLECULAR)
    rz_probes=g.product('ribozero_probes','Known oligo-based depletion probe class from SAME actual kit; whole orders/polymer chemistry unassembled',K.OLIGO)
    rz_buffer = g.product('ribozero_buffer', 'Hybridization conditions from the same kit', K.CONDITION)
    rz_beads = g.product('ribozero_beads', 'Magnetic capture beads from the same kit', K.SELECTION)
    g.react('ribozero_inventory', 'Identify the probe, buffer and bead classes in the supplied kit',
            S.GENERIC, ((rz, R.TEMPLATE),), (rz_probes, rz_buffer, rz_beads),
            changes_molecule=False)
    p.op('ribozero', 'INFERRED — hybridize Ribo-Zero depletion probes to rRNA',
         ((rz_probes, R.STRUCTURAL), (rz_buffer, R.CONDITION)), kind=S.HYBRIDIZATION)
    depleted = g.product('ribozero_depleted', 'RNA recovered in the Ribo-Zero supernatant',
                         K.MOLECULAR)
    captured = g.product('ribozero_captured', 'Bead-bound rRNA complexes and other removed material',
                         K.WASTE)
    g.react('ribozero_capture', 'INFERRED — remove bead-bound complexes and retain the RNA supernatant',
            S.AFFINITY_CAPTURE, ((p.x, R.TEMPLATE), (rz_beads, R.SELECTION)), (depleted, captured))
    g.discard(captured, 'Removed bead fraction; residual rRNA in the recovered RNA is unassigned.')
    p.x = depleted
    p.op('aso_anneal','Anneal biotinylated antisense oligos to abundant ncRNAs',
         (p.supply('asos','Table S4 biotinylated ncRNA depletion oligo mixture (28 orders, 3′ BioTEG)',K.OLIGO,R.STRUCTURAL,
                   state=depletion_oligo_scene(),source=TABLE_S4),
          p.condition('aso_solution','Per µg RNA: 82.5 pmol total depletion oligo, 2X SSC, 5 mM EDTA; '
                                      '75 °C 5 min, cool to 22 °C at 0.1 °C/s (Methods; total volume not stated)')),
         kind=S.HYBRIDIZATION)
    p.workup('c1','SourceC1 capture: retain RNA SUPERNATANT, remove probe-bound ncRNA',
             (p.supply('c1_beads','ActualMyOneStreptavidinC1 bead allocation; amount unassigned',K.SELECTION,R.SELECTION),))
    p.workup('rna_clean','SourceRNA Clean and Concentrator cleanup')
    p.op('probe_dnase','SeparateTurboDNase addition removes excess antisenseDNA',
         (p.supply('dnase_probes','Actual secondTurboDNase allocation after probe depletion'),),
         kind=S.DIGESTION)
    p.workup('probe_cleanup','Source purification before enzyme enrichment; exact recovery unassigned')
    p.op('rpph','RppH treatment described as linear RNA decapping; occupied RNA ends unresolved',
         (p.supply('rpph_stock','ActualRppH NEB allocation; doses/conditions delegated and unassembled'),),
         kind=S.CHEMICAL_CONVERSION)
    p.op('terminator','SourceTerminator5prime→3prime exonuclease treatment',
         (p.supply('terminator_stock','ActualTerminator Lucigen allocation; not RNaseR'),),
         kind=S.DIGESTION)
    p.workup('size2','SecondSPRI1:1.2 selection removes≤200nt; retained mixture includes lariat classes, not pure/exclusive lariats',
             (p.supply('spri2','Actual secondSPRI bead allocation',K.SELECTION,R.SELECTION),),
             state=rna_acceptor_scene())
    p.x=replace(p.x,chemical_state={'known_target_topology':'RNA lariat with2prime5prime branch and3prime tail; actual RNA sequences and branch coordinates unassigned', 'specificity':'Enrichment mixture is not exclusively lariats; background classes remain unassembled.'})
    g.materials[p.x.id]=p.x
    p.select('library_rna','Actual approximately500ng enrichedRNA library allocation','Untransferred enriched RNA stock', state=p.x.state)
    geom=AdapterLigationGeometry.known('single-strand',p.x.state,adapter_scene(),statement='Source 5′ preadenylation and six-base UMI; the published Table S5 specifies the ordered adapter and ddC.')
    p.op('adapter_ligate','Ligate the Table S5 adapter to the RNA 3′ end',
         (p.supply('adapter','Table S5 preadenylated 3′ adapter',K.OLIGO,R.STRUCTURAL,state=adapter_scene()),
          p.supply('rnl2','T4 RNA ligase 2, truncated K227Q (NEB M0351L)'),
          p.condition('ligation_conditions','17.5% PEG-8000, 1X T4 RNA ligase buffer, 1 µM adapter, '
                                             '10 U/µL ligase; 22 °C 3 h (Methods; total volume not stated)')),
         kind=S.LIGATION,geometry=geom,state=adapter_scene(ligated=True))
    p.workup('adapter_cleanup','SourceSPRI1.6:1 beads:sample removes excess adapters',
             (p.supply('spri3','Actual adapter-cleanup bead allocation',K.SELECTION,R.SELECTION),),
             state=p.x.state)
    rt_inventory=g.input('rt_supplies','Actual RT functional inventory; stock count/packaging unassigned, not a claimed premix',K.MOLECULAR)
    rt_enzyme=g.product('ssiii','SSIII component of actualRT inventory; source10U-ul',K.CATALYST)
    rt_nt=g.product('rt_nt','Nucleotide component of actualRT inventory; identities/quantities unassembled',K.MOLECULAR)
    rt_buffer=g.product('rt_buffer','Buffer component of actualRT inventory; historical formulation unassembled',K.CONDITION)
    g.react('rt_inventory','Copresent RT supply classes, not physical separation or fresh duplicate additions',S.GENERIC,((rt_inventory,R.TEMPLATE),),(rt_enzyme,rt_nt,rt_buffer),changes_molecule=False)
    cdna = first_strand_cdna()
    copied_view = cdna_scene(cdna)
    p.op('rt','SourceSSIII reverse transcription50C1h; branchpoint stop is a local source readout claim',
         (p.supply('rt_primer','Table S5 V3 RT primer, 0.25 µM',K.OLIGO,R.STRUCTURAL,state=rt_scene(),
                   chemical_state={'five_prime':'phosphate','internal_spacer':{'type':'iSp18','after_base':len(RT_5P)}}),
          (rt_enzyme,R.CATALYST),(rt_nt,R.STRUCTURAL),(rt_buffer,R.CONDITION)),
         kind=S.REVERSE_TRANSCRIPTION, state=copied_view)
    p.op('exosap', 'Enzymatic cleanup of the RT mixture with ExoSAP-IT',
         (p.supply('exosap_stock', 'ExoSAP-IT 78250.40.UL: one stock with Exonuclease I and shrimp alkaline phosphatase',
                   chemical_state={'study_target': 'excess RT primer',
                                   'vendor_activity': 'ssDNA primer digestion and free nucleotide dephosphorylation',
                                   'limit': 'Exact products and phosphate fate on retained cDNA remain unresolved.'}),
          p.condition('exosap_conditions', 'Study cleanup: 3.5 µL ExoSAP-IT, 37 °C, 30 min')),
         kind=S.DIGESTION, state=p.x.state)
    p.op('stop','Quench the ExoSAP-IT reaction with EDTA',
         (p.condition('edta','Actual 10 µL of 0.5 M EDTA'),),
         kind=S.QUENCHING, state=p.x.state)
    p.op('hydrolyze_rna','Hydrolyze RNA with NaOH before cDNA cleanup',
         (p.condition('naoh','Actual 10 µL of 1 N NaOH added after EDTA'),),
         kind=S.CHEMICAL_CONVERSION, state=p.x.state)
    p.op('cdna_neutralization', 'INFERRED — neutralize the hydrolysate with Oligo Binding Buffer',
         (p.condition('cdna_binding_buffer', 'Zymo kit reference Oligo Binding Buffer'),),
         kind=S.QUENCHING, state=copied_view)
    p.workup('cdna_column_load', 'INFERRED — load cDNA in ethanol onto the spin column',
             (p.supply('cdna_clean_stock', 'Zymo Oligo Clean & Concentrator spin column',
                       K.SELECTION, R.SELECTION, inferred=True),
              p.condition('cdna_loading_ethanol', 'Ethanol for reference column loading')),
             state=copied_view)
    p.workup('cdna_column_wash', 'INFERRED — wash the retained column-bound cDNA',
             (p.condition('cdna_wash_buffer', 'Zymo kit reference DNA Wash Buffer'),),
             state=copied_view)
    p.workup('cdna_clean', 'INFERRED — elute first-strand cDNA for CircLigase',
             (p.condition('cdna_elution_water', 'Water elution in the kit reference'),),
             state=cdna_scene(cdna, prepared_for_circle=True))
    recovered_cdna = p.x.state.strands['cDNA']
    retained_circle = circularize_ssdna(Construct(recovered_cdna.segs, name=cdna.name),
                                        five_prime_phosphate=recovered_cdna.mod5 == 'p',
                                        three_prime_oh=recovered_cdna.mod3 == 'OH')
    p.op('circle', 'Close the selected single-stranded cDNA',
         (p.supply('circligase', 'Source CL4115K CircLigase'),),
         kind=S.CIRCULARIZATION, state=retained_circle,
         geometry=CircularizationGeometry.known(
             'single-strand intramolecular ligation',
             statement='The accepted STAR Methods names CircLigase CL4115K. EPILIT222 Rev. A '
                       'describes direct closure of a 5′-phosphorylated, 3′-hydroxyl ssDNA. '
                       'The representative circle retains the ordered V3 RT primer arms and their internal '
                       'iSp18 spacer, inferred adapter-prefix copy and copied UMI. The RNA-derived interval remains unassigned.'))
    primers=g.input('pcr_supplies','Actual PCR primer inventory; two functional classes, stock count/packaging unassigned',K.MOLECULAR)
    fw=g.product('pcr_forward','Table S5 V2 adapter-adding forward PCR primer',K.OLIGO,state=Construct([Segment('V2 forward',PCR_F)]))
    rv=g.product('pcr_reverse','Table S5 V2 indexed reverse PCR primer family',K.OLIGO,
                 state=indexed_pcr_stock(),
                 chemical_state={'phosphorothioate_after_base':len(P7)+6+len(PCR_R_ARM)-1})
    g.react('primer_classes','Copresent functional primer inventory, not an invented premix or physical separation',S.GENERIC,((primers,R.TEMPLATE),),(fw,rv),changes_molecule=False)
    pcr_inventory=g.input('pcr_reagents','Actual PCR functional inventory; stock count/packaging unassigned',K.MOLECULAR)
    pol=g.product('phusion','Phusion enzyme component from actualPCR supplies',K.CATALYST)
    pcr_nt=g.product('pcr_nt','Nucleotide component from actualPCR supplies; quantities unassembled',K.MOLECULAR)
    pcr_buffer=g.product('pcr_buffer','Buffer component from actualPCR supplies; conditions unassembled',K.CONDITION)
    g.react('pcr_inventory','Copresent PCR supply classes; no invented premix or duplicate additions',S.GENERIC,((pcr_inventory,R.TEMPLATE),),(pol,pcr_nt,pcr_buffer),changes_molecule=False)
    duplex = library_duplex()
    retained_umi = next(segment for segment in retained_circle.linear.segments
                        if segment.feature and segment.feature.id == 'cola.umi')
    library_metadata = {'unplaced_segments': (retained_umi,)}
    p.op('pcr','SourcePhusionPCR15–18cycles; reverse primers introduce sample indices',
         ((fw,R.STRUCTURAL),(rv,R.STRUCTURAL),(pol,R.CATALYST),(pcr_nt,R.STRUCTURAL),(pcr_buffer,R.CONDITION)),
         kind=S.PCR, geometry=StrandPCRGeometry(
             p.x.state, (PCRStrandContact("circle", fw.id, fw.state, 12),),
             "Table S5's V2 forward primer contacts the retained V3 RT upstream DNA arm. "
             "The reverse occupancy, extension past iSp18, and the role of the separately "
             "listed PCR1 pair remain unresolved."),
         state=duplex, chemical_state=library_metadata)
    p.select('gel_load','Actual selectedPCR gel-loading fraction, amount unassigned','Unloaded PCR stock',
             state=duplex)
    gel_matrix = g.input('gel_matrix', '6% TBE gel', K.SELECTION)
    gel_fraction = g.product('gel_selected_fraction', 'Gel fraction containing 175–750 bp DNA',
                             K.MOLECULAR, state=duplex, chemical_state=library_metadata)
    outside = g.product('gel_excluded_fraction', 'Gel fractions outside the selected interval', K.WASTE)
    g.react('gel_select', 'Select the 175–750 bp region on the 6% TBE gel', S.SELECTION,
            ((p.x, R.TEMPLATE), (gel_matrix, R.SELECTION)), (gel_fraction, outside),
            changes_molecule=False)
    g.discard(outside, 'Gel regions outside the reported selection interval.')
    p.x = gel_fraction
    p.workup('gel', 'Recover library DNA from the selected gel fraction', state=duplex)
    p.select('load','Actual3nM library loading allocation; volume unassigned','Untransferred final library stock',
             state=duplex)
    lib=g.product('library','SourceCoLa-seq library; whole occupied molecules and full primer landing unassembled',K.LIBRARY,state=duplex,chemical_state=p.x.chemical_state)
    g.react('sequence','AcceptedsourceHiSeq4000 paired-end100',S.GENERIC,((p.x,R.TEMPLATE),),(lib,),changes_molecule=False)
    g.sequence(lib, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"),
        read_lengths={"Read 1": READ_LENGTH, "Read 2": READ_LENGTH},
        read_uses={"Read 1": "include", "Read 2": "include"},
        limitation="Accepted manuscript reports paired-end 100-base reads. Study index assignment "
                   "and acquisition, complete primer landing and product geometry remain open."))
    g.add_source_item(SourceItem('accepted_main',AUTHORITY,'Actual source-positive preparation, not proof of final-version equivalence.'))
    g.add_source_item(SourceItem('lariat_topology','Acceptedintroduction72/workflow90–94','Known2prime5prime branch topology; actual genomic sequences/branch coordinates unknown. Invented example is separate and not a reaction substrate.'))
    return _publication_coverage(g)


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    from chemistry_validation import check_graph,Status
    c=Check();g=protocol_graph();r=lariat_example()
    c('Local source-readout interval excludes branch, not ordinaryRNA circular traversal',cola_tail_copy(r),'ACTAAG')
    c('Invented RNA is not a real preparation input','example_rna' in g.materials,False)
    c('Topology reference remains labelled as illustrative',lariat_example_graph().representation,'illustrative_example')
    c('Topology checker does not establish any CoLa reaction',[x.status for x in check_graph(lariat_example_graph())],[Status.ESTABLISHED])
    c('Terminator is its own named enzyme, not RNaseR',g.steps['terminator'].inputs[1].material,'terminator_stock')
    c('Actual input is selected after two enrichment selections',g.steps['library_rna'].inputs[0].material,'size2_kept')
    c('C1 actual retained fraction has a separate removed output',tuple(g.steps['c1'].outputs),('c1_kept','c1_other'))
    c('ExoSAP addition acts on the actualRT mixture',g.steps['exosap'].inputs[0].material,'rt_product')
    c('PCR consumes both functional primer classes',tuple(i.material for i in g.steps['pcr'].inputs[1:3]),('pcr_forward','pcr_reverse'))
    c('Source PCR is typed without invented primer landing',g.steps['pcr'].kind,S.PCR)
    c('Known depletion probes belong to same actual RiboZero inventory',g.steps['ribozero_inventory'].inputs[0].material,'ribozero_kit')
    c('RNA depletion consumes actual kit probe class',g.steps['ribozero'].inputs[1].material,'ribozero_probes')
    c('Loaded library comes only from selected final allocation',g.steps['sequence'].inputs[0].material,'load_selected')
    c('Adapter N6 means UMI',adapter_scene().strands['adapter'].segs[0].feature.role,'umi')
    c('PCR geometry uses the incoming circle',g.steps['pcr'].geometry.template,
      g.materials['circle_product'].state)
    c('Source-qualified publication gate',g.publication_problems(),[])
    s4=sources_root()/Path(__file__).resolve().parents[1].name/'1-s2.0-S1097276522010668-mmc5.xlsx.txt'
    if have(c,Source(s4,TABLE_S4)):
        rows=[tuple(line.split('\t')[:3]) for line in s4.read_text().splitlines()[3:] if line.strip()]
        c('Table S4 depletion oligos transcribed verbatim',
          [(t,q,'/3BioTEG/') for t,q in TABLE_S4_DEPLETION_OLIGOS],rows)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'j.molcel.2022.11.004_PMC10448999.xml.txt'
    if have(c,Source(p,'https://pmc.ncbi.nlm.nih.gov/articles/PMC10448999/')):
        text=p.read_text()
        for label,phrase in [('Source2prime5prime','2′−5′ phosphodiester linkage'),('SourceRNA500ng','~500 ng of RNA'),('SourceUMI6','6 nt UMI'),('Sourceacceptedunit','200 mL of NRB'),('SourceTerminator','Terminator 5′−3′ exonuclease'),('SourcePE100','100 bp paired-end mode')]:c(label,phrase in text,True)
    c.report()



def _cover_reviewed_targets(g,groups):
 """Assign only the literal curator-reviewed targets declared below."""
 for source,targets in groups:
  for target in targets:
   key='reviewed_'+target
   label=g.materials[target].label if target in g.materials else g.steps[target].label
   g.add_source_item(SourceItem(key,label,source));g.cover_source_item(SourceCoverage(key,'modelled',target))

PAGE_FILE='cola-seq.html'
SOURCE_TARGETS=(
 ('Zymo Oligo Clean & Concentrator D4060/D4061 v2.0.1, pp. 5–6. Conditional kit-family workup; historical identity and study volumes open.',
  ('cdna_binding_buffer','cdna_neutralization','cdna_column_load_conditions','cdna_column_load',
   'cdna_loading_ethanol','cdna_column_wash_conditions','cdna_column_wash','cdna_wash_buffer','cdna_elution_water')),
 ('AcceptedNIHMS1854138/PMC10448999 STARMethods216–220: coldEDTAchromatinfractionation/actualbiologicalQC/reagentstockclasses andRNAextraction.50Mreferencevs200Mcohortscalingunassigned; JATSliteral200mLnotcorrected.',
  ('cells','pbs','wash_conditions','wash','buffer_a','lysis','nuclei_conditions','nuclei','nuclei_other_qc_allocate','nrb','resuspend_nuclei_nrb','nun','buffer_formulas','nrb_nun','chromatin_conditions','chromatin','chromatin_other_qc_allocate','wash_premix','chromatin_wash_conditions','chromatin_wash','chromatin_qc','pellet_nrb','resuspend','extraction_reagents','trizol_conditions','trizol','dnase_genome','genomic_dnase','dnase_workup_conditions','dnase_workup')),
 ('SameacceptedSTARMethods224–226: twoSPRIselections/RiboZero/ncRNAASO/C1retainedsupernatant/TurboDNase/RppH/Terminator. Kitinventoryviewsbookkeep documentedclasses, not unknownwholeoligoorders or independentfreshdoses.',
  ('spri1','size1_conditions','size1','ribozero_kit','asos','aso_solution','aso_anneal','c1_beads','c1_conditions','c1','rna_clean_conditions','rna_clean','dnase_probes','probe_dnase','probe_cleanup_conditions','probe_cleanup','rpph_stock','rpph','terminator_stock','terminator','spri2','size2_conditions','size2','library_rna')),
 ('Illumina Ribo-Zero reference guide 15066012 v02, Hybridize Probes and Remove rRNA; exact study revision open.',
  ('ribozero_inventory','ribozero_probes','ribozero_buffer','ribozero_beads','ribozero','ribozero_capture')),
 ('SameacceptedSTARMethods230:~500ngRNA/preAppN6UMIadapter/Rnl2K227Q/SPRI/SSIII/ExoSAP/EDTA-NaOH/cDNAcleanup/circle/Phusion15–18/175–750bpgel/HiSeq4000PE100. Table S5 supplies adapter, RT and indexing stocks. Actual full junctions remain open.',
  ('adapter','rnl2','ligation_conditions','adapter_ligate','spri3','adapter_cleanup_conditions','adapter_cleanup','rt_supplies','rt_inventory','rt_primer','rt','exosap_stock','exosap_conditions','exosap','edta','stop','naoh','hydrolyze_rna','cdna_clean_conditions','cdna_clean_stock','cdna_clean','circligase','circle','pcr_supplies','primer_classes','pcr_forward','pcr_reverse','pcr_reagents','pcr_inventory','pcr','gel_load','gel_matrix','gel_select','gel_conditions','gel','load','sequence','library')),
)
def _publication_coverage(g):
 g.cover_source_item(SourceCoverage('accepted_main','modelled','sequence'))
 g.cover_source_item(SourceCoverage('lariat_topology','modelled','size2_kept'))
 _cover_reviewed_targets(g,SOURCE_TARGETS)
 return g.require_publishable()

def library_walkthrough(graph):
    from chemdraw import MolecularState, Workflow

    start = graph.materials['library_rna_selected']
    workflow = Workflow(MolecularState('Enriched chromatin-associated RNA for library preparation',
                                       tuple(start.state.rows())), track_graph=False)
    stages = (
        ('adapter_ligate_product', 'Attach the 3′ adapter and its six-base UMI',
         'Adapter-bearing RNA'),
        ('rt_product', 'Copy the RNA and adapter from the V3 RT primer',
         'INFERRED — first-strand cDNA'),
        ('circle_product', 'Close the recovered single-stranded cDNA',
         'Circular cDNA prepared for PCR'),
        ('pcr_product', 'Amplify the cDNA and add the sample index',
         'INFERRED — PCR library with checked local forward contact'),
        ('gel_kept', 'Select and recover the amplified library',
         'Gel-recovered library before sequencing allocation'),
    )
    for material, action, label in stages:
        workflow.react(action, graph.materials[material].state.rows(), name=label)
    return workflow


def render_page():
 import seqprimers as sp
 from page import head,caveat,table
 from chemdraw import panel,workflow_panel
 from protocol_views import assemble_page,WorkflowSection
 g=protocol_graph()
 plan=g.sequencing['library']
 return assemble_page(g,[head('CoLa-seq — chromatin-associated RNA lariat enrichment'),
 '<main class="wrap" data-protocol-complete="true"><h1>CoLa-seq</h1><p>Chromatin-associated RNA is depleted of abundant transcripts and enriched for lariat species. Adapter ligation and reverse transcription turn the surviving RNA into cDNA libraries that report lariat-associated read starts.</p><p><a href="https://doi.org/10.1016/j.molcel.2022.11.004">Zeng et al., Molecular Cell</a> · <a href="01_cola-seq.html">Research note and evidence scope</a></p>',
 '<h2 id="sequencing-readout">Sequencing readout</h2>',
 sp.read_spec_table(
     (sp.read_spec(role, plan.read_lengths[role], 'RNA-derived cDNA in the aligned read pair',
                   plan.read_uses[role]) for role in plan.acquired_roles),
     'HiSeq 4000 paired-end. In RNA orientation, the aligned lariat tail’s 5′ boundary locates '
     'the branchpoint and its 3′ end marks the transcription position. '
     'The source does not assign those boundaries or the UMI to a specific mate or cycle.',
 ),
 '<p>Processing moves the six-base UMI into the read name and removes adapters before alignment. '
 'Reverse PCR primers carry a separate six-base sample index. Study assignments and index '
 'acquisition remain open.</p>',
 panel(g.materials['library'].state.rows(),
       caption='INFERRED — the loaded class includes source-ordered primer regions. '
               'The complete amplicon and UMI position remain open.'),
 caveat(f'Preparation follows the accepted manuscript (PMC10448999). '
        f'<a href="{TABLE_S5}">Published Table S5</a> supplies the oligo orders.'),
 '<h2>How the lariat tail becomes a library</h2>',
 '<p>The UMI-bearing adapter captures the original RNA 3′ end. Reverse transcription '
 'can stop at the 2′–5′ linkage. Circularization and amplification carry these '
 'boundaries into the library.</p>',
 workflow_panel(library_walkthrough(g)),
 '<details><summary>Accepted-manuscript scope and unresolved source details</summary>',
 '<p>Full equivalence to the final publication is unverified. The RT contact is a '
 'sequence-derived local view. Actual branch coordinates and whole circle-to-library '
 'geometry remain open. Other RNA species can survive enrichment.</p>',
 '<p>The fractionation recipe uses a 50-million-cell reference while each library uses RNA from 200 million cells; actual array multiplicity and scaling remain unassigned. The accepted JATS prints “200 mL” for pellet resuspension. This value is retained as an unresolved source unit rather than silently changed. Table S4 depletion-set implementation and historical kit instructions remain outside the reviewed scope.</p><p>The model’s separate invented lariat reference tests connectivity only. Its sequence and branch coordinate are not used as an experimental genomic input or as proof of a CoLa-seq reaction; that illustrative sequence is not drawn on this preparation page.</p></details>',
 '<details><summary>Written preparation and supporting molecular views</summary>',
 '<h2>Preparation</h2><ol><li>Fractionate K562 cells with cold, EDTA-containing buffers and recover chromatin-associated RNA. Keep the cytoplasmic and nucleoplasmic fractions separate, with actual QC allocations.</li><li>Remove short RNA, deplete rRNA and abundant ncRNAs, and retain the RNA supernatant after C1 capture of biotinylated depletion probes.</li><li>Apply RppH followed by Terminator 5′→3′ exonuclease, then repeat size selection. Allocate approximately 500 ng enriched RNA for library preparation.</li><li>Ligate a preadenylated adapter carrying a six-base UMI to RNA 3′ ends; reverse transcribe with SSIII. Remove excess primer and hydrolyze RNA with the source EDTA/NaOH additions.</li><li>Clean and circularize cDNA; amplify with Phusion for 15–18 cycles, select 175–750 bp DNA on a 6% TBE gel, and sequence a selected 3 nM library allocation.</li></ol>',
 '<h2>Known molecular parts</h2>',table(('Part','Role and limit'),(('RNA lariat','A 2′–5′ phosphodiester branch links the intron 5′ end to an internal branch nucleotide, with a 3′ tail. Actual genomic sequence and branch position are unassigned.'),('RppH then Terminator','Source decapping/exonuclease enrichment; Terminator is not RNase R. Short-lariat loss and other surviving RNA classes remain possible.'),('Preadenylated adapter with N6 UMI','The six random bases are a source-defined molecular identifier. Published Table S5 gives the adapter body and 3′ ddC.'),('Circular cDNA','Source-positive CircLigase substrate/product class; complete circle junction and PCR landing sites remain unresolved.'))),
 panel(adapter_scene().rows(),caption='Table S5 3′ ligation adapter, in the preadenylated state from the methods'),
 panel(rt_scene(bound=True).rows(),caption='INFERRED — local RT contact and internal spacer'),
 AnnotationSlot.AFTER_WORKFLOW, '</details>',
 '<details><summary>Full accepted-source preparation and material outcomes</summary>',
 WorkflowSection('Accepted-source preparation'), '</details></main>'])

if __name__=='__main__':
    out=Path(__file__).resolve().parents[1]/'lariat_example.svg'
    out.write_text(lariat_example().svg(caption='Illustrative lariat: invented RNA sequence'))
    selftest()
