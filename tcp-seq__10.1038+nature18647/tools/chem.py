"""Private source-qualified partial molecular preparation; no full chemistry/absence audit."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import SourceCoverage
from protocol_model import Drawing, closed_circle, role
from circular import CircularizationGeometry
from pcr import PCRGeometry, PCRPrimer
from chemdraw import Construct, Scene, Segment, feature, revcomp
from illumina import P5, P7
import seqprimers as sp
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
class B:
    def __init__(self,title,authority,label):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',label,K.BIOLOGICAL,primary=True)
    def stock(self,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind=S.MAGIC,inputs=(),product='Source preparation; whole occupied molecules, conversion and side products unassembled',state=None,**kw):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state)
        if kind==S.MAGIC:kw.setdefault('reason','Positive source boundary; detailed occupied molecules, molecular products and conversion unassembled. Not source-absence evidence.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,*,state=None):
        y=self.g.product(key+'_kept','Actual retained source workup fraction; carryover and yield unassigned',K.MOLECULAR,state=state);w=self.g.product(key+'_waste','Excluded source workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Source workup excludes this fraction; no perfect purification claim.');self.x=y;return y
    def aliquot(self,key,label,qc=False):
        y=self.g.product(key+'_selected','Actual selected allocation: '+label,K.MOLECULAR,state=self.x.state);r=self.g.product(key+'_remainder','Untransferred stock; amount and later fate unassigned',K.MOLECULAR,state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r))
        if qc:self.g.mark_terminal(Terminal(y.id,Disposition.QC,label));self.x=r
        else:self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'Untransferred stock retained as unresolved, no invented discard.'));self.x=y
        return self.x

def oligo(seq,name):
    sc=Scene();sc.strand('DNA',[Segment(name,seq)]);return sc

PROBES={'18S-1': 'CTGGTTGATCCTGCCAGTAGTCATATGCTTGTC', '18S-2': 'CAAAGATTAAGCCATGCATGTCTAAGTATAAGC', '18S-3': 'CAGTGAAACTGCGAATGGCTCATTAAATCAG', '18S-4': 'CATGGTATAACTGTGGTAATTCTAGAGCTAATACATGC', '18S-5': 'TGGAAGAGATGTATTTATTAGAT', '18S-6': 'TGATGATTCATAATAACTTTTCGAATCGCATGGC', '18S-7': 'TGGCGATGGTTCATTCAAATTTCTGCCCTATCAACTT', '18S-8': 'TCCTAATTCAGGGAGGTAGTGACAATAAATAACGA', '18S-9': 'TACCTTAACGAGGAACAATTGGAGGGCAAGTC', '18S-10': 'GGGCAAGTCTGGTGCCAGCAGCCGCGGTAATTCCAGCTCC', '18S-11': 'TTCCAACGGGGCCTTT', '18S-12': 'TTGAAAAAATTAGAGTGTTCAAAGCAGGCGT', '18S-13': 'TTGCTCGAATATATTAGCATGGAATAATAGAAT', '18S-14': 'ATGATTAATAGGGACGGTCGGGGGCAT', '18S-15': 'TGCCAAGGACGTTTTCATTAATCAAGAACGA', '18S-16': 'ACTATGCCGACTAGGGATCGGGTGGTGTT', '18S-17': 'CCCACTCGGCACCTTACGAGAAATCAAAGTCTT', '18S-18': 'AGGTCCAGACACAATAAGGATTGACAGAT', '18S-19': 'AGTTGGTGGAGTGATTTGT', '18S-20': 'CGCTACACTGACGGAGCCAGCGAGT', '18S-21': 'GATTGAATGGCTTAGTGAGGCCTCAGGATC', '18S-22': 'AGCGGAGAATTTGGACAAACTTGGTCATT', '18S-23': 'ACCTGCGGAAGGATCATTA', '18S-24': 'ACCTGCGGAAGGATCATTAAAAAAA', '25S-1': 'GACCTCAAATCAGGTAGGAGTACCCGCTGAACT', '25S-2': 'GGAAAAGAAACCAACCGGGATTGCCTTAG', '25S-3': 'CTTGGAACAGGACGTCATAGAGGGTGAGAATC', '25S-4': 'AGAGTCGAGTTGTTTGGGAATGCAGCTCTAAGT', '25S-5': 'CAGTGATGGAAAGATGAAAAGAACTTTGAAAAG', '25S-6': 'GCCAGCATCAGTTTTGGTGGCAGGAT', '25S-7': 'AATACTGCCAGCTGGGACTGAGGACTG', '25S-8': 'TCTAACGTCTATGCGAGTGTTTGGGTGTAAAAC', '25S-9': 'CAAGAGGTGCACAATCGACCGATCCTGA', '25S-10': 'ATCGAACCATCTAGTAGCTGGTTCCTGCCGAAGT', '25S-11': 'ACGTAGAGTTAAGGTGCCGGAATACACGCTC', '25S-12': 'GGACGTGGGTTAGTCGATC', '25S-13': 'GGATTCTTCACGGTAACGTAACTGAATG', '25S-14': 'CAGCTTATCACCCCGGAATTGGTTTA', '25S-15': 'CCGGAGATGGGGTCTT', '25S-16': 'GCTTGTGACGGCCCGTGAAAATCCACAGGAAGG', '25S-17': 'TCCACAGGAAGGAATAGTTTTCATGCCAGGTCGTAC', '25S-18': 'TCAAAGTGAAGAAATTCAACCAAGCGCGGGTAA', '25S-19': 'GAGGGTGTAGAATAAGTGGGAGCTTCGGCGC', '25S-20': 'CACGTTCTAGCATTCAAGGTCCC', '25S-21': 'ATACCGAAGCAGAATTCGGTAAGCGTTGGATTGT', '25S-22': 'GATGGATACGAATAAGGCGTC', '25S-23': 'TGCTGGCGAATTGCAATGTC', '25S-24': 'AATCATTTGTATACGACTTAGATGTACAACGGG', '5.8S-1': 'GGGCATGCCTGTTTGAGCGTCATT', '5S-1': 'ACGCGAAACTCAGGTGCTGCAATCT'}
AUTHORITY = "Archer et al. 2016, Methods, Supplementary Discussion and Supplementary Table 3"
NATIVE_PDD_SOURCE = "Archer et al. 2016, Methods, Construction of the RNA sequencing libraries"
PDD_PROTOCOL = ("Archer et al. 2015, DOI 10.1002/0471142905.hg1115s85, "
                "Fig. 11.15.1 and Support Protocols 4, 6 and 7")
FOOTPRINT_PREP_SOURCE = ("Archer et al. 2016, Methods, De-blocking and Construction of "
                         "the RNA sequencing libraries")
FOOTPRINT_RT_SOURCE = NATIVE_PDD_SOURCE + "; " + PDD_PROTOCOL
NATIVE_ACQUISITION = "Archer et al. 2016, Methods, Sequencing and Filtering and mapping"

RT_P5_ARM = 'GATCGTCGGACTGTAGAACTCTGAACG'
RT_P7_ARM = 'GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA'
PCR_P5_CORE = 'GTTCAGAGTTCTACAGTCCGA'
POLY_T = 'T' * 20
READ1_SITE = revcomp(RT_P5_ARM)[1:]
INDEX_CONTACT = revcomp(RT_P7_ARM)
FOOTPRINT_COPY = role('Footprint cDNA')
RT_PRIMER = (
    Segment('P5-side RT arm', RT_P5_ARM, 'r1'),
    role('iSp9 spacer'),
    Segment('P7-side RT arm', RT_P7_ARM, 'r2'),
    Segment('Oligo(dT)', POLY_T, 'polyt'),
    role('VN anchor', length_bp=2),
)
I7 = feature('tcp.i7', 'sample_index', 'unknown', note='Published six-base Illumina index family')
INDEX_WINDOW = Segment('Six-base sample index', 'N' * 6, 'cbc', feature=I7)
PCR_P5 = P5 + PCR_P5_CORE
PCR_P7 = P7 + INDEX_WINDOW.top + RT_P7_ARM
# Rotate the circular template at the spacer for the regional primer-contact view.
PCR_TEMPLATE_ARC = Construct((*RT_PRIMER[2:], FOOTPRINT_COPY, RT_PRIMER[0]),
                             name='Footprint arc of the circular cDNA')
FINAL_LIBRARY = Construct((
    Segment('P5', P5, 'p5'),
    Segment('Footprint Read 1 site', READ1_SITE, 'r1'),
    role('Footprint insert'),
    role('Copied anchor', length_bp=2),
    Segment('Copied oligo(dT)', revcomp(POLY_T), 'polyt'),
    Segment('Index-side primer contact', INDEX_CONTACT, 'r2'),
    INDEX_WINDOW,
    Segment('Copied P7', revcomp(P7), 'p7'),
), name='Indexed TCP-seq footprint library')
SEQ_PRIMERS = (
    sp.custom('Read 1', 'Inferred TruSeq Small RNA Read 1 contact', READ1_SITE, NATIVE_ACQUISITION,
              'Computed from the published split primer and PCR junction.'),
    sp.custom('Index 1 (i7)', 'Candidate Small RNA index contact', INDEX_CONTACT,
              'Published indexed PCR arm; Illumina TruSeq Small RNA guide 15004197 v02'),
)


def footprint_rt_view(*, extended=False):
    """Place the published primer on an inferred full poly(A) contact window."""
    target = Segment('Poly(A) contact window', revcomp(POLY_T), inferred=True)
    view = Scene()
    view.strand('RNA template', (role('Footprint RNA'), target, role('Remaining poly(A)')),
                label='Representative polyadenylated footprint')
    parts = (*RT_PRIMER, FOOTPRINT_COPY) if extended else RT_PRIMER
    view.anneal('cDNA' if extended else 'RT primer', parts,
                to='RNA template', pair=('Oligo(dT)', target.name),
                unpaired=tuple(part.name for part in parts if part.name != 'Oligo(dT)'),
                mod5='P', label='Footprint first strand' if extended else 'Split-adaptor RT primer')
    return view


def protocol_graph():
    b=B('TCP-seq source-qualified applied footprint frontend and PDD inventory',AUTHORITY,'Source live yeast with translating ribosomes and initiating SSU; biological growth/genotype and exact cell input unassembled');g=b.g
    g.add_source_item(SourceItem('selected_scope','Discussion 2a describes in vivo fixation, initial translating-complex sedimentation and cDNA-based PDD.',
                                 'The defining Methods give the native yeast preparation conditions. The observed 19–75 nt scanning footprints do not establish an upstream size cut.'))
    b.op('fix','Crosslink translating and initiating complexes on yeast mRNA',S.CROSS_LINKING,
         (b.stock('formaldehyde','Freshly depolymerized paraformaldehyde'),
          b.cond('fix_conditions','Add 0.1 volumes of 30% w/v paraformaldehyde for 20 min total fixation')),
         product='Fixed translation-complex preparation')
    b.op('prepare_yeast_lysate', 'Quench, cryogrind and clarify the fixed yeast lysate', S.EXTRACTION,
         (b.cond('yeast_quench_and_lysis', 'Glycine stop, liquid nitrogen grinding and chilled clarification'),),
         product='Clarified fixed yeast lysate for sedimentation', source=FOOTPRINT_PREP_SOURCE)
    sediment=g.product('translation_sediment','First-sedimentation pellet: complexes sedimenting at 80S or faster',K.MOLECULAR)
    other=g.product('initial_nonselected','Nonselected first-sedimentation fraction including completely untranslated mRNA/freeSSU classes; quantities and fate unassigned',K.MOLECULAR)
    g.react('first_sediment','Sediment translating mRNA complexes',S.CLEANUP,((b.x,R.TEMPLATE),b.cond('sediment_conditions','10–20% sucrose gradient, retaining the pellet at 80S or faster')),(sediment,other));g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Excluded from selected preparation; physical fate not assigned.'));b.x=sediment
    rnase = g.input('footprint_rnase', 'E. coli RNase I (Ambion)', K.CATALYST)
    digested = g.product('footprint_digest', 'Digested preparation with retained RNA–complex classes',
                         K.MOLECULAR)
    g.react('footprint_digest_reaction', 'Digest exposed RNA before fractionation', S.DIGESTION,
            ((b.x, R.TEMPLATE), (rnase, R.CATALYST)), (digested,),
            source='Archer et al. 2016, Methods, Polysome isolation and digestion')
    fractionation = g.input('footprint_fractionation', '7.5–30% sucrose sedimentation-velocity gradient',
                            K.CONDITION)
    ssu = g.product('ssu_footprints', 'Selected SSU-associated protected RNA fraction', K.MOLECULAR)
    rib = g.product('ribosome_footprints', 'Other ribosome-associated protected RNA fraction', K.MOLECULAR)
    g.react('footprint_fractions', 'Separate SSU and ribosome-associated fractions', S.CLEANUP,
            ((digested, R.TEMPLATE), (fractionation, R.CONDITION)), (ssu, rib),
            source='Archer et al. 2016, Methods, Separation of RNase-liberated complexes')
    g.mark_terminal(Terminal(rib.id, Disposition.UNRESOLVED,
                             'Other ribosome-fraction library outside the selected SSU trace.'))
    organic = g.input('footprint_extraction', 'Hot acid–phenol footprint extraction',
                      K.CONDITION, inferred=True, source=FOOTPRINT_PREP_SOURCE)
    rna = g.product('ssu_rna', 'Representative recovered SSU footprint RNA',
                    K.MOLECULAR, inferred=True)
    residue = g.product('ssu_extraction_residue', 'Material outside the recovered RNA fraction',
                        K.MOLECULAR, inferred=True)
    g.react('recover_footprint_rna', 'Reverse crosslinks and recover SSU footprint RNA',
            S.CLEANUP, ((ssu, R.TEMPLATE), (organic, R.CONDITION)),
            (rna, residue), source=FOOTPRINT_PREP_SOURCE)
    g.mark_terminal(Terminal(residue.id, Disposition.UNRESOLVED,
                             'Outside the recovered RNA sample.'))
    body = Segment('Footprint RNA', '[variable footprint RNA]', placeholder=True)
    repaired_view = Scene()
    repaired_view.strand('footprint', [body], mod3='OH',
                         label='End-repaired footprint RNA')
    kinase = g.input('footprint_end_repair_enzyme', 'T4 polynucleotide kinase',
                     K.CATALYST, inferred=True, source=FOOTPRINT_PREP_SOURCE)
    repaired = g.product('ssu_rna_end_repaired', 'Recovered RNA with repaired 3′ hydroxyl ends',
                         K.MOLECULAR, state=repaired_view, inferred=True)
    g.react('repair_footprint_rna', 'Remove 3′ phosphate before polyadenylation',
            S.END_REPAIR, ((rna, R.TEMPLATE), (kinase, R.CATALYST)),
            (repaired,), source=FOOTPRINT_PREP_SOURCE)
    tail_view = Scene()
    tail_view.strand('footprint', [body, Segment('Added poly(A) window', revcomp(POLY_T), inferred=True),
                                  role('Remaining poly(A)')],
                     label='INFERRED — selected tailed RNA, tail length unassigned')
    polymerase = g.input('footprint_tail_enzyme', 'E. coli poly(A) polymerase',
                         K.CATALYST, inferred=True, source=FOOTPRINT_PREP_SOURCE)
    atp = g.input('footprint_tail_atp', 'ATP for the poly(A) polymerase reaction',
                  K.MOLECULAR, inferred=True, source=FOOTPRINT_PREP_SOURCE)
    tailed = g.product('ssu_rna_tailed', 'Tailed footprint RNA in the reaction mixture',
                       K.MOLECULAR, state=tail_view, inferred=True)
    g.react('tail_footprint_rna', 'Add a 3′ poly(A) tail to the footprint RNA',
            S.TAILING, ((repaired, R.TEMPLATE), (polymerase, R.CATALYST),
                        (atp, R.STRUCTURAL)), (tailed,), source=FOOTPRINT_PREP_SOURCE)
    cleanup = g.input('footprint_tail_cleanup', 'Ethanol precipitation and resuspension after tailing',
                      K.CONDITION, inferred=True, source=FOOTPRINT_PREP_SOURCE)
    recovered_rna = g.product('ssu_rna_prepared', 'Recovered polyadenylated RNA for cDNA preparation',
                              K.MOLECULAR, state=tail_view, inferred=True)
    tail_residue = g.product('ssu_tail_recovery_residue', 'Material outside the collected RNA preparation',
                             K.MOLECULAR, inferred=True)
    g.react('recover_tailed_rna', 'Recover the tailed RNA fraction',
            S.CLEANUP, ((tailed, R.TEMPLATE), (cleanup, R.CONDITION)),
            (recovered_rna, tail_residue), source=FOOTPRINT_PREP_SOURCE)
    g.mark_terminal(Terminal(tail_residue.id, Disposition.UNRESOLVED,
                             'Composition and later fate are unassigned.'))
    ordered_rt = Scene()
    ordered_rt.strand('primer', RT_PRIMER, mod5='P', label='Published phosphorylated split-adaptor primer')
    primer = g.input('split_rt_primer', 'Phosphorylated split-adaptor oligo(dT) primer',
                     K.OLIGO, state=ordered_rt, source=FOOTPRINT_RT_SOURCE)
    primed = g.product('footprint_rt_primed', 'Selected footprint RNA with the primer annealed',
                       K.MOLECULAR, state=footprint_rt_view(), inferred=True)
    g.react('anneal_footprint_rt_primer', 'INFERRED — anneal the oligo(dT) part of the split-adaptor primer',
            S.HYBRIDIZATION, ((recovered_rna, R.TEMPLATE), (primer, R.STRUCTURAL)),
            (primed,), source=FOOTPRINT_RT_SOURCE)
    rt = g.input('footprint_rt_enzyme', 'SuperScript III', K.CATALYST, inferred=True,
                 source=FOOTPRINT_RT_SOURCE)
    dntps = g.input('footprint_rt_dntps', 'dNTPs for first-strand synthesis', K.MOLECULAR,
                    inferred=True, source=FOOTPRINT_RT_SOURCE)
    cdna = g.product('footprint_first_strand', 'Representative first-strand cDNA and RNA template',
                     K.MOLECULAR, state=footprint_rt_view(extended=True), inferred=True)
    g.react('reverse_transcribe_footprint', 'INFERRED — extend the annealed split-adaptor primer',
            S.REVERSE_TRANSCRIPTION, ((primed, R.TEMPLATE), (primed, R.SELF_PRIMER),
                                     (rt, R.CATALYST), (dntps, R.STRUCTURAL)),
            (cdna,), source=FOOTPRINT_RT_SOURCE)
    b.x = cdna
    # Both ordered adapter arms stay on the original ssDNA through closure.
    cdna_parts = tuple(cdna.state.strands["cDNA"].segs)
    linear_cdna = Scene()
    linear_cdna.strand("linear cDNA", cdna_parts, mod5="P",
                      label="Representative split-adaptor first-strand cDNA")
    linear_cdna.strand("RNA remnants", [role("RNA digestion fragments; carryover unassigned")])
    after_exonuclease = footprint_rt_view(extended=True)
    after_exonuclease.strand("primer remnants", [role("Primer digestion products and residual free primer")])
    b.op("digest_excess_primer", "Digest excess split-adaptor primer with exonuclease I",
         S.DIGESTION, (b.stock("exonuclease_i", "E. coli exonuclease I", K.CATALYST, R.CATALYST),),
         state=after_exonuclease, product="First-strand cDNA with primer digestion products")
    b.op("stop_exonuclease", "Quench the exonuclease reaction with EDTA", S.QUENCHING,
         (b.cond("exonuclease_stop", "EDTA"),), state=b.x.state, changes_molecule=False)
    b.clean("remove_residual_primer", "Recover cDNA with AMPure XP", state=cdna.state)
    b.op("digest_residual_rna", "Heat and treat the recovered cDNA with RNase A/T",
         S.DIGESTION, (b.stock("rnase_at", "RNase A/T mix", K.CATALYST, R.CATALYST),),
         state=linear_cdna, product="Closure-ready cDNA and RNA digestion remnants")
    circularized = closed_circle(
        "Source circularized footprint cDNA",
        cdna_parts,
    )
    b.op('cdna_boundary', 'Circularize single-stranded footprint cDNA', S.CIRCULARIZATION,
         (b.stock('cdna_supplies', 'CircLigase II', K.CATALYST, R.CATALYST),
          b.cond('circle_conditions', 'CircLigase II buffer, manganese and betaine')),
         product='Circularized SSU-footprint cDNA and unassigned reaction remnants',
         state=circularized, geometry=CircularizationGeometry.known(
             'single-strand intramolecular ligation',
             statement='The study circularizes first-strand cDNA made with a phosphorylated '
                       'split-adaptor primer. Exact bases at the closure vary with the insert.'),
         source=NATIVE_PDD_SOURCE)
    b.op("stop_circularization", "Stop the closure reaction with EDTA and heat", S.QUENCHING,
         (b.cond("circle_stop", "EDTA and heat"),), state=circularized, changes_molecule=False)
    b.clean("recover_circular_cdna", "Recover circular cDNA with AMPure XP before PDD",
            state=circularized)
    probes=[]
    for j,(name,seq) in enumerate(PROBES.items()):probes.append(b.stock('pdd_probe_'+str(j),name+' sourceTable3 DNA PDD probe',K.OLIGO,R.STRUCTURAL,state=oligo(seq,name)))
    # Table3 records actual probe sequences but not original physical stock packaging or selected-library per-probe doses.
    probe_sequence = PROBES['18S-1']
    paired = Scene()
    paired.strand('target', [Segment('regional 18S cDNA target',
                                     revcomp(probe_sequence), inferred=True)])
    paired.anneal('probe', [Segment('18S-1', probe_sequence)], to='target',
                  pair=('18S-1', 'regional 18S cDNA target'))
    hybridized = g.product('pdd_hybridized', 'Unbound circles and regional probe-bound target',
                           K.MOLECULAR, state=Drawing(tuple(circularized.rows() + paired.rows())))
    g.react('pdd_hybridize', 'INFERRED — regional 18S-1 pairing before cDNA degradation',
            S.HYBRIDIZATION, ((b.x, R.TEMPLATE), *probes), (hybridized,))
    b.x = hybridized
    fragments = Scene()
    fragments.strand('digested class', (role('Cleaved probe-paired cDNA'),))
    fragments.note('digested class', 'Fragment ends and cleavage completeness are unassigned.')
    digestion = Drawing(tuple(circularized.rows() + fragments.rows()))
    b.op('pdd', 'Digest probe-paired cDNA with duplex-specific nuclease', S.DIGESTION,
         inputs=(b.stock('pdd_supplies', 'Evrogen duplex-specific nuclease named in the defining Methods', K.CATALYST, R.CATALYST),),
         state=digestion, source=NATIVE_PDD_SOURCE,
         product='PDD-treated cDNA mixture with digestion products and residual cDNA')
    stop = g.input('pdd_stop_solution', 'EDTA nuclease stop solution', K.CONDITION)
    stopped = g.product('pdd_stopped', 'Quenched digest with cDNA and digestion products',
                        K.MOLECULAR, state=digestion)
    g.react('pdd_stop', 'stop the duplex-specific nuclease reaction', S.QUENCHING,
            ((b.x, R.TEMPLATE), (stop, R.CONDITION)), (stopped,), source=NATIVE_PDD_SOURCE)
    extraction = g.input('pdd_extraction', 'Phenol–chloroform extraction',
                         K.CONDITION)
    retained_view = circularized
    aqueous = g.product('pdd_aqueous', 'Transferred cDNA-containing aqueous fraction',
                        K.MOLECULAR, state=retained_view)
    residual = g.product('pdd_extraction_residual', 'Untransferred mixture after extraction',
                         K.MOLECULAR)
    g.react('pdd_recover_aqueous', 'extract and transfer the cDNA-containing phase',
            S.CLEANUP, ((stopped, R.TEMPLATE), (extraction, R.CONDITION)), (aqueous, residual),
            source=NATIVE_PDD_SOURCE)
    g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                             'Excluded from the selected PCR preparation; later fate unresolved.'))
    filtration = g.input('pdd_filtration', 'Micro Bio-Spin P-6 gel filtration before PCR',
                         K.CONDITION)
    recovered = g.product('pdd_recovered', 'Gel-filtered cDNA preparation entering library finish',
                          K.MOLECULAR, state=aqueous.state)
    other = g.product('pdd_filtration_residual', 'Material outside the collected filtrate',
                      K.MOLECULAR)
    g.react('pdd_gel_filter', 'recover the gel-filtered cDNA preparation',
            S.CLEANUP, ((aqueous, R.TEMPLATE), (filtration, R.CONDITION)), (recovered, other),
            source=NATIVE_PDD_SOURCE)
    g.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED,
                             'Composition and later fate are unassigned.'))
    b.x = recovered
    forward = g.input('finish_forward_primer', 'Published indexed P7 PCR-primer family',
                      K.OLIGO, state=Construct((Segment('P7', P7), INDEX_WINDOW,
                                               Segment('P7-side 3′ contact', RT_P7_ARM))),
                      source=FOOTPRINT_RT_SOURCE)
    reverse = g.input('finish_reverse_primer', 'Published P5 PCR primer',
                      K.OLIGO, state=Segment('P5 PCR primer', PCR_P5), source=FOOTPRINT_RT_SOURCE)
    polymerase = g.input('finish_polymerase', 'Platinum Pfx DNA polymerase',
                         K.CATALYST, source=NATIVE_PDD_SOURCE)
    pcr_conditions = b.cond('library_pcr_conditions', 'ET SSB and typically 12–14 PCR cycles')
    amplified_view = Scene.duplex(tuple(FINAL_LIBRARY), on='Footprint Read 1 site',
                                 unpaired=("Footprint insert'", "Copied anchor'"),
                                 label=FINAL_LIBRARY.name)
    b.op('finish', 'Copy across the closure and amplify with the indexed primer pair', S.PCR,
         inputs=((forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                 (polymerase, R.CATALYST), pcr_conditions),
         product='Amplified duplex with a sample index',
         state=amplified_view,
         geometry=PCRGeometry.single_contact(
             PCR_TEMPLATE_ARC, PCRPrimer('Published P5 PCR primer', PCR_P5, len(PCR_P5_CORE)),
             strand='top', statement='The P5 primer starts on the original ssDNA circle. '
             'Extending across the closure creates the complementary target for the indexed P7 primer. '
             'The spacer separates the outside of the two sites.'),
         source=FOOTPRINT_RT_SOURCE)
    pool = b.stock('peer_indexed_libraries', 'Other separately indexed libraries', role=R.TEMPLATE)
    b.op('pool_indexed_libraries', 'Equalize and pool separately amplified libraries', S.POOL,
         (pool,), state=amplified_view, product='Pool carrying the illustrated yeast SSU library',
         changes_molecule=False, source=NATIVE_PDD_SOURCE)
    b.clean('select_library_inserts', 'Gel-select the pooled library for 10–250 nt inserts',
            state=amplified_view)
    b.clean('elute_library_from_gel', 'Recover the selected DNA from the agarose through a cellulose acetate filter',
            state=amplified_view)
    b.clean('recover_selected_library', 'Extract and precipitate the DNA from the gel eluate',
            state=amplified_view)
    gel_recovered = b.x
    qc_sample = g.product('library_qc_sample', 'Aliquot of recovered DNA for capillary electrophoresis',
                          K.QC, state=gel_recovered.state)
    retained = g.product('library_qc_retained', 'Recovered indexed DNA retained for sequencing',
                         K.MOLECULAR, state=gel_recovered.state)
    g.react('allocate_library_qc', 'Retain the library and take an aliquot for quality control',
            S.SPLIT, ((gel_recovered, R.TEMPLATE),), (retained, qc_sample),
            changes_molecule=False, source=NATIVE_PDD_SOURCE)
    chip = b.cond('library_qc_chip', 'Agilent High Sensitivity DNA chip')
    qc_result = g.product('library_qc_trace', 'Capillary electrophoresis trace', K.QC)
    g.react('assess_library_size', 'Check the recovered library by capillary electrophoresis',
            S.GENERIC, ((qc_sample, R.TEMPLATE), chip), (qc_result,),
            changes_molecule=False, source=NATIVE_PDD_SOURCE)
    g.mark_terminal(Terminal(qc_result.id, Disposition.QC, 'Reported analytical quality check.'))
    b.x = retained
    b.aliquot('loading', 'Selected sequencing allocation; amount unassigned')
    library = g.product('library', 'Sequenced SSU footprint-duplex family', K.LIBRARY,
                        state=amplified_view)
    sequencer = b.cond('hiseq_context', 'HiSeq 2500, single-end 150 nt')
    g.react('load_library', 'Load the indexed pool for single-end acquisition', S.GENERIC,
            ((b.x, R.TEMPLATE), sequencer), (library,), changes_molecule=False, source=NATIVE_ACQUISITION)
    g.sequence(library, SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS, acquired_roles=('Read 1',),
        read_lengths={'Read 1': 150}, read_uses={'Read 1': 'include'},
        unassigned_roles=('Index 1 (i7)',),
        limitation='The published orders establish both flow-cell ends and a six-base sample index. '
                   'The selected index member and Index 1 acquisition remain unassigned.'))
    return _publication_coverage(g)


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    from zipfile import ZipFile
    import xml.etree.ElementTree as E
    c=Check();g=protocol_graph()
    c('First physical sediment follows fixed-lysate clarification',g.steps['first_sediment'].inputs[0].material,'prepare_yeast_lysate_product')
    c('Nonselected first fraction not invented discard',g.terminals['initial_nonselected'].disposition,Disposition.UNRESOLVED)
    c('RNA recovery takes the selected SSU fraction',g.steps['recover_footprint_rna'].inputs[0].material,'ssu_footprints')
    c('RT priming takes the recovered tailed RNA',g.steps['anneal_footprint_rt_primer'].inputs[0].material,'ssu_rna_prepared')
    c('Ribosome alternative not pooled',g.terminals['ribosome_footprints'].disposition,Disposition.UNRESOLVED)
    c('All Table3 probes actual contributors',sum(i.material.startswith('pdd_probe_') for i in g.steps['pdd_hybridize'].inputs),len(PROBES))
    c('PDD targets recovered circular cDNA',g.steps['pdd_hybridize'].inputs[0].material,'recover_circular_cdna_kept')
    c('No invented19–75 size selection',any(s.kind==S.SAMPLING for s in g.steps.values()),False)
    c('Loading remainder retained','loading_remainder' in g.terminals,True)
    c('Indexed DNA enters the recovery workup as the gel eluate',
      g.steps['recover_selected_library'].inputs[0].material, 'elute_library_from_gel_kept')
    c('Quality control has a separate aliquot of the retained sequencing library',
      (g.steps['loading'].inputs[0].material, g.steps['assess_library_size'].inputs[0].material),
      ('library_qc_retained', 'library_qc_sample'))
    p=sources_root()/Path(__file__).resolve().parents[1].name/'nature18647_41586_2016_BFnature18647_MOESM90_ESM.xlsx'
    if have(c,Source(p,'https://doi.org/10.1038/nature18647')):
        ns={'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
        with ZipFile(p) as z:
            ss=[''.join(x.itertext()) for x in E.fromstring(z.read('xl/sharedStrings.xml')).findall('m:si',ns)]
            original={}
            for r in E.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('m:sheetData/m:row',ns):
                vals={}
                for cell in r.findall('m:c',ns):
                    v=cell.find('m:v',ns)
                    if v is not None:vals[cell.attrib['r']]=''.join(ss[int(v.text)].split()) if cell.attrib.get('t')=='s' else v.text
                names=[v for v in vals.values() if v.startswith(('18S-','25S-','5.8S-','5S-'))]
                if names:original[names[0]]=next(v for k,v in vals.items() if k.startswith('D'))
            for name,seq in PROBES.items():c('Whole originalTable3 ordering '+name,seq,original[name])
    c('Source-qualified publication gate',g.publication_problems(),[]);c.report()


def _cover_reviewed_targets(g,groups):
 """Assign only the literal curator-reviewed targets declared below."""
 for source,targets in groups:
  for target in targets:
   key='reviewed_'+target
   label=g.materials[target].label if target in g.materials else g.steps[target].label
   g.add_source_item(SourceItem(key,label,source));g.cover_source_item(SourceCoverage(key,'modelled',target))

PAGE_FILE='tcp-seq.html'
SOURCE_TARGETS=(
 ('Published 2016 Methods and Supplementary Discussion §2a; native yeast fixation and footprinting.',
  ('source','formaldehyde','fix_conditions','fix','yeast_quench_and_lysis','prepare_yeast_lysate','sediment_conditions','first_sediment','footprint_rnase','footprint_digest_reaction','footprint_fractionation','footprint_fractions','cdna_supplies','cdna_boundary')),
 ("Archer et al. 2016 Methods, amplification, sequencing and read processing.",
  ('finish_forward_primer', 'finish_reverse_primer', 'finish_polymerase',
   'finish', 'library_pcr_conditions', 'peer_indexed_libraries', 'pool_indexed_libraries',
   'select_library_inserts', 'select_library_inserts_condition', 'elute_library_from_gel',
   'elute_library_from_gel_condition', 'recover_selected_library', 'recover_selected_library_condition',
   'allocate_library_qc', 'library_qc_chip', 'assess_library_size', 'loading',
   'hiseq_context', 'load_library', 'library')),
 (NATIVE_PDD_SOURCE, ('exonuclease_i', 'digest_excess_primer', 'exonuclease_stop', 'stop_exonuclease',
                      'remove_residual_primer_condition', 'remove_residual_primer', 'rnase_at',
                      'digest_residual_rna', 'circle_conditions', 'circle_stop', 'stop_circularization',
                      'recover_circular_cdna_condition', 'recover_circular_cdna', 'pdd_supplies', 'pdd')),
 ('Archer et al. 2014 PDD Fig. 1C and Methods; TCP-seq Table 3 supplies the representative 18S-1 probe.', ('pdd_hybridize', 'pdd_hybridized')),
 (FOOTPRINT_PREP_SOURCE,
  ('footprint_extraction', 'recover_footprint_rna', 'footprint_end_repair_enzyme',
   'repair_footprint_rna', 'footprint_tail_enzyme', 'footprint_tail_atp',
   'tail_footprint_rna', 'footprint_tail_cleanup', 'recover_tailed_rna')),
 (FOOTPRINT_RT_SOURCE,
  ('split_rt_primer', 'anneal_footprint_rt_primer', 'footprint_rt_enzyme',
   'footprint_rt_dntps', 'reverse_transcribe_footprint')),
 (NATIVE_PDD_SOURCE,
  ('pdd_stop_solution', 'pdd_stop', 'pdd_stopped', 'pdd_extraction', 'pdd_recover_aqueous',
   'pdd_aqueous', 'pdd_extraction_residual', 'pdd_filtration', 'pdd_gel_filter', 'pdd_recovered',
   'pdd_filtration_residual')),
 ('Published2016Table3MOESM90 originalA4:D53: all50wholeDNA PDDprobeorders, sourceIDsretained; actualdose/stockpackaging/occupiedsitesunassigned.',
  ('pdd_probe_0', 'pdd_probe_1', 'pdd_probe_2', 'pdd_probe_3', 'pdd_probe_4', 'pdd_probe_5', 'pdd_probe_6', 'pdd_probe_7', 'pdd_probe_8', 'pdd_probe_9', 'pdd_probe_10', 'pdd_probe_11', 'pdd_probe_12', 'pdd_probe_13', 'pdd_probe_14', 'pdd_probe_15', 'pdd_probe_16', 'pdd_probe_17', 'pdd_probe_18', 'pdd_probe_19', 'pdd_probe_20', 'pdd_probe_21', 'pdd_probe_22', 'pdd_probe_23', 'pdd_probe_24', 'pdd_probe_25', 'pdd_probe_26', 'pdd_probe_27', 'pdd_probe_28', 'pdd_probe_29', 'pdd_probe_30', 'pdd_probe_31', 'pdd_probe_32', 'pdd_probe_33', 'pdd_probe_34', 'pdd_probe_35', 'pdd_probe_36', 'pdd_probe_37', 'pdd_probe_38', 'pdd_probe_39', 'pdd_probe_40', 'pdd_probe_41', 'pdd_probe_42', 'pdd_probe_43', 'pdd_probe_44', 'pdd_probe_45', 'pdd_probe_46', 'pdd_probe_47', 'pdd_probe_48', 'pdd_probe_49',)),
)
def _publication_coverage(g):
 g.cover_source_item(SourceCoverage('selected_scope','modelled','pdd'))
 _cover_reviewed_targets(g,SOURCE_TARGETS)
 return g.require_publishable()

def render_page():
    from chemdraw import protocol_graph_panels
    from page import head, info, table
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph().require_publishable()
    readout = SequencingReadout(
        'library', caption='Indexed yeast SSU footprint library',
        reads=(SourceRead('Read 1', 150,
                          'Footprint in transcript orientation, then the copied anchor and poly(A) '
                          'if the read crosses the insert.', 'include'),),
        after_html='<p>Adapter trimming removes the oligo(dT)-derived poly(A) tract before '
                   'mapping the protected fragment. The 10–250 nt gel selection applies '
                   'to the insert. The 19–75 nt scanning footprints are a reported result.</p>',
    )
    return assemble_page(graph, [
        head('TCP-seq — translation-complex footprint preparation'),
        '<main class="wrap" data-protocol-complete="true" '
        'data-check-reaction-output-sequence="true"><h1>TCP-seq</h1>',
        info('<a href="https://doi.org/10.1038/nature18647">Archer et al. (2016)</a>.'),
        '<p>TCP-seq maps RNA fragments protected by translating or scanning complexes. '
        'This route follows the yeast small-subunit fraction. RNase I digestion and '
        'sucrose fractionation precede recovery of the footprint RNA.</p>',
        '<h2>Footprint library preparation</h2>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ('ssu_rna_tailed', 'ssu_rna_end_repaired'),
            ('footprint_first_strand', 'ssu_rna_prepared'),
            ('cdna_boundary_product', 'digest_residual_rna_product'),
            ('pdd_product', 'recover_circular_cdna_kept'),
            ('loading_selected', 'pdd_recovered'),
        )),
        readout.render(graph),
        info('Table 3 labels the final probe “5S-1” and lists “5.8S rRNA” as its target. '
             'The order is retained as printed and target identity remains open.'),
        '<details><summary>Published RT, PCR and depletion oligos</summary>',
        table(('Reagent', 'Order 5′→3′'), (
            ('Split-adaptor RT primer', '/5Phos/' + RT_P5_ARM + '/iSp9/' + RT_P7_ARM + POLY_T + 'VN'),
            ('P5 PCR primer', PCR_P5),
            ('Indexed P7 PCR-primer family', PCR_P7),
        )),
        table(('Source ID', 'Whole DNA order'), tuple(PROBES.items())),
        '</details><p class="research-notes"><a href="01_tcp-seq.html">Research notes</a></p></main>',
    ])


if __name__=='__main__':selftest()
