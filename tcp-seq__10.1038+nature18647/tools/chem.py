"""Private source-qualified partial molecular preparation; no full chemistry/absence audit."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import SourceCoverage
from protocol_model import closed_circle, role
from circular import CircularizationGeometry
from pcr import PCRGeometry
from chemdraw import Scene, Segment, revcomp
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
        y=self.g.product(key+'_selected','Actual selected allocation: '+label,K.MOLECULAR);r=self.g.product(key+'_remainder','Untransferred stock; amount and later fate unassigned',K.MOLECULAR)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r))
        if qc:self.g.mark_terminal(Terminal(y.id,Disposition.QC,label));self.x=r
        else:self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'Untransferred stock retained as unresolved, no invented discard.'));self.x=y
        return self.x
    def finish(self,label,limitation):
        y=self.g.product('library',label,K.LIBRARY);self.g.react('load_library','Selected loading allocation, whole product unassembled',S.GENERIC,((self.x,R.TEMPLATE),),(y,),changes_molecule=False);self.g.sequence(y,SequencingPlan(limitation=limitation));return y

def oligo(seq,name):
    sc=Scene();sc.strand('DNA',[Segment(name,seq)]);return sc

PROBES={'18S-1': 'CTGGTTGATCCTGCCAGTAGTCATATGCTTGTC', '18S-2': 'CAAAGATTAAGCCATGCATGTCTAAGTATAAGC', '18S-3': 'CAGTGAAACTGCGAATGGCTCATTAAATCAG', '18S-4': 'CATGGTATAACTGTGGTAATTCTAGAGCTAATACATGC', '18S-5': 'TGGAAGAGATGTATTTATTAGAT', '18S-6': 'TGATGATTCATAATAACTTTTCGAATCGCATGGC', '18S-7': 'TGGCGATGGTTCATTCAAATTTCTGCCCTATCAACTT', '18S-8': 'TCCTAATTCAGGGAGGTAGTGACAATAAATAACGA', '18S-9': 'TACCTTAACGAGGAACAATTGGAGGGCAAGTC', '18S-10': 'GGGCAAGTCTGGTGCCAGCAGCCGCGGTAATTCCAGCTCC', '18S-11': 'TTCCAACGGGGCCTTT', '18S-12': 'TTGAAAAAATTAGAGTGTTCAAAGCAGGCGT', '18S-13': 'TTGCTCGAATATATTAGCATGGAATAATAGAAT', '18S-14': 'ATGATTAATAGGGACGGTCGGGGGCAT', '18S-15': 'TGCCAAGGACGTTTTCATTAATCAAGAACGA', '18S-16': 'ACTATGCCGACTAGGGATCGGGTGGTGTT', '18S-17': 'CCCACTCGGCACCTTACGAGAAATCAAAGTCTT', '18S-18': 'AGGTCCAGACACAATAAGGATTGACAGAT', '18S-19': 'AGTTGGTGGAGTGATTTGT', '18S-20': 'CGCTACACTGACGGAGCCAGCGAGT', '18S-21': 'GATTGAATGGCTTAGTGAGGCCTCAGGATC', '18S-22': 'AGCGGAGAATTTGGACAAACTTGGTCATT', '18S-23': 'ACCTGCGGAAGGATCATTA', '18S-24': 'ACCTGCGGAAGGATCATTAAAAAAA', '25S-1': 'GACCTCAAATCAGGTAGGAGTACCCGCTGAACT', '25S-2': 'GGAAAAGAAACCAACCGGGATTGCCTTAG', '25S-3': 'CTTGGAACAGGACGTCATAGAGGGTGAGAATC', '25S-4': 'AGAGTCGAGTTGTTTGGGAATGCAGCTCTAAGT', '25S-5': 'CAGTGATGGAAAGATGAAAAGAACTTTGAAAAG', '25S-6': 'GCCAGCATCAGTTTTGGTGGCAGGAT', '25S-7': 'AATACTGCCAGCTGGGACTGAGGACTG', '25S-8': 'TCTAACGTCTATGCGAGTGTTTGGGTGTAAAAC', '25S-9': 'CAAGAGGTGCACAATCGACCGATCCTGA', '25S-10': 'ATCGAACCATCTAGTAGCTGGTTCCTGCCGAAGT', '25S-11': 'ACGTAGAGTTAAGGTGCCGGAATACACGCTC', '25S-12': 'GGACGTGGGTTAGTCGATC', '25S-13': 'GGATTCTTCACGGTAACGTAACTGAATG', '25S-14': 'CAGCTTATCACCCCGGAATTGGTTTA', '25S-15': 'CCGGAGATGGGGTCTT', '25S-16': 'GCTTGTGACGGCCCGTGAAAATCCACAGGAAGG', '25S-17': 'TCCACAGGAAGGAATAGTTTTCATGCCAGGTCGTAC', '25S-18': 'TCAAAGTGAAGAAATTCAACCAAGCGCGGGTAA', '25S-19': 'GAGGGTGTAGAATAAGTGGGAGCTTCGGCGC', '25S-20': 'CACGTTCTAGCATTCAAGGTCCC', '25S-21': 'ATACCGAAGCAGAATTCGGTAAGCGTTGGATTGT', '25S-22': 'GATGGATACGAATAAGGCGTC', '25S-23': 'TGCTGGCGAATTGCAATGTC', '25S-24': 'AATCATTTGTATACGACTTAGATGTACAACGGG', '5.8S-1': 'GGGCATGCCTGTTTGAGCGTCATT', '5S-1': 'ACGCGAAACTCAGGTGCTGCAATCT'}
AUTHORITY = (
    "Archer et al. 2016, defining Methods, Supplementary Discussion section 2a and "
    "Supplementary Table 3. The 2017 detailed protocol supplements inferred diagrams "
    "whose complete historical molecular geometry is still unassembled."
)
NATIVE_PDD_SOURCE = "Archer et al. 2016 Methods, probe-directed degradation and cDNA recovery."
NATIVE_ACQUISITION = (
    "Archer et al. 2016 Methods report 150 nt single-end reads on HiSeq 2500. "
    "Exact index acquisition and whole-library primer landing sites are unassembled."
)
FOOTPRINT_PREP_SOURCE = (
    "Shirokikh et al. 2017, DOI 10.1038/nprot.2016.189, steps 63–72 and 73–86; "
    "conditional precursor preparation for the 2016 SSU route."
)

FOOTPRINT_RT_SOURCE = (
    "Shirokikh et al. 2017, DOI 10.1038/nprot.2016.189, Library construction overview "
    "and steps 87–94; conditional application to the 2016 SSU route."
)


def footprint_rt_view(*, extended=False):
    """Regional annealing reference without assigning an exact study RT oligo."""
    target = Segment('Selected poly(A) contact window', 'AAAA', inferred=True)
    primer = Segment('Selected oligo(dT) window', revcomp(target.top), inferred=True)
    upstream = Segment('Upstream footprint RNA', 'X' * 24, placeholder=True)
    tail = Segment('PCR arm and internal spacer outside the contact', '[arm and spacer]',
                   placeholder=True)
    extension = [Segment('Remaining cDNA copy', 'X' * 24, placeholder=True,
                         inferred=True)] if extended else []
    view = Scene()
    view.strand('RNA template', [upstream, target],
                label='INFERRED — representative tailed RNA footprint')
    view.anneal('cDNA' if extended else 'RT primer', [tail, primer, *extension],
                to='RNA template', pair=(primer.name, target.name), unpaired=(tail.name,),
                label='INFERRED — selected first-strand copy' if extended
                else 'INFERRED — split-adaptor primer annealing window')
    return view


def protocol_graph():
    b=B('TCP-seq source-qualified applied footprint frontend and PDD inventory',AUTHORITY,'Source live yeast with translating ribosomes and initiating SSU; biological growth/genotype and exact cell input unassembled');g=b.g
    g.add_source_item(SourceItem('selected_scope','Discussion2a says we elected in-vivo formaldehyde fixation; introduced first sedimentation requiring at least one translating ribosome; used cDNA-based PDD without stringent footprint size selection or RNA-level rRNA removal.','Exact fixation dose, footprint nuclease/digestion/fractionation, adapter/RT/PCR/readout chemistry remain unassembled. Prior report1–3percent is not imported as an executed TCP dose. Observed19–75nt is not a physical selection window.'))
    b.op('fix','Source applied in-vivo formaldehyde crosslinking immobilizes initiating SSU on mRNA',S.CROSS_LINKING,(b.stock('formaldehyde','Actual source formaldehyde molecular contributor; dose/time/source executed conditions unassigned'),b.cond('fix_conditions','Source in-vivo formaldehyde fixation; exact executed concentration/time unassembled')),product='Actual fixed translation-complex preparation; crosslink sites and molecular stoichiometry unassembled')
    sediment=g.product('translation_sediment','Actual first-ultracentrifugation sediment: mRNAs carrying at least one translating ribosome, with associated complexes',K.MOLECULAR)
    other=g.product('initial_nonselected','Nonselected first-sedimentation fraction including completely untranslated mRNA/freeSSU classes; quantities and fate unassigned',K.MOLECULAR)
    g.react('first_sediment','Source introduced first ultracentrifugation to enrich translating mRNPs',S.CLEANUP,((b.x,R.TEMPLATE),b.cond('sediment_conditions','Actual centrifugation setup/fraction cut/conditions unassembled')),(sediment,other));g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Excluded from selected preparation; physical fate not assigned.'));b.x=sediment
    rnase = g.input('footprint_rnase', 'Source footprinting RNase; precise reagent unassigned', K.CATALYST)
    digested = g.product('footprint_digest', 'Digested preparation with retained RNA–complex classes',
                         K.MOLECULAR)
    g.react('footprint_digest_reaction', 'Digest exposed RNA before fractionation', S.DIGESTION,
            ((b.x, R.TEMPLATE), (rnase, R.CATALYST)), (digested,),
            source='Published Supplementary Discussion, lines 504–509')
    fractionation = g.input('footprint_fractionation', 'Source sedimentation-velocity conditions',
                            K.CONDITION)
    ssu = g.product('ssu_footprints', 'Selected SSU-associated protected RNA fraction', K.MOLECULAR)
    rib = g.product('ribosome_footprints', 'Other ribosome-associated protected RNA fraction', K.MOLECULAR)
    g.react('footprint_fractions', 'Separate SSU and ribosome-associated fractions', S.CLEANUP,
            ((digested, R.TEMPLATE), (fractionation, R.CONDITION)), (ssu, rib),
            source='Published Supplementary Discussion, lines 504–509')
    g.mark_terminal(Terminal(rib.id, Disposition.UNRESOLVED,
                             'Other ribosome-fraction library outside the selected SSU trace.'))
    organic = g.input('footprint_extraction', 'Hot acid–phenol footprint extraction',
                      K.CONDITION, inferred=True, source=FOOTPRINT_PREP_SOURCE)
    rna = g.product('ssu_rna', 'Representative recovered SSU footprint RNA',
                    K.MOLECULAR, inferred=True)
    residue = g.product('ssu_extraction_residue', 'Material outside the recovered RNA fraction',
                        K.MOLECULAR, inferred=True)
    g.react('recover_footprint_rna', 'INFERRED — deblock and recover SSU footprint RNA',
            S.CLEANUP, ((ssu, R.TEMPLATE), (organic, R.CONDITION)),
            (rna, residue), source=FOOTPRINT_PREP_SOURCE)
    g.mark_terminal(Terminal(residue.id, Disposition.UNRESOLVED,
                             'Outside the recovered RNA sample.'))
    body = Segment('Footprint RNA', '[variable footprint RNA]', placeholder=True)
    repaired_view = Scene()
    repaired_view.strand('footprint', [body], mod3='OH',
                         label='INFERRED — end-repaired RNA in the detailed protocol')
    kinase = g.input('footprint_end_repair_enzyme', 'T4 polynucleotide kinase',
                     K.CATALYST, inferred=True, source=FOOTPRINT_PREP_SOURCE)
    repaired = g.product('ssu_rna_end_repaired', 'Recovered RNA with repaired 3′ hydroxyl ends',
                         K.MOLECULAR, state=repaired_view, inferred=True)
    g.react('repair_footprint_rna', 'INFERRED — prepare RNA ends for polyadenylation',
            S.END_REPAIR, ((rna, R.TEMPLATE), (kinase, R.CATALYST)),
            (repaired,), source=FOOTPRINT_PREP_SOURCE)
    tail_view = Scene()
    tail_view.strand('footprint', [body, Segment('Added poly(A) window', 'AAAA', inferred=True)],
                     label='INFERRED — selected tailed RNA, tail length unassigned')
    polymerase = g.input('footprint_tail_enzyme', 'E. coli poly(A) polymerase',
                         K.CATALYST, inferred=True, source=FOOTPRINT_PREP_SOURCE)
    atp = g.input('footprint_tail_atp', 'ATP for the poly(A) polymerase reaction',
                  K.MOLECULAR, inferred=True, source=FOOTPRINT_PREP_SOURCE)
    tailed = g.product('ssu_rna_tailed', 'Tailed footprint RNA in the reaction mixture',
                       K.MOLECULAR, state=tail_view, inferred=True)
    g.react('tail_footprint_rna', 'INFERRED — add a 3′ poly(A) tail to the footprint RNA',
            S.TAILING, ((repaired, R.TEMPLATE), (polymerase, R.CATALYST),
                        (atp, R.STRUCTURAL)), (tailed,), source=FOOTPRINT_PREP_SOURCE)
    cleanup = g.input('footprint_tail_cleanup', 'Aqueous recovery and gel filtration after tailing',
                      K.CONDITION, inferred=True, source=FOOTPRINT_PREP_SOURCE)
    recovered_rna = g.product('ssu_rna_prepared', 'Recovered polyadenylated RNA for cDNA preparation',
                              K.MOLECULAR, state=tail_view, inferred=True)
    tail_residue = g.product('ssu_tail_recovery_residue', 'Material outside the collected RNA preparation',
                             K.MOLECULAR, inferred=True)
    g.react('recover_tailed_rna', 'INFERRED — recover the tailed RNA fraction',
            S.CLEANUP, ((tailed, R.TEMPLATE), (cleanup, R.CONDITION)),
            (recovered_rna, tail_residue), source=FOOTPRINT_PREP_SOURCE)
    g.mark_terminal(Terminal(tail_residue.id, Disposition.UNRESOLVED,
                             'Composition and later fate are unassigned.'))
    primer = g.input('split_rt_primer', 'Split-adaptor oligo(dT) primer in the 2017 detailed protocol',
                     K.OLIGO, inferred=True, source=FOOTPRINT_RT_SOURCE)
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
    # The 2017 reference primer contributes the same left arm and oligo(dT)
    # window to the linear first strand and to the circle substrate.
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
    hybridized = g.product('pdd_hybridized', 'Representative probe-bound cDNA region',
                           K.MOLECULAR, state=paired)
    g.react('pdd_hybridize', 'INFERRED — regional 18S-1 pairing before cDNA degradation',
            S.HYBRIDIZATION, ((b.x, R.TEMPLATE), *probes), (hybridized,))
    b.x = hybridized
    digestion = Scene()
    digestion.strand('digested class', [Segment('Digestion fragments from a probe-paired region',
                                               '[digestion fragments]', placeholder=True)])
    digestion.strand('retained class', [Segment('Residual library cDNA',
                                               '[residual cDNA]', placeholder=True)])
    digestion.note('digested class', 'Fragment end sequences and completeness of cleavage are unassigned.')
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
    retained_view = Scene()
    retained_view.strand("retained cDNA", [
        Segment("Footprint-derived cDNA with unresolved adapter regions", "[retained cDNA]", placeholder=True),
    ], label="Regional view of the surviving cDNA class")
    retained_view.note("retained cDNA", "Residual contaminants and adapter or circle geometry remain unassigned.")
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
    pcr_source = "Published TCP-seq Supplementary Discussion §2a and cited Archer et al. 2014 PDD library PCR"
    forward = g.input('finish_forward_primer', 'Forward library-PCR primer role',
                      K.OLIGO, source=pcr_source, inferred=True)
    reverse = g.input('finish_reverse_primer', 'Opposing library-PCR primer role',
                      K.OLIGO, source=pcr_source, inferred=True)
    polymerase = g.input('finish_polymerase', 'Library PCR polymerase; study stock unassigned',
                         K.CATALYST, source=pcr_source)
    amplified_view = Scene.duplex(
        [Segment('Unassigned library arm A', 'X' * 8, placeholder=True),
         Segment('Copied footprint interval', 'X' * 12, placeholder=True),
         Segment('Unassigned library arm B', 'X' * 8, placeholder=True)],
        label='INFERRED — representative PCR daughter')
    amplified_view.note('top', 'The copied footprint derives from the gel-filtered cDNA. '
                        'The widths are symbolic and the primer boundaries remain open.')
    b.op('finish', 'Amplify the recovered cDNA for the sequencing library', S.PCR,
         inputs=((forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                 (polymerase, R.CATALYST)),
         product='Amplified library DNA and unassigned companion molecules',
         state=amplified_view,
         geometry=PCRGeometry.unavailable(
             recovered.state,
             reason='The defining discussion reports PCR duplication. The cited PDD method '
                    'supports the two primer roles as a reference. Their study-specific '
                    'orders, selected index, initial contacts and cycling remain unresolved.'),
         source=pcr_source)
    b.aliquot('loading', 'Selected sequencing allocation; amount unassigned')
    b.finish('Actual selected SSU TCP-seq library; complete molecular construct unassembled',
             NATIVE_ACQUISITION)
    return _publication_coverage(g)


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    from zipfile import ZipFile
    import xml.etree.ElementTree as E
    c=Check();g=protocol_graph()
    c('First physical sediment follows actual fixation',g.steps['first_sediment'].inputs[0].material,'fix_product')
    c('Nonselected first fraction not invented discard',g.terminals['initial_nonselected'].disposition,Disposition.UNRESOLVED)
    c('RNA recovery takes the selected SSU fraction',g.steps['recover_footprint_rna'].inputs[0].material,'ssu_footprints')
    c('RT priming takes the recovered tailed RNA',g.steps['anneal_footprint_rt_primer'].inputs[0].material,'ssu_rna_prepared')
    c('Ribosome alternative not pooled',g.terminals['ribosome_footprints'].disposition,Disposition.UNRESOLVED)
    c('All Table3 probes actual contributors',sum(i.material.startswith('pdd_probe_') for i in g.steps['pdd_hybridize'].inputs),len(PROBES))
    c('PDD targets recovered circular cDNA',g.steps['pdd_hybridize'].inputs[0].material,'recover_circular_cdna_kept')
    c('No invented19–75 size selection',any(s.kind==S.SAMPLING for s in g.steps.values()),False)
    c('Loading remainder retained','loading_remainder' in g.terminals,True)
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
 ('Published2016SupplementaryDiscussion2a286–340: appliedformaldehydefixation/firstsediment, actualSSU/ribosomefractions andcDNAPDD/PCRpresence. Supplies are explicitunassembledoperationinterfaces, not inherited2017recipes.',
  ('source','formaldehyde','fix_conditions','fix','sediment_conditions','first_sediment','footprint_rnase','footprint_digest_reaction','footprint_fractionation','footprint_fractions','cdna_supplies','cdna_boundary')),
 ("Archer et al. 2016 Methods, amplification, sequencing and read processing.",
  ('finish_forward_primer', 'finish_reverse_primer', 'finish_polymerase',
   'finish', 'loading', 'load_library', 'library')),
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
 from page import head,caveat,table
 from protocol_views import assemble_page,WorkflowSection
 g=protocol_graph()
 probe_rows=tuple((name,seq)for name,seq in PROBES.items())
 return assemble_page(g,[head('TCP-seq — translation-complex footprint preparation'),
 '<main class="wrap" data-protocol-complete="true"><h1>TCP-seq</h1><p>Formaldehyde fixation preserves translation complexes on mRNA. An initial sedimentation enriches mRNAs carrying a translating ribosome; footprint fractions then report small-subunit and ribosome positions.</p><p><a href="https://doi.org/10.1038/nature18647">Archer et al., Nature (2016)</a> · <a href="01_tcp-seq.html">Research note and evidence scope</a></p>',
 caveat('<strong>Applied preparation with incomplete finishing detail.</strong> This page follows the published 2016 Supplementary Discussion and original PDD probe table. The PDD step shows an inferred regional 18S-1 target from the published probe and the cited hybridization method. The original 2016 Methods establish the PDD-to-PCR handoff and instrument read length. The inferred RNA precursor and local reverse-transcription diagram use the authors’ 2017 protocol as a reference. Full historical cDNA and library geometry remain unassembled.'),
 '<h2>Preparation</h2><ol><li>Fix live yeast with formaldehyde to preserve initiating small-subunit complexes on mRNA; the executed concentration and time remain unassigned.</li><li>Collect the first ultracentrifugation sediment. This selects mRNAs with at least one translating ribosome; completely untranslated mRNA and free small subunits are outside the selected preparation.</li><li>Prepare footprint fractions and carry the selected small-subunit RNA into cDNA preparation. Digestion, end classes and fraction cuts remain unresolved here.</li><li>Apply probe-directed degradation (PDD) to the cDNA library with the source-table DNA probes, then recover the cDNA for library finishing. The 2016 Methods specify EDTA quenching, phenol–chloroform extraction and gel filtration before indexed PCR. Exact occupied primer sites remain open.</li></ol>',
 '<h2>Known molecular parts</h2>',table(('Part','Role and limit'),(('Formaldehyde','Source-applied fixation. The cited prior report’s 1–3% range is not assigned as TCP-seq’s executed dose.'),('First sediment','Physical enrichment for translating mRNPs; excluded material remains a separate unresolved fraction.'),('50 DNA PDD probes','Whole source orders are retained. PDD acts on cDNA. The defining Methods name Evrogen duplex-specific nuclease. Occupied target sites and fragment-specific fates remain open.'))),
 '<details><summary>All 50 source-table PDD probe orders, 5′→3′</summary>',table(('Source ID','Whole DNA order'),probe_rows),'</details>',
 '<h2>Read setup</h2><p>The defining Methods report 150 nt single-end reads on an Illumina HiSeq 2500. The reads were quality- and adapter-trimmed before insert analysis. Exact index acquisition and whole-library primer landing remain unassembled.</p>',
 '<h2>Source boundaries</h2><p>The applied preparation did not use stringent footprint size selection. The discussion’s approximately 19–75 nt range motivates a possible future selection; it is not an executed size window here. Table3 names the final probe “5S-1” while its target column says “5.8S rRNA”; the original ID and whole order are preserved without claiming a resolved target-site assignment.</p>',
 WorkflowSection('Reaction workflow'),'</main>'])

if __name__=='__main__':selftest()
