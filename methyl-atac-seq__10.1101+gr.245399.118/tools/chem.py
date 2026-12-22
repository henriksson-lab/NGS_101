"""Protocol-owned selected chemical classes; incomplete source-qualified graph."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, revcomp, feature, panel, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SourceDiscrepancy,SourceClaim,SequencingPlan,DepositedReadLayout,Terminal,Disposition
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry

PCR_PRIMER_EXCEPTIONS = {
    'qc_pcr': (
        'Spektor et al. Methods (methyl-ATAC-seq) and Supplemental Figure S6A state only that '
        'ten percent of the unconverted, end-repaired library was amplified with Taq for a '
        'gel check. Table S3 lists the Nextera i5/i7 families for "PCR libraries" but neither '
        'source names the primers used for this analytical QC PCR, so its primer pair is '
        'not assigned. The QC aliquot never feeds the sequenced library.'),
}


def scene(name,text):
    sc=Scene();sc.strand(name,[Segment(name,text,placeholder=True)]);return sc

def clean(g,key,x,label):
    condition=g.input(key+'_condition',label,K.CONDITION)
    kept=g.product(key+'_kept','Source recovered material; no perfect purity or quantitative partition assumed',K.LIBRARY if x.kind is K.LIBRARY else K.MOLECULAR,state=x.state, inferred=x.inferred)
    waste=g.product(key+'_waste','Actually separated cleanup fractions with unquantified molecular carryover',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,waste));g.discard(waste,'Source physical separation, not perfect molecular classification.');return kept

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source mixture',catalyst=False,product=None,state=None,chemical_state=None,additional=()):
    stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else K.CONDITION)
    y=g.product(key+'_product',product or label+'; all physical reaction companions retained until separation',K.MOLECULAR,state=state,chemical_state=chemical_state)
    kwargs={}
    if kind==S.MAGIC:kwargs['reason']='Source operation established; exact internal chemistry/geometry not assembled from unreviewed historical originals.'
    inputs=[(x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)]
    if kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING} and not catalyst:
        enzyme=g.input(key+'_enzyme','Explicit catalytic component of source mixture: '+reagent,K.CATALYST);inputs.append((enzyme,R.CATALYST))
    g.react(key,label,kind,tuple(inputs)+tuple(additional),(y,),**kwargs);return y

def qc_split(g,key,x,label):
    assay=g.product(key+'_assay','Physically separate source analytical aliquot',K.QC)
    kept=g.product(key+'_retained','Unassayed retained preparation for downstream library work',K.LIBRARY if x.kind is K.LIBRARY else K.MOLECULAR,
                   state=x.state, inferred=x.inferred)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(assay,kept));g.mark_terminal(Terminal(assay.id,Disposition.QC,'Source analytical aliquot never feeds retained library.'));return kept
from nextera import ADAPTOR_S5,ADAPTOR_S7,ME_RC,S5,S7,TAGMENTATION_GAP
from illumina import P5,P7
SOURCE='Spektor et al.2019 DOI10.1101/gr.245399.118 published PMC6581052 Methods102–116; published Supplemental TableS3 (original rendered) and FigS1–S6 captions.'
# Tokens transcribed from rendered TableS3, not inferred from all cytosines.
WRITTEN_A='T/iMe-dC/GT/iMe-dC/GG/iMe-dC/AG/iMe-dC/GT/iMe-dC/AGATGTGTATAAGAGA/iMe-dC/AG'
WRITTEN_B='GT/iMe-dC/T/iMe-dC/GTGGG/iMe-dC/T/iMe-dC/GGAGATGTGTATAAGAGA/iMe-dC/AG'
PARENTAL_DEPOSITS = tuple(
    DepositedReadLayout(run, (('Read 1', 76),),
        f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id={record}&rettype=full&retmode=xml')
    for record, runs in (
        ('SRR8544484', ('SRR8544484', 'SRR8544485')),
        ('SRX5346590', ('SRR8544486', 'SRR8544487')),
    )
    for run in runs
)
@dataclass(frozen=True)
class ProtectedDNA:
    sequence:str
    methyl_c:tuple=()
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGT'):raise ValueError('selected exact DNA sequence required')
        if len(set(self.methyl_c))!=len(self.methyl_c) or any(type(i)!=int or not 0<=i<len(self.sequence) or self.sequence[i]!='C' for i in self.methyl_c):raise ValueError('5mC positions must identify cytidines')
    @classmethod
    def from_written(cls,written):
        seq='';marked=[]
        while written:
            if written.startswith('/iMe-dC/'):
                marked.append(len(seq));seq+='C';written=written[8:]
            else:seq+=written[0];written=written[1:]
        return cls(seq,tuple(marked))
    def converted(self):
        return ''.join('U' if b=='C' and i not in self.methyl_c else b for i,b in enumerate(self.sequence))
    def copied_reference(self):return revcomp(self.converted().replace('U','T'))
    def scene(self,name):
        sc=Scene();sc.strand(name,[Segment(name,self.sequence,note='5mC positions0based:'+str(self.methyl_c))],label='selected methylated DNA oligo; methylation is a covalent base modification');return sc

def adapter(which):
    if which not in {'a','b'}:raise ValueError('source adapter a/b required')
    return ProtectedDNA.from_written(WRITTEN_A if which=='a' else WRITTEN_B)

def index_primer(which):
    if which not in {'i5','i7'}:raise ValueError('source index type required')
    platform, anchor = (P5, S5) if which == 'i5' else (P7, S7)
    return Construct([
        Segment('platform', platform),
        Segment('index', '[source '+which+' member; length unassigned]', placeholder=True,
                feature=feature('matac.'+which, 'sample_index', 'unknown')),
        Segment('entry', anchor),
    ], name=which)

def single_strand(reference):
    sc = Scene()
    sc.strand(reference.name, list(reference))
    return sc

def converted_anchor_projection(incoming):
    a, b = adapter('a'), adapter('b')
    transferred_arm = incoming.strands['transferred'].segs[0]
    if transferred_arm.top != a.sequence:
        raise ValueError('The carried transferred ME-A arm must match the Table S3 adapter')
    protected_a = transferred_arm.top[:len(S5)]
    # Every C in the complementary end is newly copied with repair 5-mdCTP.
    protected_b_copy = revcomp(b.sequence[:len(S7)])
    if protected_a != a.converted()[:len(S5)] or (protected_a, protected_b_copy) != (S5, revcomp(S7)):
        raise ValueError('The selected protected intervals must retain the Table S3 primer sites')
    return Construct([
        Segment('retained A anchor', protected_a, inferred=True),
        Segment('intervening converted sequence', '[converted insert and junctions]',
                placeholder=True, inferred=True),
        Segment('repair-copied B anchor', protected_b_copy, inferred=True),
    ], name='Representative converted A-to-B single strand')

def repair_contact(*, filled, incoming=None):
    """Selected ME-A end in Figure 1B–C, with the opposite end outside the view."""
    original = adapter("a")
    arm = Segment("Transferred methylated ME-A", original.sequence,
                  note=f"Table S3 5mC positions (0-based): {original.methyl_c}")
    gap = Segment("Genomic span opposite the Tn5 gap", "X" * TAGMENTATION_GAP, placeholder=True)
    genomic = Segment("Genomic duplex interior", "XXXXXX", placeholder=True)
    other_genomic = Segment("Opposite genomic interior", "xxxxxx", placeholder=True)
    if incoming is not None:
        arm, gap, genomic = incoming.strands['transferred'].segs
        (other_genomic,) = incoming.strands['recessed'].segs
    bottom = [other_genomic]
    if filled:
        copied_arm = revcomp(original.sequence)
        bottom.extend((
            Segment("New genomic fill-in", "x" * TAGMENTATION_GAP, placeholder=True),
            Segment("New ME-A complement", copied_arm, inferred=True,
                    note="Any C in this newly written strand is supplied as 5mC."),
        ))
    sc = Scene()
    sc.strand("transferred", (arm, gap, genomic),
              label="INFERRED — selected transferred strand and adjacent genomic interval")
    sc.anneal("recessed", bottom, to="transferred", pair=(other_genomic.name, genomic.name),
              label="Extended complement after Klenow" if filled else "Recessed genomic 3′ end")
    if not filled:
        sc.mark("transferred", gap.name, "Genomic interval opposite the 9-base gap")
        sc.note("recessed", "The MErev companion strand is outside this genomic primer–template view.")
    return sc


def protocol_graph():
    g=ProtocolGraph('methyl-ATAC-seq',authority=SOURCE,representation='published_instance')
    x=g.input('cells','Source parental HCT116 cell allocation for methyl-ATAC',K.MOLECULAR,primary=True)
    x = op(g, 'lyse_cells', x, 'Lyse cells in the modified Omni buffer', S.PERMEABILIZATION,
           reagent='NP-40, Tween-20 and digitonin lysis buffer',
           product='Lysate containing permeabilized nuclei')
    x = clean(g, 'nuclei', x, 'Wash in RSB with Tween-20 and pellet the nuclei at 500 × g')
    g.declare_reviewed_scope(('cells', 'lyse_cells', 'lyse_cells_reagent', 'nuclei', 'nuclei_condition'),
                             'Published Methods, modified Omni-ATAC-seq and methyl-ATAC-seq')
    for key in ('a','b'):
        a=adapter(key);g.input('me_'+key,'Published methylated ME-'+key.upper()+' oligo; source tokens retained',K.OLIGO,state=a.scene('me_'+key),chemical_state=a)
    sc=Scene();sc.strand('me_rev',[Segment('me_rev',ME_RC)],mod5='phosphate');g.input('me_rev','Published Tn5MErev /5Phos/ oligo',K.OLIGO,state=sc)
    reverse_stock=g.materials['me_rev']
    rev_a=g.product('me_rev_a','Actual MErev aliquot for independent A duplex preparation; amount unassigned',K.OLIGO,state=sc)
    rev_b=g.product('me_rev_b','Actual MErev aliquot for independent B duplex preparation; amount unassigned',K.OLIGO,state=sc)
    g.react('reverse_allocations','Allocate source reverse-oligo contributions before separate A/B annealing',S.SPLIT,((reverse_stock,R.TEMPLATE),),(rev_a,rev_b))
    duplexes=[]
    for key,reverse in (('a',rev_a),('b',rev_b)):
        known=adapter(key);duplex_scene=Scene()
        duplex_scene.strand('top',[Segment('prefix',known.sequence[:-len(ME_RC)]),Segment('ME',known.sequence[-len(ME_RC):])])
        duplex_scene.anneal('bottom',[Segment('MErev',ME_RC)],to='top',pair=('MErev','ME'),mod5='phosphate')
        duplex=g.product('duplex_'+key,'Actual source methylated '+key.upper()+' duplex stock; paired nucleotide relation known, source methyl tokens preserved separately',K.ADAPTER,state=duplex_scene,chemical_state=known)
        anneal=g.input('anneal_'+key,'Actual94C2min then0.1C/sec ramp to25C',K.CONDITION)
        g.react('anneal_'+key+'_step','Independent source '+key.upper()+'/MErev duplex annealing',S.HYBRIDIZATION,((g.materials['me_'+key],R.TEMPLATE),(reverse,R.STRUCTURAL),(anneal,R.CONDITION)),(duplex,))
        duplexes.append(duplex)
    glycerol=g.input('glycerol','Actual50ul glycerol contribution to25ul20uM A plus25ul20uM B duplex stocks',K.MOLECULAR)
    assembly=g.product('transposome','Actual loaded-source stock:25ulA+25ulB+50ulglycerol mixed with equal-volume Tn5; occupied stoichiometry/free companions unassembled',K.MOLECULAR)
    enzyme = g.input('tn5', 'Purified, unloaded Picelli-route Tn5 stock, adjusted to A280 3.0',
                     K.CATALYST)
    g.declare_reviewed_scope(
        ('tn5',),
        'Spektor Methods, Tn5 production and assembly; Picelli 2014, '
        'Production of active Tn5 transposase and Fig. 1A–B (https://doi.org/10.1101/gr.177881.114)',
    )
    g.react('load_tn5','Load actual mixed source A/B duplex/glycerol preparation with Tn5; no exact occupancy asserted',S.BINDING,((duplexes[0],R.TEMPLATE),(duplexes[1],R.STRUCTURAL),(glycerol,R.STRUCTURAL),(enzyme,R.CATALYST)),(assembly,))
    g.declare_reviewed_scope(
        ('me_a', 'me_b', 'me_rev', 'reverse_allocations', 'anneal_a', 'anneal_b',
         'anneal_a_step', 'anneal_b_step', 'glycerol', 'load_tn5'),
        'Spektor et al. published Methods, Tn5 production and assembly, PMC6581052 '
        'JATS line 104, and Supplementary Table S3. The study specifies the two methylated '
        'duplex preparations and mixing order. Exact occupancy of loaded complexes remains open.')
    selected=g.product('loaded_7ul','Actual7ul source loaded-transposome contribution',K.MOLECULAR)
    remainder=g.product('loaded_stock','Untransferred source loaded stock; later use/actual amount unassigned',K.MOLECULAR)
    g.react('loaded_allocation','Actual7ul library-reaction contribution selected from prepared loaded stock',S.SPLIT,((assembly,R.TEMPLATE),),(selected,remainder))
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'Prepared factory stock retained separately; no assumed disposal.'))
    loaded_enzyme=g.product('loaded_enzyme','Catalytic Tn5 class co-present in actual7ul loaded stock',K.CATALYST)
    loaded_adapters=g.product('loaded_adapters','Methylated A/B donor classes co-present in same7ul; whole occupied complex geometry unassembled',K.ADAPTER)
    loaded_other=g.product('loaded_other','Other actual7ul loaded-stock material, including unreacted/buffer companions',K.MOLECULAR)
    g.react('loaded_components','Expose same actual loaded-stock components, not new free Tn5/adaptor doses',S.GENERIC,((selected,R.STRUCTURAL),),(loaded_enzyme,loaded_adapters,loaded_other),changes_molecule=False)
    g.declare_reviewed_scope(
        ('loaded_allocation', 'loaded_components'),
        'Published methyl-ATAC-seq Methods, PMC6581052 JATS line 112, state the 7 µL '
        'addition from that prepared transposome stock. Component roles are co-present.')
    spike=g.input('lambda','Source0.01ng unmethylated lambda DNA conversion control',K.MOLECULAR)
    y=g.product('tagged','Tagmented chromatin/lambda with methylated adapter strands, other end combinations and physical Tn5 companions; no endpoint composition predicted',K.MOLECULAR,state=repair_contact(filled=False))
    g.react('tagment','Source7ul methylated transposome37C30min',S.TAGMENTATION,((x,R.TEMPLATE),(loaded_adapters,R.STRUCTURAL),(loaded_enzyme,R.CATALYST),(loaded_other,R.STRUCTURAL),(spike,R.SPIKE_IN)),(y,))
    sds=g.input('sds_buffer','Actual5volumesSDSlysisbuffer(100mMTris7.4/50mMNaCl/10mMEDTA/.5percentSDS), source totalvolume unassigned',K.MOLECULAR)
    x=op(g,'proteinase',y,'SourceSDS/100ugPK55C30min inactivation',S.DEPROTEINIZATION,reagent='Actual100ugProteinaseK',catalyst=True,additional=((sds,R.STRUCTURAL),),state=y.state)
    carrier = g.input('glycoblue', 'GlycoBlue precipitation carrier', K.MOLECULAR)
    precipitation = g.input('precipitate_condition', 'Isopropanol precipitation', K.CONDITION)
    recovered = g.product('precipitate_kept', 'Recovered DNA precipitate with carrier', K.MOLECULAR, state=x.state)
    supernatant = g.product('precipitate_waste', 'Excluded precipitation supernatant', K.WASTE)
    g.react('precipitate', 'Recover DNA by isopropanol precipitation', S.CLEANUP,
            ((x, R.TEMPLATE), (carrier, R.STRUCTURAL), (precipitation, R.CONDITION)),
            (recovered, supernatant))
    g.discard(supernatant, 'Excluded during DNA recovery; composition unresolved')
    x = recovered
    first_beads = g.input('large_fragment_beads', 'AMPure XP, first 0.5× selection', K.SELECTION)
    smaller_fraction = g.product('size_select_supernatant',
                                 'Supernatant after removal of large-fragment bead fraction',
                                 K.MOLECULAR, state=x.state)
    large_fraction = g.product('size_select_large', 'First bead fraction enriched for larger fragments',
                               K.WASTE)
    g.react('remove_large_fragments', 'Remove the large-fragment bead fraction at 0.5×',
            S.CLEANUP, ((x, R.TEMPLATE), (first_beads, R.SELECTION)),
            (smaller_fraction, large_fraction),
            source='Published Methods, modified Omni-ATAC-seq and methyl-ATAC-seq')
    g.discard(large_fraction, 'Separated from the retained material before the final bead recovery.')
    x=clean(g,'size_select',smaller_fraction,'Recover DNA at the final 1.8× AMPure XP ratio')
    fill_nt=g.input('fill_nt','Actual0.5mM each dATP,dGTP,dTTP,5-methyl-dCTP molecular contribution',K.MOLECULAR)
    fill_buffer=g.input('fill_buffer','Actual1xNEBBuffer2',K.CONDITION)
    x=op(g,'fill',x,'INFERRED contact — fill recessed ends with Klenow exo− and 5-methyl-dCTP',
         S.END_REPAIR,reagent='5 U Klenow fragment (3′→5′ exo−), likely NEB M0212S',
         catalyst=True,additional=((fill_nt,R.STRUCTURAL),(fill_buffer,R.CONDITION)),
         product='End-repaired DNA with synthetic 5mC at newly copied C positions; '
                 'other end and population states remain open',
         state=repair_contact(filled=True, incoming=x.state))
    x=clean(g,'fill_cleanup',x,'Source1.8xAMPure cleanup')
    selection = 'Published Methods and Supplemental Figure S6A'
    qc_input = g.product('saved_ten_percent_assay', 'Ten percent of end-repaired DNA reserved for QC',
                         K.MOLECULAR, state=x.state)
    conversion_input = g.product('saved_ten_percent_retained', 'Separate retained DNA for bisulfite conversion',
                                 K.MOLECULAR, state=x.state)
    g.react('saved_ten_percent', 'Allocate ten percent of end-repaired DNA to QC',
            S.SPLIT, ((x,R.TEMPLATE),), (qc_input,conversion_input), source=selection)
    qc_forward = g.input('qc_forward', 'Forward contribution to the pre-conversion QC PCR', K.OLIGO)
    qc_reverse = g.input('qc_reverse', 'Reverse contribution to the pre-conversion QC PCR', K.OLIGO)
    taq = g.input('qc_taq', 'Taq DNA polymerase for the pre-conversion QC PCR', K.CATALYST)
    qc_duplex = Scene.duplex(
        [Segment('Unassigned Taq amplicon sequence', 'XXXXXXXX', placeholder=True)],
        label='Representative product in the pre-conversion QC aliquot',
    )
    qc_amplicons = g.product('qc_amplicons', 'Taq products from the end-repaired QC aliquot',
                             K.MOLECULAR, state=qc_duplex)
    g.react('qc_pcr', 'Amplify the unconverted QC aliquot with Taq', S.PCR,
            ((qc_input,R.TEMPLATE),(qc_forward,R.STRUCTURAL),(qc_reverse,R.STRUCTURAL),(taq,R.CATALYST)),
            (qc_amplicons,), geometry=PCRGeometry.unavailable(
                qc_input.state, reason='Figure S6A names Taq and the unconverted aliquot. '
                                       'Exact QC primer orders and occupied contacts remain unassigned.'),
            source=selection)
    gel = g.input('qc_gel', '3.5% TAE agarose gel with SYBR Gold loading buffer', K.CONDITION)
    qc_readout = g.product('qc_gel_readout', 'Analytical gel of pre-conversion Taq products', K.QC)
    g.react('qc_run_gel', 'Run the QC amplification products on the analytical gel', S.GENERIC,
            ((qc_amplicons,R.TEMPLATE),(gel,R.CONDITION)), (qc_readout,),
            changes_molecule=False,source=selection)
    g.mark_terminal(Terminal(qc_readout.id,Disposition.QC,'Pre-conversion QC material ends at the gel.'))
    guide = 'Zymo D5030T/D5030/D5031 instruction manual, pp. 4–5; exact study revision open'
    reagent = g.input('bisulfite_reagent', 'Lightning Conversion Reagent', K.MOLECULAR)
    program = g.input('bisulfite_program', 'Thermal treatment specified by the named kit', K.CONDITION)
    treated = g.product('bisulfite_product', 'Treated DNA and soluble reaction material '
                        'before desulfonation', K.MOLECULAR)
    g.react('bisulfite', 'Treat end-repaired DNA with the named bisulfite kit',
            S.CHEMICAL_CONVERSION, ((conversion_input, R.TEMPLATE), (reagent, R.STRUCTURAL),
                                    (program, R.CONDITION)),
            (treated,), source='Published Methods, Methyl-ATAC-seq')
    bound = clean(g, 'bisulfite_bind', treated,
                  'INFERRED — retain treated DNA on the kit column and wash')
    desulf_buffer = g.input('bisulfite_desulf_buffer', 'Kit desulfonation buffer', K.CONDITION,
                            inferred=True)
    converted = converted_anchor_projection(conversion_input.state)
    desulfonated = g.product('desulfonated', 'Column-bound converted DNA with a representative '
                             'single-strand anchor projection', K.MOLECULAR,
                             state=single_strand(converted), chemical_state=converted,
                             inferred=True)
    g.react('desulfonate', 'INFERRED — desulfonate column-bound DNA', S.CHEMICAL_CONVERSION,
            ((bound, R.TEMPLATE), (desulf_buffer, R.CONDITION)), (desulfonated,), source=guide)
    elution = g.input('bisulfite_elution', 'Kit post-desulfonation washes and elution',
                      K.CONDITION, inferred=True)
    converted_pool = g.product('converted_pool', 'Recovered converted DNA entering PCR', K.MOLECULAR,
                               state=desulfonated.state, chemical_state=converted, inferred=True)
    excluded = g.product('bisulfite_final_excluded', 'Material outside the collected eluate',
                         K.WASTE, inferred=True)
    g.react('bisulfite_recover', 'INFERRED — wash and recover converted DNA by elution', S.CLEANUP,
            ((desulfonated, R.TEMPLATE), (elution, R.CONDITION)), (converted_pool, excluded),
            source=guide)
    g.discard(excluded, 'Kit workup excludes this fraction from PCR; composition unassigned.')
    x = converted_pool
    for key in ('i5','i7'):
        primer=index_primer(key)
        g.input(key,'Published '+key+' PCR primer family; exact study member unassigned',
                K.OLIGO,state=single_strand(primer),chemical_state=primer)
    pfu_source = 'Stratagene PfuTurbo Cx #600410 manual, 600410-12 Rev. A.01, Introduction and Quick Reference'
    pcr_nt=g.input('pcr_nt','PCR dNTP stock class; exact study formulation remains open',
                   K.MOLECULAR, source=pfu_source)
    pcr_buffer=g.input('pcr_buffer','PfuTurbo Cx reaction-buffer class; study formulation remains open',
                       K.CONDITION, source=pfu_source)
    enzyme=g.input('pfu','PfuTurbo Cx polymerase capable of reading through template uracil',
                   K.CATALYST, source=pfu_source)
    g.declare_reviewed_scope((reagent.id, program.id, 'bisulfite', 'bisulfite_bind_condition',
                              'bisulfite_bind', desulf_buffer.id, 'desulfonate', elution.id,
                              'bisulfite_recover'), guide)
    g.declare_reviewed_scope((pcr_nt.id, pcr_buffer.id, enzyme.id), pfu_source)
    pcr_reagents = (
        (g.materials['i5'], R.STRUCTURAL), (g.materials['i7'], R.STRUCTURAL),
        (enzyme, R.CATALYST), (pcr_nt, R.STRUCTURAL), (pcr_buffer, R.CONDITION),
    )
    representative=converted
    for which, anchor in (('i7', S7),('i5', S5)):
        primer=index_primer(which)
        extension=PrimerExtension(
            representative,primer,len(anchor),
            'Conditional local footprint for a successfully repaired and converted A/B fragment.')
        template=representative
        representative=extension.product('Representative '+which+'-initiated PCR strand')
        state=single_strand(representative)
        if which == 'i5':
            state=Scene()
            state.strand('i7 copy',list(template))
            state.anneal('i5 copy',list(representative),to='i7 copy',
                         pair=('entry',list(template)[-1].name),
                         unpaired=('platform',*(part.name for part in representative if part.placeholder)))
        descendant=g.product(which+'_extended',representative.name,K.MOLECULAR,
                             state=state,chemical_state=representative)
        g.react(which+'_extension','INFERRED — extend '+which+' within the source PCR',
                S.EXTENSION, ((x, R.TEMPLATE), *pcr_reagents),
                (descendant,),geometry=extension)
        x=descendant
    amp = g.product('amp', 'PCR descendants plus converted templates and reaction companions',
                    K.LIBRARY, state=x.state, inferred=True)
    geometry = StrandPCRGeometry(
        x.state,
        (PCRStrandContact('i7 copy', 'i5', index_primer('i5'), len(S5)),
         PCRStrandContact('i5 copy', 'i7', index_primer('i7'), len(S7))),
        'The two sites are on the modeled founding copies carried into the same 13-cycle PCR. '
        'The native template occupancies and exact study index orders remain unassigned.',
        template_id=x.id)
    g.react('pcr','INFERRED — amplify the representative descendant within source 13-cycle PCR',
            S.PCR, ((x, R.TEMPLATE), (converted_pool, R.TEMPLATE), *pcr_reagents),
            (amp,), geometry=geometry)
    x=clean(g,'final_cleanup',amp,'Source1.8xAMPure cleanup')
    x=qc_split(g,'qubit',x,'SourceQubit measurement and retained sequencing preparation')
    acquisition_source = ('Published Methyl-ATAC Methods, PMC6581052 line 116. GEO GSM3593806 '
                          'and GSM3593807 and SRA Statistics/Read describe parental deposits.')
    nextseq = g.input('nextseq_sequencing_platform', 'Illumina NextSeq 500, Cornell Genomics Facility',
                      K.CONDITION, source=acquisition_source)
    acquired = g.product('nextseq_library', 'Retained methyl-ATAC library at single-end acquisition',
                         K.LIBRARY, state=x.state)
    g.react('submit_nextseq_library', 'Submit the quantified methyl-ATAC library for sequencing',
            S.GENERIC, ((x, R.TEMPLATE), (nextseq, R.CONDITION)), (acquired,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((nextseq.id, 'submit_nextseq_library', acquired.id), acquisition_source)
    g.sequence(acquired, SequencingPlan(
        acquired_roles=('Read 1',), read_lengths={'Read 1': 75}, read_uses={'Read 1': 'include'},
        deposited_reads=PARENTAL_DEPOSITS,
        limitation='Published NextSeq 500 single-end 75-base read. Parental HCT116 runs '
                   'SRR8544484–SRR8544487 each store one fixed 76-base read per spot. '
                   'The reason for the one-base difference is unresolved. Illumina Manual Run Mode '
                   'documents separate settings for template reads, index cycles and custom '
                   'primers. Exact index cycles and converted-template primer contacts remain '
                   'open. fastp removes adapters and filters by quality and length after acquisition; '
                   'the nine-base exclusion at each end is computational.'))
    g.declare_reviewed_scope(
        ('lambda', 'tagment', 'sds_buffer', 'proteinase_reagent', 'proteinase', 'glycoblue',
         'precipitate_condition', 'precipitate', 'large_fragment_beads', 'remove_large_fragments',
         'size_select_condition', 'size_select', 'fill_reagent', 'fill_buffer', 'fill_nt',
         'fill', 'fill_cleanup_condition', 'fill_cleanup', 'saved_ten_percent',
         'final_cleanup_condition', 'final_cleanup', 'qubit'),
        'Spektor published Methods, Omni-ATAC-seq, Methyl-ATAC-seq and Data analysis '
        '(PMC6581052 lines 108–116). The likely Klenow reference is NEB M0212S '
        'product specification v1, effective August 2015.',
    )
    g.declare_reviewed_scope(
        ('qc_forward', 'qc_reverse', 'qc_taq', 'qc_pcr', 'qc_gel', 'qc_run_gel'),
        'Published Supplementary Figure S6A. Individual QC primer sequences remain open.',
    )
    g.declare_reviewed_scope(
        ('i5', 'i7', 'i5_extension', 'i7_extension', 'pcr'),
        'Published Methods prescribe PCR after conversion. Supplementary Table S3 and '
        'Figures 1A and S6B support the inferred local A/B anchor geometry. '
        'Study index orders and actual occupied template fractions remain open.',
    )
    g.add_source_item(SourceItem(
        'pending', 'Native assembly, library geometry and acquisition settings',
        'The D5030T guide supports the conditional column workup and 600410-12 Rev. A.01 '
        'supports uracil read-through by the named PfuTurbo Cx polymerase. The study '
        'specifies full-length methyl-ATAC A/B duplex stocks, distinct from the original '
        'Adey–Shendure 16-base reference used in their Tn5mC-seq. Exact loaded populations, '
        'study revisions, primer placements and index acquisition remain open.',
    ))
    g.cover_source_item(SourceCoverage(
        'pending', 'modelled', 'nextseq_library',
        'Reviewed 2026-12-20: published Methods 104–116, Table S3 and Figures S5–S6; '
        'Picelli 2014 Tn5 production; Adey–Shendure 2012 Tn5mC-seq assembly; Corces 2017 '
        'Omni-ATAC lysis; Suzuki 2018 BS-tagging fill-in; Zymo D5030T guide; Agilent '
        '600410-12 Rev. A.01. Lu 2015 (Epigenomics 7:47) is cited only as a precedent '
        '("similar to") for an end repair whose enzyme, units, buffer, nucleotides, time and '
        'temperature are all printed locally, so it supplies no procedural input. AMPure XP '
        'cleanups are standard vendor bead selections at printed ratios. The i5/i7 primers '
        'are the printed Nextera index families; standard Illumina handles need no exact '
        'manual revision. Study index members, loaded complex populations and index cycles '
        'remain open questions shown on the page, not unreviewed sources.'))
    g.annotate(SourceDiscrepancy(
        'fill', 'Printed Klenow catalogue number',
        (SourceClaim('Spektor et al. 2019, Methods, methyl-ATAC-seq',
                     'Klenow Exo- [NEB #M2012S]'),
         SourceClaim('NEB M0212S/L product specification v1 (2015), p. 1',
                     'Klenow Fragment (3′→5′ exo−) is catalogue M0212S')),
        'The named enzyme, Klenow fragment 3′→5′ exo−, with the stated units and nucleotides.',
        'The printed enzyme name and reaction match the NEB M0212S product; M2012S is not that product.',
        'The exact lot or catalogue entry used by the study is not stated beyond the printed number.'))
    g.annotate(SourceDiscrepancy(
        'submit_nextseq_library', 'Reported and deposited read length differ',
        (SourceClaim('Spektor et al. 2019, Methods, Data analysis',
                     'Illumina NextSeq 500 with single-end 75-bp reads'),
         SourceClaim('SRA SRR8544484–SRR8544487 (GSM3593806, GSM3593807)',
                     'one fixed 76-base read per spot')),
        'Read 1 is declared at the published 75 bases; the deposited 76-base layout is listed with the archived runs.',
        'Both values are shown; the deposited files are the archived reads of the selected parental libraries.',
        'Whether a 76th cycle was acquired and later reported as 75, or another cause, is not stated.'))
    return g



PAGE_FILE = 'methyl-atac-seq.html'


def render_page():
    import seqprimers as sp
    from protocol_views import deposited_read_layouts

    graph = protocol_graph()
    plan = graph.sequencing['nextseq_library']
    states = graph.materials
    selected = states['size_select_kept']
    route = Workflow(MolecularState('Size-selected tagged DNA from parental HCT116',
                                    tuple(selected.state.rows())), track_graph=False)
    for key, title, caption in (
        ('fill_product', 'Fill the recessed strand with methyl-protected DNA',
         'Synthetic 5mC protects the copied adapter region through conversion.'),
        ('converted_pool', 'Recover bisulfite-converted template strands',
         'Unprotected genomic cytosines convert to uracil. The protected adapter '
         'anchors can still support amplification.'),
        ('i7_extended', 'Copy the converted template from the first anchor',
         'Polymerase reads through uracil in the selected template.'),
        ('i5_extended', 'Copy the first daughter from the opposing anchor',
         'The conditional duplex carries the two index positions.'),
        ('nextseq_library', 'Recover the indexed library',
         'The enriched genomic interval supplies the accessibility and methylation readout.'),
    ):
        output = states[key]
        route.react(title, output.state.rows(), name=title, note=caption)
    from protocol_views import assemble_page
    from protocol_graph import AnnotationSlot
    return assemble_page(graph, [
        head('Methyl-ATAC-seq'),
        '<main class="wrap" data-protocol-complete="true"><h1>Methyl-ATAC-seq</h1>',
        '<p>Methyl-ATAC-seq tags accessible chromatin with a Tn5 transposome whose adapter '
        'arms carry 5-methylcytosine, protects the copied adapter ends with 5-methyl-dCTP, '
        'and then bisulfite-converts the fragments. One read reports both where the '
        'fragment came from (accessibility) and the C/T state of its genomic cytosines '
        '(methylation). The page follows the parental HCT116 library.</p>',
        info('<a href="https://doi.org/10.1101/gr.245399.118">Spektor et al. (2019)</a>. '
             'INFERRED — the drawn converted fragment is a representative molecule between '
             'the two protected primer anchors. Study index members, loaded transposome '
             'populations and index cycles remain open. '
             '<a href="#sequencing-readout">Sequencing readout</a>'),
        AnnotationSlot.INTRO,
        '<h2>From accessible chromatin fragments to the bisulfite library</h2>',
        '<p>The retained DNA comes from accessible chromatin in parental HCT116 nuclei. '
        'The workflow follows the selected fragments through repair, conversion and copying.</p>',
        workflow_panel(route),
        '<details><summary>Full protected fill-in and conversion preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'nextseq_library',
                                                    stop_steps={'size_select'})), '</details>',
        '<details><summary>Chromatin tagging and size selection</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'size_select_kept')),
        info('The original Omni-ATAC method supplies the selected lysis and wash context. '
             'The methyl-ATAC study defines its own protected transposome, inactivation '
             'and size selection. Suzuki’s BS-tagging method supports the methyl-dCTP '
             'end-fill precedent for extracted DNA. Its conversion kit, primers and '
             'PCR remain specific to that method.'),
        '<p><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC5623106/">Corces et al., Omni-ATAC Methods</a> · '
        '<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC6120621/">Suzuki et al., BS-tagging Methods</a></p>',
        '</details>',
        '<details><summary>Separate pre-conversion quality check</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'qc_gel_readout',
                                                    stop_steps={'saved_ten_percent'}),
                       reference=True), '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<p>Read 1 enters from the i5-side anchor and reads the converted genomic interval. '
        'Fragment positions measure accessibility; C/T calls at genomic cytosines measure '
        'methylation. The paper reports a single-end 75-base read; the four parental '
        'HCT116 runs store 76 bases per spot.</p>',
        panel(graph.materials['nextseq_library'].state.rows(),
              caption='INFERRED — representative indexed parental HCT116 library interval. '
              'The two source primer anchors bracket the converted genomic interval. '
              'Exact native sequencing and index contacts remain unresolved.'),
        sp.read_spec_table((sp.read_spec('Read 1', f"{plan.read_lengths['Read 1']} reported",
                                        'Remove the reported adapter before alignment. Use aligned '
                                        'fragment positions to measure accessibility and C/T calls '
                                        'in the genomic insert to infer methylation.',
                                        plan.read_uses['Read 1']),)),
        '<details><summary>Sequencing settings and archived parental runs</summary>',
        info(plan.limitation), deposited_read_layouts(plan), '</details>',
        '</section>',
        AnnotationSlot.AFTER_WORKFLOW,
        '<p><a href="01_methyl_atac.html">Research notes and source scope</a></p>',
        '</main>',
    ])


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=adapter('a');b=adapter('b')
    c('source methyl tokens retain canonical A/B nucleotide bodies',(a.sequence,b.sequence),(ADAPTOR_S5,ADAPTOR_S7))
    d=ProtectedDNA('ACCGC',(2,));c('selected5mC retained while unprotected C physically becomesU',d.converted(),'AUCGU')
    c('copying creates complementaryDNA not uracil DNA output',d.copied_reference(),'ACGAT')
    try:ProtectedDNA('AT',(1,));bad=False
    except ValueError:bad=True
    c('constructor rejects methyl mark on nonC',bad,True)
    g=protocol_graph();c('saved QC does not feed converted preparation','saved_ten_percent_assay' not in tuple(i.material for i in g.steps['bisulfite'].inputs),True)
    plan = g.sequencing['nextseq_library']
    c('Nominal 75 differs from all four fixed 76-base parental deposits',
      (plan.read_lengths, tuple((item.accession, item.reads) for item in plan.deposited_reads)),
      ({'Read 1': 75}, tuple((f'SRR{run}', (('Read 1', 76),))
                            for run in range(8544484, 8544488))))
    c('Selected source scope satisfies publication requirements',g.publication_problems(),[])
    c('Qubit assayed fraction is QC',g.materials['qubit_assay'].kind,K.QC)
    c('A and B receive distinct pre-anneal reverse allocations',tuple(g.steps['reverse_allocations'].outputs),('me_rev_a','me_rev_b'))
    c('Actual7ul comes from prepared loaded factory stock',g.steps['loaded_allocation'].inputs[0].material,'transposome')
    c('Tagmentation catalyst derives from same7ul, not fresh Tn5',g.producer_of('loaded_enzyme').id,'loaded_components')
    c('Original free Tn5 not supplied again to tagmentation',any(i.material=='tn5' for i in g.steps['tagment'].inputs),False)
    c('Final-size recovery follows removal of the first bead fraction',
      g.steps['size_select'].inputs[0].material, 'size_select_supernatant')
    c('End repair uses the twice-selected DNA',
      g.steps['fill'].inputs[0].material, 'size_select_kept')
    c('Fill uses actual protected nucleotide contribution',any(i.material=='fill_nt' for i in g.steps['fill'].inputs),True)
    p=Source(sources_root()/'methyl-atac-seq__10.1101+gr.245399.118'/'gr.245399.118_supp_supp_gr.245399.118_Supplemental_Table_S1-S3.pdf.txt','get_sources --slugs methyl-atac-seq__10.1101+gr.245399.118; originalS3render inspected')
    if have(c,p,label='sourceS3'):
        t=p.path.read_text();c('source explicitphosphate andmethyl-dC tokens','/5Phos/'+ME_RC in t and '/iMe-dC/' in t,True)
    c.report()
if __name__=='__main__':selftest()
