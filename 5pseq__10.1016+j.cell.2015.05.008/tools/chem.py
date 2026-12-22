from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from illumina import P7, TRUSEQ_P5_FULL, TRUSEQ_READ2
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SequencingPlan,DepositedReadLayout,Terminal,Disposition,DetailView,AnnotationSlot,SourceDiscrepancy,SourceClaim,SourceItem,SourceCoverage
from protocol_views import render_annotations, sequencing_limitation
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
class B:
    def __init__(self,title,authority,start,kind=K.BIOLOGICAL):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,kind,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source mixture including incomplete/unreacted/off-target classes; occupancy/recovery unassigned',reason=None,*,state=None,inferred=False):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state,inferred=inferred);kw={}
        if kind==S.MAGIC:kw['reason']=reason or 'Positive source operation; complete occupied molecular inputs/products and historical formulation unassembled, not a missing-information conclusion.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self, key, label, extra=(), *, source=None):
        kept = self.g.product(key + '_kept', 'Retained physical fraction', K.MOLECULAR,
                              state=self.x.state, inferred=self.x.inferred)
        waste = self.g.product(key + '_waste', 'Separated workup fraction', K.WASTE)
        condition = self.stock(key + '_condition', label, K.CONDITION, R.CONDITION, source=source)
        self.g.react(key, label, S.CLEANUP, ((self.x, R.TEMPLATE), condition, *extra),
                     (kept, waste), changes_molecule=False, source=source)
        self.g.discard(waste, 'The workup removes this fraction; its composition is unassigned.')
        self.x = kept

    def split(self,key,label,selected,remainder):
        y=self.g.product(key+'_selected',selected,K.MOLECULAR,state=self.x.state);r=self.g.product(key+'_remainder',remainder,K.MOLECULAR,state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r));self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder));self.x=y;return y

def unknown_scene():
    s=Scene();s.strand('unassembled',[Segment('source products unassembled','[unassembled]',placeholder=True)]);return s

AUTHORITY = 'Pelechano et al. 2015 Cell Figure 1A, Supplemental Experimental Procedures and Table S2.'

PAGE_FILE = '5pseq.html'
GEO = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1541704'
TABLE_S2 = 'Pelechano et al. 2015 Cell Supplemental Experimental Procedures and Table S2'
ADAPTER_DNA = 'CTTTCCCTACACGACGCTCTTCCGAT'
ADAPTER_RNA = 'CU'
PRINTED_RANDOM_BASES = 8
SECOND_STRAND_PRIMER = 'TATAGCGGCCGC' + TRUSEQ_P5_FULL


def native_rna_scene():
    s = Scene()
    rna = Segment("Native 5′P RNA body", "[RNA body unassembled]", placeholder=True)
    s.strand("rna", [rna], mod5="P", label="Selected native 5′P RNA class")
    s.ligation_end("rna", rna.name, kind="single-strand", polarity="5-prime", owner="substrate")
    return s

def adapter_segments():
    return (
        Segment('Printed DNA handle', ADAPTER_DNA),
        Segment('Printed RNA CU', ADAPTER_RNA),
        Segment('Printed RNA UMI window', 'N' * PRINTED_RANDOM_BASES, placeholder=True,
                feature=feature('fivepseq.molecule', 'umi', 'random',
                                note='Eight RNA N residues in the deposited oligo order.')),
    )


def source_oligo_scene():
    scene = Scene()
    scene.strand('source_oligo', adapter_segments(), mod3='OH (inferred)',
                 label='Deposited rP5_RND hybrid oligo')
    scene.ligation_end("source_oligo", "Printed RNA UMI window", kind="single-strand",
                       polarity="3-prime", owner="adapter")
    return scene


def second_strand_contact(template):
    primer = Scene()
    primer.strand('primer', [Segment('BioNotI-P5-PET', SECOND_STRAND_PRIMER)], mod5='Biotin')
    selected = Scene()
    selected.strand('first cDNA', template.strands['first cDNA'].segs)
    footprint_size = len(ADAPTER_DNA + ADAPTER_RNA)
    tail = Segment('Unpaired primer tail', SECOND_STRAND_PRIMER[:-footprint_size])
    footprint = Segment('BioNotI-P5-PET 3′ contact', SECOND_STRAND_PRIMER[-footprint_size:])
    selected.anneal('primer', (tail, footprint), to='first cDNA',
                    pair=(footprint.name, 'Copied constant handle'), mod5='Biotin',
                    unpaired=(tail.name,))
    return primer, selected


def random_primer_scene():
    s=Scene();s.strand('primer',[Segment('Source random-hexamer priming preparation; full modifications unassembled','[random-hexamer primer]',placeholder=True)]);return s

def protocol_graph():
    g=ProtocolGraph('5PSeq nativeRNA5P fragment/randomRT/capture preparation',authority=AUTHORITY,representation='published_instance')
    start = g.input(
        'source', 'GSM1541704 monosome-fraction RNA mixture; native 5′P class shown',
        K.MOLECULAR, primary=True, state=native_rna_scene(), source=GEO,
        chemical_state={
            'source_native_five_prime': '5′ phosphate on the representative ligatable RNA class',
            'input_history': 'DNase-treated BY4741 RNA from the monosome fraction, with '
                             'S. pombe RNA and polyadenylated in vitro transcript controls',
        },
    )
    b=B.__new__(B);b.g=g;b.x=start
    oligo = g.input('barcode_oligo', 'Published rP5_RND molecular-barcode oligo',
                    K.OLIGO, state=source_oligo_scene(), source=TABLE_S2)
    rna_region, = start.state.strands["rna"].segs
    adapter_parts = oligo.state.strands["source_oligo"].segs
    adapter_region = adapter_parts[-1]
    geometry = AdapterLigationGeometry.known(
        "single-strand", start.state, oligo.state,
        statement="Figure 1A assigns the native RNA 5′ phosphate to the ligating end. "
                  "The complementary oligo 3′ hydroxyl is inferred from bond polarity. "
                  "Table S2 prints a DNA handle and terminal RNA barcode block.")
    joined = Scene()
    joined.strand("representative joined RNA", [*adapter_parts, rna_region],
                  label="Inferred regional bond on the ligatable RNA class")
    joined.junction("representative joined RNA", adapter_region.name, rna_region.name,
                    "oligo 3′ end joined to RNA 5′ end")
    ligated = g.product(
        "native_ligation_product", "Native-end ligation mixture; representative joined RNA shown",
        K.MOLECULAR, state=joined, inferred=True)
    preparation = b.stock("rna_ligase", "T4 RNA ligase 1 (NEB)", source=TABLE_S2)
    g.react("native_ligation", "Ligate the barcode oligo to native RNA 5′ phosphate",
            S.LIGATION, ((start, R.TEMPLATE), (oligo, R.STRUCTURAL), preparation), (ligated,),
            geometry=geometry, source=AUTHORITY)
    b.x = ligated
    enriched = g.product('polya_enriched', 'Poly(A)-enriched RNA after native-end ligation',
                         K.MOLECULAR, state=ligated.state, inferred=True)
    other = g.product('polya_other', 'Nonretained RNA and workup material; composition unassigned',
                      K.MOLECULAR)
    enrichment = b.stock('enrichment_preparation', 'Oligotex poly(A) purification',
                         K.SELECTION, R.SELECTION, source=TABLE_S2)
    g.react('poly_a_enrich', 'Select polyadenylated RNA before fragmentation', S.SELECTION,
            ((b.x, R.TEMPLATE), enrichment), (enriched, other),
            source=TABLE_S2)
    g.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED, 'Nonretained enrichment fraction'))
    b.x = enriched
    tagged_fragment = Scene()
    fragment_rna = Segment("Transcript-derived fragment", "[RNA fragment]", placeholder=True)
    tagged_fragment.strand("retained original 5′ end", [*adapter_parts, fragment_rna],
                           label="INFERRED — fragment carrying the original ligated end")
    tagged_fragment.junction("retained original 5′ end", adapter_region.name, fragment_rna.name,
                             "Preserved native-end ligation")
    b.op("fragment", "Fragment poly(A)-enriched RNA after native-end ligation",
         S.FRAGMENTATION, (b.stock("fragment_preparation", "RNA fragmentation buffer (Tris-acetate, KOAc, MgOAc)",
                  K.CONDITION, R.CONDITION, source=TABLE_S2),),
         product="RNA fragment mixture; representative original 5′-end fragment shown",
         state=tagged_fragment, inferred=True)
    primer=g.input('random_hexamers','Actualsourceexternalrandom-hexamerRTpriming preparation; NOTadditionalmoleculeUMI',K.OLIGO,state=random_primer_scene(),chemical_state={'priming_class':'random hexamer','identifier_meaning':'none; sourceUMI belongs to native5ligationoligo, nottheseprimers'})
    enzyme = g.input('superscript_ii', 'SuperScript II', K.CATALYST)
    constant = ADAPTER_DNA + ADAPTER_RNA.replace('U', 'T')
    copied_adapter = Segment('Copied constant handle', revcomp(constant), inferred=True)
    copied_umi = complement_segments((adapter_region,))[0]
    first = Scene()
    first.strand('first cDNA', [
        Segment('Selected transcript-derived cDNA', 'XXXXXX', placeholder=True),
        copied_umi, copied_adapter,
    ], label='INFERRED — fragment copied through the rP5_RND handle')
    cdna = g.product('random_rt_product', 'First-strand cDNA reaction preparation',
                     K.MOLECULAR, state=first, inferred=True)
    g.react('random_rt', 'Reverse transcribe with the random hexamer preparation',
            S.REVERSE_TRANSCRIPTION, ((b.x,R.TEMPLATE),(primer,R.STRUCTURAL),(enzyme,R.CATALYST)),
            (cdna,), source=GEO)
    stop_heat = g.input('rt_stop_heat', '72 °C for 15 min', K.CONDITION, source=GEO)
    stopped_rt = g.product('stopped_rt', 'Heat-inactivated first-strand preparation',
                           K.MOLECULAR, state=cdna.state, inferred=True)
    g.react('stop_rt', 'Heat-inactivate SuperScript II before second-strand synthesis',
            S.THERMAL_TREATMENT, ((cdna, R.TEMPLATE), (stop_heat, R.CONDITION)),
            (stopped_rt,), changes_molecule=False, source=GEO)
    primer_view, paired = second_strand_contact(first)
    bio_primer = g.input('biotin_primer', 'Published BioNotI-P5-PET primer',
                         K.OLIGO, state=primer_view, source=TABLE_S2)
    ready = g.product('second_strand_contact', 'Selected biotin-primer contact on first-strand DNA',
                      K.MOLECULAR, state=paired, inferred=True)
    g.react('prime_second_strand', 'INFERRED — pair the biotinylated second-strand primer',
            S.HYBRIDIZATION, ((stopped_rt,R.TEMPLATE),(bio_primer,R.STRUCTURAL)), (ready,), source=GEO)
    phusion = g.input('phusion', 'Phusion High-Fidelity PCR Master Mix', K.CATALYST)
    template_parts = first.strands['first cDNA'].segs
    copied_parts = complement_segments(template_parts)
    tail = Segment('Unpaired biotin-primer tail', SECOND_STRAND_PRIMER[:-len(constant)])
    second = Scene()
    second.strand('first cDNA', template_parts)
    second.anneal('biotin-bearing second cDNA', [tail, *copied_parts], to='first cDNA',
                  pair=(copied_parts[0].name, copied_adapter.name),
                  mod5='Biotin', unpaired=(tail.name,))
    ds = g.product('second_cdna', 'Biotin-bearing double-stranded cDNA preparation',
                   K.MOLECULAR, state=second, inferred=True)
    g.react('second_strand', 'Copy the second DNA strand in one cycle', S.EXTENSION,
            ((ready, R.TEMPLATE), (ready, R.SELF_PRIMER), (phusion, R.CATALYST)),
            (ds,), source=TABLE_S2)
    b.x = ds
    b.clean('second_strand_cleanup', 'HighPrep cleanup before streptavidin capture')
    bound=g.product('streptavidin_bound','Bead-retained cDNA preparation with biotin from BioNotI-P5-PET',K.MOLECULAR,state=b.x.state);flow=g.product('streptavidin_other','Actualnonretainedcapturefraction, fateunassigned',K.MOLECULAR)
    g.react('streptavidin_capture','Source streptavidincapture ofcDNAcontainingnative5prime-ligatedoligo',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),b.stock('streptavidin_preparation','Dynabeads M-280 Streptavidin',K.SELECTION,R.SELECTION)),(bound,flow));g.mark_terminal(Terminal(flow.id,Disposition.UNRESOLVED,'Source nonretainedcapturefraction notreturnedtoproduction byassumption.'));b.x=bound
    b.clean('bound_cdna_wash', 'Wash the bead-bound cDNA before library preparation')
    insert = Segment('Unassigned transcript-derived interval', 'XXXX...XXXX', placeholder=True)
    primer_side = Segment('Copied 5′ overhang of the biotinylated second-strand oligo',
                          revcomp(tail.top), inferred=True)
    marked_insert = Construct([insert, copied_umi, copied_adapter, primer_side],
                              name='Selected UMI-bearing cDNA')
    blunt = blunt_duplex_scene(marked_insert, label='Representative blunt end-repaired cDNA')
    blunt.note('bottom', 'Retained original primer strand with 5′ biotin. '
               'The complementary strand shows a conditional fill of its 5′ overhang.')
    b.op('end_repair', 'INFERRED — fill the recessed end of a retained cDNA duplex', S.END_REPAIR,
         (b.stock('end_repair_mix', 'NEBNext DNA Library Prep Master Mix end-repair reagents'),),
         product='Selected end-repaired bead-bound duplex', state=blunt, inferred=True)
    bead_workup_source = ('5PSeq published Supplemental Experimental Procedures, Library Construction; '
                          'delegated Wilkening et al. 2013, Materials and Methods, 3′T-fill, pp. 2–3')
    b.clean('post_end_repair_wash', 'Wash the retained cDNA beads after end repair',
            source=bead_workup_source)
    tailed = dA_tailed_scene(EndPreparedDuplex(marked_insert, five_prime_phosphates=(None, None),
                                             overhang_inferred=True),
                             label='Representative dA-tailed cDNA')
    tailed.note('bottom', 'Retained original primer strand with 5′ biotin.')
    b.op('add_a', 'INFERRED — opposing 3′ dA overhangs after A addition', S.TAILING,
         (b.stock('tailing_mix', 'NEBNext A-addition reagents'),),
         product='Selected A-tailed bead-bound duplex', state=tailed, inferred=True)
    b.clean('post_da_wash', 'Wash the retained dA-tailed cDNA beads before ligation',
            source=bead_workup_source)
    g.declare_reviewed_scope(
        ('post_end_repair_wash', 'post_end_repair_wash_condition',
         'post_da_wash', 'post_da_wash_condition'), bead_workup_source,
    )
    paired_body = Segment('P7MPX forward paired body', TRUSEQ_READ2[:-1])
    terminal_t = Segment('P7MPX terminal dT', TRUSEQ_READ2[-1:],
                         note='Phosphorothioate bond to the preceding base')
    reverse_body = Segment('P7MPX reverse body', revcomp(paired_body.top))
    adapter_view = Scene()
    adapter_view.strand('P7MPX forward', [paired_body, terminal_t], label='Published P7MPX_linker_for')
    adapter_view.anneal('P7MPX reverse', [reverse_body], to='P7MPX forward',
                        pair=(reverse_body.name, paired_body.name), mod5='Phos', mod3='AmC7')
    adapter_view.overhang('P7MPX forward', terminal_t.name, polarity='3-prime', owner='adapter')
    adapter = b.stock('common_adapter', 'Annealed P7MPX linker pair from Table S2',
                      K.ADAPTER, R.STRUCTURAL, state=adapter_view, source=TABLE_S2)
    adapted = Scene()
    opposite_insert = complement_segments(tuple(marked_insert))
    added_a = Segment('Genomic-side dA', 'A', inferred=True)
    unjoined_a = Segment('Opposite-end dA outside the selected join', 'A', inferred=True)
    adapted.strand('forward side', [paired_body, terminal_t, *marked_insert, unjoined_a],
                   label='INFERRED — representative sealed adapter junction')
    adapted.anneal('reverse side', [*opposite_insert, added_a, reverse_body], to='forward side',
                   pair=(reverse_body.name, paired_body.name), mod5='Biotin', mod3='AmC7')
    adapted.junction('forward side', terminal_t.name, insert.name, 'Representative ligation junction')
    adapted.junction('reverse side', added_a.name, reverse_body.name, 'Representative ligation junction')
    b.op('library_ligation', 'Ligate the common adapter on the beads', S.LIGATION,
         (adapter, b.stock('library_ligase', 'NEBNext adapter ligation reagents')),
         state=adapted, inferred=True,
         geometry=AdapterLigationGeometry.known(
             'cohesive', b.x.state, adapter_view,
             statement='The published forward and reverse oligos pair and expose a 3′ dT. '
                       'The illustrated junction uses one complementary dA end; native occupancy is unassigned.'))
    b.clean('post_ligation', 'Wash beads after common adapter ligation')
    pe1 = Segment('PE1.0', TRUSEQ_P5_FULL[1:],
                  note='Published Table S2; terminal phosphorothioate bond')
    sample_index = Segment('PE2_MPX sample index', 'N' * 6, placeholder=True,
                           feature=feature('fivepseq.sample', 'sample_index', 'fixed'),
                           note='Table S2 lists twelve members; the chosen member is unassigned.')
    pe2 = Construct([Segment('PE2_MPX P7 arm', P7), sample_index,
                     Segment('PE2_MPX common 3′ arm', TRUSEQ_READ2,
                             note='Published Table S2; terminal phosphorothioate bond')],
                    name='Table S2 PE2_MPX primer family')
    fwd = b.stock('library_pe1', 'Published PE1.0 amplification primer', K.OLIGO, R.STRUCTURAL,
                  state=Construct([pe1]), source=TABLE_S2)
    rev = b.stock('library_pe2', 'Published PE2_MPX primer family', K.OLIGO, R.STRUCTURAL,
                  state=pe2, source=TABLE_S2)
    occupied_strand = b.x.state.strands['reverse side']
    indexed_copy = PrimerExtension(
        Construct(occupied_strand.segs, name='Selected washed P7MPX-bearing strand'),
        rev[0].state, len(TRUSEQ_READ2),
        'The source PE2_MPX contact can extend into the copied RNA adapter and UMI.',
        template_mod3=occupied_strand.mod3,
    ).product('Selected indexed strand')
    barcode_product = Scene.duplex(
        list(indexed_copy),
        label='INFERRED — duplex descendant of the modeled indexed primer copy',
    )
    b.op('library_pcr', 'Amplify the washed bead preparation (15–18 cycles)', S.PCR,
         (fwd, rev, b.stock('library_phusion', 'Phusion High-Fidelity PCR Master Mix with HF buffer')),
         geometry=StrandPCRGeometry(
             b.x.state,
             (PCRStrandContact('forward side', fwd[0].id, fwd[0].state, len(pe1.top)),
              PCRStrandContact('reverse side', rev[0].id, pe2, len(TRUSEQ_READ2))),
             'The PE1.0 footprint spans the copied rP5_RND handle and inferred fill of '
             'the adjoining primer overhang. PE2_MPX pairs to the sealed P7MPX body '
             'and insert-side dA. This selected geometry leaves native retention, '
             'occupancy and the sample index member open.'),
         state=barcode_product, inferred=True)
    pe1_reference = PrimerExtension(
        indexed_copy, fwd[0].state, len(pe1.top),
        'The modeled PE2_MPX daughter carries the complementary P5 region.',
    )
    g.annotate(DetailView(
        'library_pcr', 'INFERRED — regional PE1.0 contact on the modeled indexed daughter',
        pe1_reference.statement + ' Native first-cycle occupancy remains unresolved.',
        state=pe1_reference))
    g.annotate(SourceDiscrepancy(
        'library_pcr', 'Indexed PCR primer names differ',
        (SourceClaim('Published Supplemental Experimental Procedures', 'PE2_MTX'),
         SourceClaim('Published Table S2', 'PE2_MPX_01 through PE2_MPX_12')),
        'Use the ordered PE2_MPX family from Table S2.',
        'Both source locations describe the indexed primer paired with PE1.0.',
        'The specific member used for the selected sample remains unassigned.'))
    size_source = 'Author-deposited S. cerevisiae GSM1541704 in GSE63120, extraction protocol'
    beads = g.input('library_size_selection_condition', 'HighPrep beads for the 300–500 bp library',
                    K.SELECTION, source=size_source)
    retained = g.product('library_size_selection_kept', 'Recovered 300–500 bp library fraction',
                         K.MOLECULAR, state=b.x.state)
    excluded = g.product('library_size_selection_waste', 'Excluded HighPrep size-selection fractions', K.WASTE)
    g.react('library_size_selection', 'Select the 300–500 bp library fraction', S.SELECTION,
            ((b.x, R.TEMPLATE), (beads, R.SELECTION)), (retained, excluded),
            changes_molecule=False, source=size_source)
    g.discard(excluded, 'Physical size selection excludes the other fractions.')
    g.declare_reviewed_scope((beads.id, 'library_size_selection'), size_source)
    b.x = retained
    sequencer = g.input('hiseq_2000', 'Illumina HiSeq 2000', K.CONDITION, source=size_source)
    lib = g.product('native_library', 'Native 5PSeq library allocated for acquisition',
                    K.LIBRARY, state=b.x.state)
    g.react('library_load', 'Submit the recovered native library to the HiSeq 2000',
            S.GENERIC, ((b.x, R.TEMPLATE), (sequencer, R.CONDITION)), (lib,),
            changes_molecule=False, source=size_source)
    g.declare_reviewed_scope((sequencer.id, 'library_load', lib.id), size_source)
    retained_indexed_copy = Construct(
        lib.state.strands["top"].segs, name="Selected PE2_MPX-indexed 5PSeq descendant",
    )
    g.sequence(lib, SequencingPlan(
        library=retained_indexed_copy,
        acquired_roles=('Read 1', 'Read 2'),
        read_uses={
            'Read 1': 'First mate of the paired alignment used to locate tagged RNA 5′ ends.',
            'Read 2': 'Second mate of the paired alignment used to locate tagged RNA 5′ ends.',
        },
        deposited_reads=(DepositedReadLayout(
            'SRR1646629', (('Read 1', 43), ('Read 2', 44)),
            'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR1646629&rettype=full&retmode=xml'),),
        limitation='The archived mate lengths for GSM1541704 are 43 and 44 bases. '
                   'The selected sample index, physical cycles and occupied sequencing '
                   'primer sites remain open. '
                   'Barcode collapse, stop offset and periodicity are computational.'))
    g.declare_reviewed_scope(
        ("source", "barcode_oligo", "rna_ligase", "native_ligation",
         "enrichment_preparation", "poly_a_enrich", "fragment_preparation", "fragment",
         "random_hexamers", "superscript_ii", "random_rt", "rt_stop_heat", "stop_rt",
         "biotin_primer", "prime_second_strand", "phusion", "second_strand",
         "second_strand_cleanup_condition", "second_strand_cleanup",
         "streptavidin_preparation", "streptavidin_capture",
         "bound_cdna_wash_condition", "bound_cdna_wash", "end_repair_mix", "end_repair",
         "tailing_mix", "add_a", "common_adapter", "library_ligase", "library_ligation",
         "post_ligation_condition", "post_ligation", "library_pe1", "library_pe2",
         "library_phusion", "library_pcr"),
        TABLE_S2,
    )
    g.add_source_item(SourceItem(
        'native_pcr_precursor', 'Amplification-competent bead-bound precursor',
        TABLE_S2 + ' lists both PCR primers. The selected bead-bound model checks both '
        'footprints on a P7MPX-ligated duplex with the P5 overhang filled in. '
        'The representative indexed product is inferred for the retained class. '
        'Occupancy across the native population remains open.'))
    g.cover_source_item(SourceCoverage('native_pcr_precursor', 'modelled', 'library_pcr'))
    g.add_source_item(SourceItem(
        'native_deposited_layout', 'Selected paired-end sequencing run',
        'GSM1541704 and the SRR1646629 run XML identify the selected HiSeq 2000 library '
        'and fixed deposited read lengths. Table S2 specifies the indexed primer family. '
        'The selected index member and physical cycles remain open.'))
    g.cover_source_item(SourceCoverage('native_deposited_layout', 'modelled', 'library_load'))
    return g



def control_graph(*, cap_only):
    """Build the end-selection pretreatment for one independent aliquot."""
    name = 'cap_control' if cap_only else 'composite_control'
    authority = AUTHORITY + ' Supplemental Experimental Procedures, Preparation of Sequencing Libraries.'
    g = ProtocolGraph('5PSeq ' + name.replace('_', ' '), authority=authority,
                      required_output=Disposition.STORED)
    b = B.__new__(B)
    b.g = g
    def control_ends(cap_end, native_end):
        view = Scene()
        for key, label, end in (
            ('capped', 'Initially capped RNA class', cap_end),
            ('native', 'Initially monophosphorylated RNA class', native_end),
        ):
            view.strand(key, [Segment(label, '[RNA body]', placeholder=True)], mod5=end)
        return view

    b.x = g.input(name + '_rna', 'Independent 5′ end-control RNA', K.MOLECULAR,
                  state=control_ends('cap', 'P'), primary=True, source=authority)
    if cap_only:
        b.op(name + '_cip', 'Dephosphorylate the initially monophosphorylated class',
             S.CHEMICAL_CONVERSION, (b.stock(name + '_cip_stock', 'Source CIP'),),
             state=control_ends('cap', 'OH'), inferred=True)
        g.declare_reviewed_scope((name + '_cip', name + '_cip_stock'), authority)
    b.op(name + '_tap', 'Remove the cap to expose a 5′ monophosphate',
         S.CHEMICAL_CONVERSION, (b.stock(name + '_tap_stock', 'Source TAP'),),
         state=control_ends('P', 'OH' if cap_only else 'P'), inferred=True)
    g.declare_reviewed_scope((name + '_rna', name + '_tap', name + '_tap_stock'), authority)
    g.mark_terminal(Terminal(b.x.id, Disposition.UNRESOLVED, 'Further library construction is outside this pretreatment view.'))
    return g


def render_page():
    from model_completeness import markup
    from page import head, info
    from protocol_views import deposited_read_layouts
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    title = '5PSeq'
    plan = graph.sequencing['native_library']
    workflow = workflow_from_protocol_graph(
        graph, 'native_library',
        omit_unchanged={'second_strand_cleanup', 'bound_cdna_wash', 'post_end_repair_wash',
                        'post_da_wash', 'post_ligation'},
    )
    publishable = graph.publishable
    completion = ' data-protocol-complete="true"' if publishable else ''
    return '\n'.join((
        head(title), f'<main class="wrap"{completion}><h1>{title}</h1>',
        markup(graph) if publishable else '',
        '<p><a href="01_5pseq.html">Research notes</a></p>',
        info('Native 5′ phosphate library from the S. cerevisiae BY4741 monosome sample '
             'GSM1541704. The RNA-end tag marks the captured end before cDNA synthesis. '
             '<a href="#sequencing-readout">Sequencing readout</a>'),
        '<h2>From the RNA end tag to the paired-end library</h2>',
        workflow_panel(workflow, caption='Native RNA through capture and indexed library recovery'),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        info('Mapped transcript 5′ ends locate native monophosphorylated RNA decay intermediates. '
             'Read 1 (43 deposited bases) and Read 2 (44) form the archived pair. '
             'The eight random bases in the ligated RNA tag allow molecule deduplication. '
             'The indexed PCR primer supplies a separate sample identifier.'),
        panel(graph.materials['native_library'].state.rows(),
              caption='INFERRED — recovered library with the RNA end tag and indexed PCR arm'),
        sequencing_limitation(plan),
        '</section>',
        '<details><summary>Deposited mate lengths and read assignments</summary>',
        read_spec_table(tuple(
            read_spec(read, None, plan.read_uses[read], 'include')
            for read in plan.acquired_roles
        ), 'Lengths shown below describe the archive.'),
        deposited_read_layouts(plan), '</details>',
        '<details><summary>RNA capture, cDNA synthesis and full library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'native_library')),
        '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<details><summary>Independent capped and composite 5′ end controls</summary>',
        workflow_panel(workflow_from_protocol_graph(control_graph(cap_only=True), 'cap_control_tap_product'), reference=True),
        workflow_panel(workflow_from_protocol_graph(control_graph(cap_only=False), 'composite_control_tap_product'), reference=True),
        '</details>',
        '</main>',
    ))

def selftest():
    from checks import Check
    from presentation_audit import Presentation, sequencing_end_problems
    c=Check();g=protocol_graph()
    c('NativeinputretainsactualtotalRNAmixture',g.steps['native_ligation'].inputs[0].material,'source');c('Productionhasnocapenzymes',all('control'not in x.material for x in g.steps['native_ligation'].inputs),True);c('PolyAafterdirectnativeendligation',g.steps['poly_a_enrich'].inputs[0].material,'native_ligation_product');c('RNAfragmentationafterenrichment',g.steps['fragment'].inputs[0].material,'polya_enriched');c('RandomRTusesactualfragmentedRNA',g.steps['random_rt'].inputs[0].material,'fragment_product');c('Capture uses recovered second-strand cDNA',g.steps['streptavidin_capture'].inputs[0].material,'second_strand_cleanup_kept');c('Libraryusesretainedcapturefraction',g.steps['bound_cdna_wash'].inputs[0].material,'streptavidin_bound');c('CapcontrolTAPfollowsCIP',control_graph(cap_only=True).steps['cap_control_tap'].inputs[0].material,'cap_control_cip_product');c('CompositeTAPbypassesCIP',control_graph(cap_only=False).steps['composite_control_tap'].inputs[0].material,'composite_control_rna');c('Sequencing uses the recovered size-selected library',g.steps['library_load'].inputs[0].material,'library_size_selection_kept');c('Onlynativebranchsequencinginstantiated',set(g.sequencing),{'native_library'})
    c('The scoped native graph passes publication checks', g.publication_problems(), [])
    c('The two archived mate spans belong to the selected library',
      g.sequencing['native_library'].deposited_reads[0].reads,
      (('Read 1', 43), ('Read 2', 44)))
    c('Second-strand extension uses the already annealed BioNotI–P5–PET oligo',
      tuple(port.material for port in g.steps['second_strand'].inputs
            if port.role is R.SELF_PRIMER), ('second_strand_contact',))
    geometry = g.steps['library_pcr'].geometry
    c('Both primer footprints are checked on their corresponding sealed strands',
      tuple((contact.strand, contact.anneal_nt) for contact in geometry.contacts),
      (('forward side', len(TRUSEQ_P5_FULL) - 1), ('reverse side', len(TRUSEQ_READ2))))
    c('The original biotin label does not carry into the indexed PCR product',
      (g.materials['post_ligation_kept'].state.strands['reverse side'].mod5,
       tuple(strand.mod5 for strand in g.materials['native_library'].state.strands.values())),
      ('Biotin', ('', '')))
    for step_id, retained in (('add_a', 'post_end_repair_wash_kept'),
                              ('library_ligation', 'post_da_wash_kept')):
        c(f'{step_id} receives the washed bead-bound preparation',
          g.steps[step_id].inputs[0].material, retained)
    for step_id in ('end_repair', 'add_a', 'library_ligation', 'library_pcr', 'library_load'):
        scene = g.materials[g.steps[step_id].outputs[0]].state
        feature_ids = {segment.feature.id for strand in scene.strands.values()
                       for segment in strand.segs if segment.feature}
        c(f'Original molecular barcode survives {step_id}', 'fivepseq.molecule' in feature_ids, True)
    page = render_page()
    shown = Presentation()
    shown.feed(page)
    shown.close()
    c('The open workflow carries the native library to the HiSeq handoff',
      [(route['end']) for route in shown.metrics()['visible_workflow_routes']], ['native_library'])
    c('Every open reaction retains concrete sequence', shown.placeholder_outputs(), [])
    c('The sequenced library ends are supported by the open production route',
      sequencing_end_problems(page), [])
    c.report()
if __name__=='__main__':selftest()
