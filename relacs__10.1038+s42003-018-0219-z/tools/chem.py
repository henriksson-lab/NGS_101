"""Private source-qualified RELACS barcoded nuclei and ChIP preparation."""
from pathlib import Path
from dataclasses import replace
from copy import deepcopy
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'lib'))
from chemdraw import Construct, Scene, Segment, feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from illumina import NEBNEXT_HAIRPIN, NEBNEXT_UNIVERSAL_PRIMER, P7, TRUSEQ_READ2
from hairpin import Hairpin
from circular import ClosedCircle
from protocol_model import role
from endprep import EndPreparedDuplex, dA_tailed_scene
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import DepositedReadLayout, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceCoverage,SourceItem,DetailView,SourceDiscrepancy,SourceClaim,AnnotationSlot
AUTHORITY = ("Published PMC6281648 Methods 145–201 and Supplementary Fig. 1C/Table 2. "
             "The cited detailed protocol and vendor manual support scoped reference views.")
HAIRPIN_ORDERS_SOURCE = (
    "Published Supplementary Table 2 and the Protocol Exchange v1 attachment, "
    "RELACS barcodes worksheet (same 20 baseline orders)."
)
PCR_ARMS_SOURCE = (
    "Published RELACS, PMC6281648 Methods line 189; companion Protocol Exchange v1 §7; "
    "NEBNext Multiplex Oligos Sets 1–4 combined manual, rev. 8.0 (June 2024), pp. 5–8."
)
SOURCE_ORDERS=('/5Phos/ATAATATCAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTGATATTAT*T', '/5Phos/AAAGCGGCAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTGCCGCTTT*T', '/5Phos/GCGAATGCAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTGCATTCGC*T', '/5Phos/CTGGCGGCAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTGCCGCCAG*T', '/5Phos/CCAACTCGAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTCGAGTTGG*T', '/5Phos/GAAAATTTAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTAAATTTTC*T', '/5Phos/CAAACGCTAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTAGCGTTTG*T', '/5Phos/CTGACGCCAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTGGCGTCAG*T', '/5Phos/CCAGTATGAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTCATACTGG*T', '/5Phos/AAAATGCTAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTAGCATTTT*T', '/5Phos/GTGACTAGAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTCTAGTCAC*T', '/5Phos/ATGACAGAAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTTCTGTCAT*T', '/5Phos/GGAACAGCAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTGCTGTTCC*T', '/5Phos/CTGGCTCTAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTAGAGCCAG*T', '/5Phos/AGGGACTGAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTCAGTCCCT*T', '/5Phos/CAGGTAATAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTATTACCTG*T', '/5Phos/AAAACACTAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTAGTGTTTT*T', '/5Phos/AAGGGATGAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTCATCCCTT*T', '/5Phos/GCGAAGCAAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTTGCTTCGC*T', '/5Phos/GGGAGACGAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTCGTCTCCC*T', '/5Phos/AAAGCGGCNNAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNGCCGCTTT*T', '/5Phos/CCAACTCGNNAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNCGAGTTGG*T', '/5Phos/CAGGTAATNNAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNATTACCTG*T', '/5Phos/AAGGGATGNNAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNCATCCCTT*T', '/5Phos/GGGAGACGNNAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNCGTCTCCC*T', '/5Phos/AAAGCGGCNNNAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNGCCGCTTT*T', '/5Phos/CCAACTCGNNNAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNCGAGTTGG*T', '/5Phos/CAGGTAATNNNAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNATTACCTG*T', '/5Phos/AAGGGATGNNNAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNCATCCCTT*T', '/5Phos/GGGAGACGNNNAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNCGTCTCCC*T', '/5Phos/AAAGCGGCNNNNAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNNGCCGCTTT*T', '/5Phos/CCAACTCGNNNNAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNNCGAGTTGG*T', '/5Phos/CAGGTAATNNNNAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNNATTACCTG*T', '/5Phos/AAGGGATGNNNNAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNNCATCCCTT*T', '/5Phos/GGGAGACGNNNNAGATCGGAAGAGCACACGTCTGAACTCCAGTC/ideoxyU/ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNNCGTCTCCC*T')
BARCODES=tuple(x.removeprefix('/5Phos/')[:8]for x in SOURCE_ORDERS[:20])
NUCLEAR_BARCODE = feature("relacs.nuclear_sample", "sample_index", "whitelist",
                          whitelist="PublishedSI1Table2Bar1–20",
                          note="Initial cell population, not a single-cell UMI")

def barcoded_hairpin(bc):
    left,right=('A'+NEBNEXT_HAIRPIN).split('U')
    return Hairpin('Source-local RELACS barcode hairpin',
                   bc+left+'U'+right+revcomp(bc)+'T',21,overhang_3_len=1)


def opened_chromatin(closed):
    """Excise the two dU segments from the retained representative backbone."""
    backbone = tuple(closed.linear)
    first_cut, second_cut = (
        i for i, part in enumerate(backbone) if part.name.startswith("physicaldeoxyU") and part.top == "U"
    )

    def strand(parts):
        right, right_barcode, adapter_t, *body, insert_a, left_barcode, left = parts
        hairpin = barcoded_hairpin(left_barcode.top)
        stem_length = hairpin.stem_len - len(left_barcode)
        rendered = (
            replace(right, name="5′ fork arm", top=right.top[:-stem_length], inferred=True),
            replace(right, name="5′ stem", top=right.top[-stem_length:]),
            replace(right_barcode, name="5′ barcode"),
            replace(adapter_t, name="adapter T"),
            *body,
            replace(insert_a, name="insert A"),
            replace(left_barcode, name="3′ barcode"),
            replace(left, name="3′ stem", top=left.top[:stem_length]),
            replace(left, name="3′ fork arm", top=left.top[stem_length:], inferred=True),
        )
        return rendered, body

    top, insert = strand(backbone[second_cut + 1:] + backbone[:first_cut])
    bottom, other = strand(backbone[first_cut + 1:second_cut])

    scene = Scene()
    scene.strand("top", top, mod5="phosphate", mod3="phosphate",
                 label="INFERRED USER-opened precursor, representative Bar1")
    scene.anneal("bottom", bottom, to="top", pair=(other[1].name, insert[1].name),
                 unpaired=("5′ fork arm", "3′ fork arm"), mod5="phosphate", mod3="phosphate")
    for name in ("top", "bottom"):
        body = (insert if name == "top" else other)[0].name
        scene.junction(name, "adapter T", body)
        scene.junction(name, "insert A", "3′ barcode")
    scene.note("top", "The insert width is schematic. The source figure shows the "
               "two opened adapters, and the published orders supply the representative barcode.")
    return scene


def pcr_primer_references(opened):
    """Derive two conditional contacts using the common single-index primer arms."""
    template = opened.strands["top"]
    fork_and_stem = template.segs[-2:]
    index = Segment("Study i7 window", "XXX...XXX", placeholder=True, inferred=True,
                    feature=feature("relacs.chip_library_index", "sample_index", "unknown"),
                    note="Schematic width. The physical index interval and member are unassigned.")
    indexed = Construct([
        Segment("P7 arm", P7, inferred=True), index,
        Segment("Common index-primer arm", TRUSEQ_READ2, inferred=True,
                note="Vendor phosphorothioate bond before terminal T"),
    ], name="Inferred NEB single-index primer family")
    first = PrimerExtension(
        Construct(template.segs, name="Denatured Bar1 reference strand"), indexed,
        sum(len(part) for part in fork_and_stem),
        "Indexed primer contact on one opened Bar1 reference arm.", template_mod3=template.mod3,
    )
    copy = first.product("Representative indexed-primer daughter")
    universal = Construct([
        Segment("Universal primer", NEBNEXT_UNIVERSAL_PRIMER, inferred=True,
                note="Vendor phosphorothioate bond before terminal T"),
    ], name="Inferred NEB universal primer")
    other_arm = template.segs[:2]
    opposite = PrimerExtension(
        copy, universal, sum(len(part) for part in other_arm),
        "Full copying of the opposite opened arm creates the longer universal-primer contact.",
    )
    return first, opposite


def hairpin_scene(barcode=None, *, folded=True):
    bc=barcode or BARCODES[0]
    if bc not in BARCODES:raise ValueError('Selectpublishedbaselinebarcode')
    left,right=('A'+NEBNEXT_HAIRPIN).split('U')
    barcoded_hairpin(bc)
    sc=Scene();sc.strand('hairpin',[Segment('nuclear_sample_barcode',bc,feature=NUCLEAR_BARCODE),Segment('canonicalhairpinleft',left),Segment('physicaldeoxyU','U',note='SourceinternalDNAuracil; USERopensloopafterChIP'),Segment('canonicalhairpinright',right),Segment('nuclear_barcode_complement',revcomp(bc),feature=NUCLEAR_BARCODE),Segment('terminal3T','T',note='SourcePSbondimmediatelybeforethisT; physicalnucleotide, noextraPSbase')],mod5='P')
    if folded:
        sc.ligation_end('hairpin','terminal3T',kind='cohesive',polarity='3-prime',text='Source3Tprotrusion/5Psinglehairpin compatiblewithsource3AdA-tailedchromatin; occupiedwholejunctionunassembled')
    return sc

def barcoded_chromatin(prepared, folded_adapter):
    """Fully ligated representative from Supplementary Fig. 1C step 1."""
    hairpin = tuple(folded_adapter.strands['hairpin'].segs)
    *top, top_tail = prepared.strands['top'].segs
    *reciprocal, bottom_tail = prepared.strands['bottom'].segs
    adenylate = replace(top_tail, name='insert 3′ dA')
    other_adenylate = replace(bottom_tail, name='reciprocal insert 3′ dA')
    second_hairpin = tuple(replace(part, name=part.name + " on second hairpin") for part in hairpin)
    backbone = Construct(
        (*top, adenylate, *hairpin, *reciprocal, other_adenylate, *second_hairpin),
        name='INFERRED — Bar1 chromatin with two sealed hairpins',
    )
    return ClosedCircle(backbone, second_hairpin[-1].name, top[0].name)


PAGE_FILE = 'relacs.html'


def render_page():
    from chemdraw import MolecularState, Workflow
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import assemble_page, deposited_read_layouts
    import seqprimers as sp

    graph = protocol_graph()
    materials = graph.materials
    title = 'RELACS — multiplexed nuclear chromatin libraries'
    plan = graph.sequencing['library']
    library = Construct(materials['pcr_product'].state.strands['top'].segs)
    reads = (
        sp.read_spec('Read 1', '75 deposited', 'Eight-base nuclear barcode, then chromatin sequence from one end',
                  plan.read_uses['Read 1']),
        sp.read_spec('Index 1 (i7)', None, 'ChIP or input library identity in the published design',
                  'undetermined'),
        sp.read_spec('Read 2', '75 deposited', 'Eight-base nuclear barcode, then chromatin sequence from the other end',
                  plan.read_uses['Read 2']),
    )
    route = Workflow(MolecularState('INFERRED — end-prepared chromatin DNA inside the nuclei',
                                   tuple(materials['endprep_product'].state.rows())), track_graph=False)
    for key, title_text, caption in (
        ('barcode_ligate_product', 'Attach a nuclear barcode hairpin at each end',
         'Bar1 is a published reference order. Each illustrated dT end meets one DNA dA overhang.'),
        ('chip_dna_kept', 'Recover barcoded DNA from the H3K27ac-enriched chromatin',
         'Pooling and ChIP selection preserve the illustrated hairpin-bearing DNA class.'),
        ('user_open_product', 'Open the retained hairpins at the dU sites',
         'The same prepared reaction components proceed to amplification.'),
        ('ampure_second_kept', 'Copy the opened DNA into an indexed library',
         'The inferred product retains the nuclear barcode at both ends. The exact i7 sequence is unresolved.'),
    ):
        route.react(title_text, materials[key].state.rows(), note=caption)
    return assemble_page(graph, (
        head(title), f'<main class="wrap" data-protocol-complete="true"><h1>{title}</h1>',
        '<p>Hairpin adapters carrying an eight-base nuclear barcode are ligated to chromatin '
        'inside fixed nuclei. Barcoded nuclei are pooled for one ChIP, and the opened '
        'hairpins become the read sites of an indexed library.</p>',
        '<p><a href="https://doi.org/10.1038/s42003-018-0219-z">Arrigoni et al. (2018)</a> · '
        '<a href="01_relacs.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From barcoded nuclei to the indexed chromatin library</h2>',
        workflow_panel(route),
        '<details><summary>Full nuclei barcoding, ChIP and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Conditional adapter and PCR contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<p>Both mates begin with the eight-base barcode of the source nuclear '
        'population and read into opposite chromatin ends. The separate i7 design '
        'identifies the ChIP or input library. The acquired index setting remains '
        'open for the matched run.</p>',
        sp.diagram(library, (sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['R2']),
                   caption='INFERRED — paired genomic read directions and candidate i7 '
                           'direction on the Bar1 reference library'),
        sp.read_spec_table(reads),
        AnnotationSlot.SEQUENCING,
        info('Supplementary Figure 1C supports the closed and then USER-opened '
             'representative. Bar1 illustrates one published adapter order. '
             'The inferred PCR arms follow the published single-index format and its common '
             'vendor primer sequences. The exact i7 interval and occupied sites remain open. '
             'Denaturation and loading follow the standard Illumina workflow; the study '
             'names no guide revision.'),
        '<details><summary>Deposited mate lengths and original sequencing settings</summary>',
        info(plan.limitation),
        deposited_read_layouts(plan),
        '</details>',
        '</section>',
        '<details><summary>Published source discrepancies: hairpin stock units and bead ratio</summary>',
        AnnotationSlot.BEFORE_WORKFLOW,
        '</details>',
        '</main>',
    ))


def unknown_scene():
    sc=Scene();sc.strand('unassembled',[Segment('wholemoleculesunassembled','[unassembled]',placeholder=True)]);return sc

def protocol_graph():
    g=ProtocolGraph('RELACS selectedHepG2baselinebarcodednuclei/pooledH3K27acChIP',authority=AUTHORITY,representation='published_instance')
    x=g.input('fixed_cells','ActualFA-fixedHepG2sourcepellet; sourceapprox500000nuclei processinggroup, exactidentityunassigned',K.BIOLOGICAL,primary=True)
    def inp(k,label,kind=K.CONDITION,role=R.CONDITION,**kw):return g.input(k,label,kind,**kw),role
    def op(k,label,ports=(),*,kind,product='Actualsourceheterogeneousmixture; wholeoccupiedmolecules/products/ends/yieldsunassembled',state=None,**kw):
        nonlocal x
        y=g.product(k+'_product',product,K.MOLECULAR,state=state)
        if kind==S.GENERIC:kw['changes_molecule']=False
        g.react(k,label,kind,((x,R.TEMPLATE),)+tuple(ports),(y,),**kw);x=y
    def clean(k,label,ports=(),*,state=None):
        nonlocal x
        y=g.product(k+'_kept','Actualretainedphysicalfraction; recovery/carryoverunassigned',K.MOLECULAR,state=state);w=g.product(k+'_waste','Actualremovedworkupfractions',K.WASTE)
        g.react(k,label,S.CLEANUP,((x,R.TEMPLATE),inp(k+'_conditions',label))+tuple(ports),(y,w));g.discard(w,'Actualsourcephysicalworkup; noperfectpurityclaim');x=y
    def alloc(k,label,rest='Actualuntransferredstock; quantity/fateunassigned',qc=False):
        nonlocal x
        u = g.product(k + '_used', label, K.QC if qc else K.MOLECULAR, state=x.state)
        r = g.product(k + '_rest', rest, K.MOLECULAR, state=x.state)
        g.react(k, label, S.SPLIT, ((x, R.TEMPLATE),), (u, r), changes_molecule=False)
        g.mark_terminal(Terminal(u.id if qc else r.id, Disposition.QC if qc else Disposition.UNRESOLVED,
                                 label if qc else rest))
        x = r if qc else u
        return u
    def components(k,label,spec,prepared=True):
        stock=g.input(k,label,K.MOLECULAR);out=[];ports=[]
        for suffix,kind,role,text in spec:
            m=g.product(k+'_'+suffix,text,kind);out.append(m);ports.append((m,role))
        g.react(k+'_components','CopresentcomponentsofONEactualpreparedstock, nofreshduplicateadditions'if prepared else'Inventorygroupofactualseparatestocks; nopremixpackagingclaim',S.GENERIC,((stock,R.TEMPLATE),),tuple(out),changes_molecule=False);return tuple(ports)
    extraction_source = 'Published RELACS Methods, Nuclei extraction by sonication (NEXSON)'
    op('nexson', 'Extract intact nuclei by sonication in lysis buffer',
       ports=(inp('lysis_supplies','Lysis buffer with Igepal and protease inhibitor',
                  K.MOLECULAR,R.STRUCTURAL),
              inp('nexson_conditions','Covaris E200, 75 W, 2% duty factor, 200 cycles per burst; 60–120 s for HepG2')),
       kind=S.EXTRACTION, product='Suspension of released nuclei and residual cell material',
       changes_molecule=False, source=extraction_source)
    g.declare_reviewed_scope(('lysis_supplies','nexson_conditions','nexson'),extraction_source)
    # The Methods describe the column-DNA cell estimate for tissue samples.
    # This graph follows the HepG2 route.
    clean('nuclei_pellet','Sourceapprox500000nuclei1000g5min')
    swelling_source = 'Published RELACS Methods, Nuclei swelling and Nuclei digestion'
    op('swell', 'Resuspend the nuclei pellet in 0.5% SDS to swell the nuclei',
       (inp('swelling_sds', 'Source 50 µl SDS solution', K.MOLECULAR, R.STRUCTURAL),
        inp('swelling_incubation', 'Source 10 min at room temperature')),
       kind=S.GENERIC, product='SDS-treated swollen nuclei', source=swelling_source)
    op('quench_swelling_sds', 'Quench the SDS with Triton X-100 and water',
       (inp('swelling_triton', 'Source Triton X-100 and water to quench SDS'),),
       kind=S.QUENCHING, product='Quenched swollen-nuclei preparation', source=swelling_source)
    op('prepare_nuclei_digest', 'Add CutSmart buffer and protease inhibitors before digestion',
       (inp('cut_buffer', 'Source 25 µl CutSmart and 2.5 µl 100× protease inhibitor cocktail'),),
       kind=S.GENERIC, product='Quenched nuclei prepared for CviKI-1 digestion', source=swelling_source)
    g.declare_reviewed_scope(('swelling_sds', 'swelling_incubation', 'swell', 'swelling_triton',
                              'quench_swelling_sds', 'cut_buffer', 'prepare_nuclei_digest'),
                             swelling_source)
    restriction_fragment = Construct([
        Segment('CviKI-1 left cut-adjacent base', 'C'),
        Segment('Unknown chromatin insert', 'X' * 24, placeholder=True),
        Segment('CviKI-1 right cut-adjacent base', 'G'),
    ], name='Representative blunt CviKI-1 fragment')
    cut = Scene.duplex(list(restriction_fragment), label=restriction_fragment.name)
    op('digest', 'Digest chromatin in nuclei with CviKI-1',
       (inp('cviki', 'CviKI-1 restriction enzyme', K.CATALYST, R.CATALYST),
        inp('digest_conditions', 'Source 20 °C, 16 h, 800 rpm')),
       kind=S.DIGESTION, state=cut)
    clean('nuclei_wash', 'Wash nuclei to remove active restriction enzyme',
          (inp('wash_bsa', 'BSA in the nuclear wash', K.MOLECULAR, R.STRUCTURAL),),
          state=cut)
    digestqc=alloc('digest_qc','Actual10–20ulnucleidigestionQCaliquot',qc=True)
    qc_buffer=g.input('digest_qc_buffer','ChIP elution buffer and NaCl',K.CONDITION)
    qc_rnase=g.input('digest_qc_rnase','DNase-free RNase A',K.CATALYST)
    qc_protease=g.input('digest_qc_protease','Proteinase K',K.CATALYST)
    treated_qc=g.product('digest_qc_treated','De-crosslinked analytical DNA mixture',K.MOLECULAR)
    g.react('digest_qc_treatment','Treat the digestion QC aliquot with RNase A and proteinase K, then heat',
            S.DEPROTEINIZATION,((digestqc,R.TEMPLATE),(qc_buffer,R.CONDITION),
                               (qc_rnase,R.CATALYST),(qc_protease,R.CATALYST)),(treated_qc,))
    qc_column=g.input('digest_qc_column','Qiagen PCR purification column',K.SELECTION)
    qd=g.product('digest_qc_dna','Recovered analytical DNA for Qubit and capillary electrophoresis',K.QC)
    qc_excluded=g.product('digest_qc_excluded','Fractions excluded by the QC purification column',K.WASTE)
    g.react('digest_qc_workup','Recover analytical DNA from the column',S.CLEANUP,
            ((treated_qc,R.TEMPLATE),(qc_column,R.SELECTION)),(qd,qc_excluded))
    g.discard(qc_excluded,'Excluded during analytical DNA purification')
    g.terminals.pop(digestqc.id)
    g.mark_terminal(Terminal(qd.id,Disposition.QC,'Qubit DNA quantification and capillary sizing'))
    clean('barcode_pellet','Sourceremainingnucleipellet/resuspend25ulper100–100000nuclei', state=x.state)
    alloc('barcode_well','Actual25ulnucleialiquotforonebarcodingwell')
    prep=components('endprep_mix','Actual1.5ulNEBNextUltraIIendprepenzymemix',[
        ('enzyme',K.CATALYST,R.CATALYST,'Actualend-repair/A-tailing enzymeclasses, identities/dosesunassembled'),('other',K.MOLECULAR,R.STRUCTURAL,'Otheractualendprepmixcomponentsunassembled')])
    tailed = dA_tailed_scene(
        EndPreparedDuplex(Construct(x.state.strands['top'].segs),
                          five_prime_phosphate=None, overhang_inferred=True),
        label='INFERRED — representative ligation-ready chromatin fragment')
    op('endprep','Source25ulnuclei+1.5enzyme+3.5buffer20C30min65C5min',prep+(inp('endprep_buffer','Actual3.5ulendprepreactionbuffer; nucleotideco-components/stockformulationunassembled',K.MOLECULAR,R.STRUCTURAL),),kind=S.END_REPAIR, state=tailed,
       product='Sourceend-repaired3A-tailedchromatinclassesinsidenuclei plusunprocessedclasses; wholemoleculesunassembled')
    hairpin=g.input('hairpin_stock','RELACS hairpin barcode oligo; Bar1 illustrates one published order',
                    K.OLIGO,state=hairpin_scene(folded=False),source=HAIRPIN_ORDERS_SOURCE,
                    chemical_state={'raw_order':SOURCE_ORDERS[0],'five_prime':'P','internal_dU':8+len(('A'+NEBNEXT_HAIRPIN).split('U')[0]),'phosphorothioate':'Bondimmediatelybeforeterminal3T; noextraresidue','source_concentrations':'Mainliteral100mMstock/15mManneal retained, interpretationunassigned','baseline':'20nuclearbarcodes; 15UMIvariantsnotselected'})
    annealed=g.product('hairpin_annealed','Actualsourcefoldedbarcodehairpinstock; partialfold/occupancyunassigned',K.ADAPTER,state=hairpin_scene())
    g.react('hairpin_anneal', 'Heat the hairpin oligo and cool to room temperature',
            S.FOLDING, ((hairpin, R.TEMPLATE),
                        inp('hairpin_buffer', '10 mM Tris pH 8, 50 mM NaCl, 1 mM EDTA; 95 °C for 2 min, then slow cooling')),
            (annealed,), reason='The source describes intramolecular folding. Complete stem occupancy remains unresolved.')
    used = g.product('hairpin_used', '1.2 µL of folded barcode adapter', K.ADAPTER,
                     state=annealed.state)
    rest = g.product('hairpin_rest', 'Remaining folded adapter stock', K.ADAPTER,
                     state=annealed.state)
    g.react('hairpin_allocation', 'Allocate folded barcode adapter to the well', S.SPLIT,
            ((annealed, R.TEMPLATE),), (used, rest), changes_molecule=False)
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, 'Unused adapter stock.'))
    lig=components('ligation_master','Actual15ulNEBNextUltraIIligationmastermix',[
        ('ligase',K.CATALYST,R.CATALYST,'Actualligasecomponentclassofsame15ulstock'),('other',K.MOLECULAR,R.STRUCTURAL,'Othercopresentligationmasterco-componentsunassembled')])
    retained = x
    closed = barcoded_chromatin(retained.state, used.state)
    op('barcode_ligate','INFERRED — representative doubly sealed hairpin product; source1.2ulhairpin+15ulligmaster+.5enhancer30C15min20C15min',((used,R.STRUCTURAL),)+lig+(inp('lig_enhancer','Actual.5ulligationenhancer',K.MOLECULAR,R.STRUCTURAL),),kind=S.LIGATION,state=closed,geometry=AdapterLigationGeometry.known('cohesive',retained.state,used.state,statement='SourceSI1known5P/hairpin3T/PS-protectedterminalT compatiblewithsource3Arecipientclass; population occupancy and alternate ligation products remain open.'))
    op('inhibit_ligase','Source4.7ul3MNaClperwell',ports=(inp('lig_stop','Actual4.7ul3MNaCl'),),kind=S.QUENCHING,state=closed)
    other=g.input('other_barcoded_nuclei','Otheractualindependentlybarcoded/inhibitednucleicontributions; samplecount/barcodes/quantitiesunassigned; upstreampreparationoutside singledetailedbranch',K.MOLECULAR)
    pool=g.product('pooled_nuclei','Actualpooledbarcodednuclei',K.MOLECULAR,state=x.state);g.react('pool_nuclei','Physicallypoolactualindependentlybarcodednucleicontributions',S.POOL,((x,R.TEMPLATE),(other,R.TEMPLATE)),(pool,));x=pool
    pellet1=g.product('pellet_first','Actual5000g10min20Cnucleipellet',K.MOLECULAR,state=pool.state);super1=g.product('super_first','ActualfirstsupernatantRETAINEDforrescue',K.MOLECULAR)
    g.react('first_spin','Source5000g10min20C; retainpelletANDsupernatantforrescue',S.SPLIT,((x,R.TEMPLATE),),(pellet1,super1))
    pellet2=g.product('pellet_rescue','Actual11000g5min20CrescuepelletfromFIRSTsupernatant',K.MOLECULAR);super2=g.product('super_final','Actualpostrescuefinalsupernatant; fateunassigned',K.MOLECULAR)
    g.react('rescue_spin','Re-spinactualfirstsupernatantat11000g5min20C',S.SPLIT,((super1,R.TEMPLATE),),(pellet2,super2));g.mark_terminal(Terminal(super2.id,Disposition.UNRESOLVED,'Postrescuesupernatantnotautomaticallyreturnedtochromatin'))
    pellets=g.product('combined_pellets','Actualcombinedfirst+rescuednucleipellets',K.MOLECULAR,state=pellet1.state);g.react('combine_pellets','PoolBOTHactualpellets',S.POOL,((pellet1,R.TEMPLATE),(pellet2,R.TEMPLATE)),(pellets,));x=pellets
    release_source = "Published PMC6281648 Methods, Nuclei pooling and chromatin release, line 173"
    buffer = g.input('shear_buffer', 'Shearing buffer for resuspending the combined pellets',
                     K.CONDITION, source=release_source)
    sonication = g.input('release_sonication', 'Source Covaris treatment for nuclei lysis',
                         K.CONDITION, source=release_source)
    released = g.product('released_chromatin', 'Released barcoded chromatin and lysis companions',
                         K.MOLECULAR, state=closed, inferred=True, source=release_source)
    g.react('release_chromatin', 'Release the barcoded chromatin by sonication-assisted nuclei lysis',
            S.EXTRACTION, ((x, R.TEMPLATE), (buffer, R.CONDITION), (sonication, R.CONDITION)),
            (released,), source=release_source, changes_molecule=False,
            reason='Retains one illustrative hairpin-bearing fragment. Shearing or loss of other '
                   'molecules and chromatin recovery are unassigned.')
    g.declare_reviewed_scope(('shear_buffer', 'release_sonication', 'release_chromatin'), release_source)
    x = released
    op('chip_dilute', 'Dilute released barcoded chromatin in iC1 plus protease inhibitor',
       ports=(inp('ic1_stock','Actual iC1 and protease-inhibitor supplies',K.MOLECULAR,R.STRUCTURAL),),
       kind=S.GENERIC, state=x.state,
       product='Diluted barcoded chromatin preparation for ChIP')
    alloc('chip_aliquot','Actual200ulChIPaliquot','Actualotherbarcodedchromatinstock/otherChIPcontributions; amounts/fatesunassigned')
    op('antibody','SelectedsourceH3K27ac1–2ugaccordinginputcount/10h4C',(inp('h3k27ac','ActualsourceH3K27acantibody; specificinputcountbranchunassigned',K.MOLECULAR,R.STRUCTURAL),),kind=S.BINDING)
    bound=g.product('chip_bound','ActualproteinA-beadboundimmunocomplexes',K.MOLECULAR);unbound=g.product('chip_unbound','ActualunboundChIPfraction',K.WASTE)
    g.react('chip_capture','SourceproteinAconjugatedmagneticbeads3h4C',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),inp('protein_a_beads','ActualproteinAmagneticbeads',K.SELECTION,R.SELECTION)),(bound,unbound));g.discard(unbound,'ActualexcludedChIPunboundfraction');x=bound
    for wash_number in range(1, 5):
        clean(f'chip_wash_{wash_number}', f'Wash captured immunocomplexes for 5 min with iDeal buffer {wash_number}')
    eluate = g.product('chip_eluate', 'Manually recovered ChIP eluate', K.MOLECULAR)
    residual = g.product('chip_residual', 'Residual bead material', K.MOLECULAR)
    elution_source = ('Published RELACS ChIP Methods, PMC6281648 line 185; '
                      'companion Protocol Exchange 10.1038/protex.2018.098, section 6 steps 37–39')
    g.react('chip_elute', 'Manually recover the ChIP eluate', S.CLEANUP,
            ((x, R.TEMPLATE),
             inp('chip_elution_supplies',
                 'ChIP elution buffer in the companion protocol. Exact study formulation remains open.',
                 source=elution_source)),
            (eluate, residual), source=elution_source)
    g.declare_reviewed_scope(('chip_elution_supplies',), elution_source)
    g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED, 'Residual bead material after elution.'))
    x = eluate
    de_crosslink_source = ('Arrigoni et al., ChIP Methods; companion Protocol Exchange '
                           '10.1038/protex.2018.098, section 6 step 40')
    op('de_crosslink', 'INFERRED — retain ligated DNA through RNA digestion and crosslink reversal',
       (inp('rnasea', 'RNase A named in the study Methods', K.CATALYST, R.CATALYST,
            source=de_crosslink_source),
        inp('proteolysis', 'Proteinase K in the companion protocol', K.CATALYST, R.CATALYST,
            inferred=True, source=de_crosslink_source),
        inp('de_crosslink_conditions',
            'Study heating program; the companion protocol includes NaCl', source=de_crosslink_source)),
       kind=S.DEPROTEINIZATION,
       product='DNA-bearing mixture after RNA digestion, proteolysis and crosslink reversal',
       state=closed, source=de_crosslink_source)
    g.declare_reviewed_scope(('rnasea', 'proteolysis', 'de_crosslink_conditions', 'de_crosslink'),
                             de_crosslink_source)
    purification_source = 'Published PMC6281648 Methods, ChIP, JATS line 185'
    minelute = g.input('chip_dna_column', 'Qiagen MinElute column, 28006', K.SELECTION,
                       source=purification_source)
    chip_dna = g.product('chip_dna_kept', '20 µL recovered de-crosslinked DNA eluate',
                         K.MOLECULAR, state=x.state)
    chip_dna_waste = g.product('chip_dna_waste', 'Excluded MinElute workup fractions', K.WASTE)
    g.react('chip_dna', 'Purify and recover crosslink-reversed DNA by MinElute',
            S.CLEANUP, ((x, R.TEMPLATE), (minelute, R.SELECTION)), (chip_dna, chip_dna_waste),
            changes_molecule=False, source=purification_source)
    g.discard(chip_dna_waste, 'Excluded column fractions; composition and carryover unassigned.')
    g.declare_reviewed_scope(('chip_dna_column', 'chip_dna'), purification_source)
    x = chip_dna
    alloc('pcr_input','Actual18ulof20ulChIPDNA','Actualnominal2ulof20ulChIPDNAuntransferred')
    pc=components('pcr_master','One 25 µL NEBNext Ultra II Q5 Master Mix stock',[
        ('polymerase',K.CATALYST,R.CATALYST,'ActualPCRpolymeraseclasscopresentinsame25ulstock'),('nts',K.MOLECULAR,R.STRUCTURAL,'ActualPCRnucleotideclasscopresentinsame25ulstock'),('conditions',K.CONDITION,R.CONDITION,'ActualPCRbufferco-components')])
    opening_source = 'Published RELACS Methods, Library amplification for RELACS ChIP-seq samples'
    user = g.input('user', '3 µL USER enzyme', K.CATALYST, source=opening_source)
    opening_condition = g.input('user_temperature', '37 °C incubation for 15 minutes',
                                K.CONDITION, source=opening_source)
    g.declare_reviewed_scope((opening_condition.id,), opening_source)
    primers=components('primer_supplies','Actual2ul10uMuniversal+2ul10uMindexedprimerstocks, aggregateinventorynotpremix',[
        ('universal',K.OLIGO,R.STRUCTURAL,'ActualuniversalPCRprimer; wholeordernotassembledinselectedpass'),('indexed',K.OLIGO,R.STRUCTURAL,'ActualindexedChIPPCRprimer; wholebody/indexidentityunassigned')],prepared=False)
    opened=g.product('user_open_product','Source opened hairpin DNA plus co-present USER and unreacted classes',K.MOLECULAR,state=opened_chromatin(x.state),inferred=True)
    indexed_reference, universal_reference = pcr_primer_references(opened.state)
    primer_references = {
        'primer_supplies_indexed': indexed_reference.primer,
        'primer_supplies_universal': universal_reference.primer,
    }
    carried=[];carryports=[]
    for m,port_role in pc+primers:
        reference = primer_references.get(m.id)
        c=g.product('carried_'+m.id, 'Same physical component carried through the USER incubation: '+m.label,
                    m.kind, state=reference if reference is not None else m.state,
                    source=(PCR_ARMS_SOURCE
                            if reference is not None else m.source),
                    inferred=reference is not None)
        carried.append(c);carryports.append((c,port_role))
    g.react('user_open','Source18DNA+25PCRmaster+3USER+2universal+2indexed/37C15min; retainPCRcomponents',S.DIGESTION,((x,R.TEMPLATE),)+pc+((user,R.CATALYST),(opening_condition,R.CONDITION))+primers,(opened,)+tuple(carried),source=opening_source,reason='SourceUSERdUopeningpositive; fullopenedDNA/endchemistry/coproduceduracilunassembled. PCRcomponentportsinventorysamephysicalmixture, notseparationorfreshadditions.');x=opened
    index_daughter = indexed_reference.product('Representative Bar1 indexed daughter')
    index_product_view = Scene()
    index_product_view.strand('Indexed daughter', list(index_daughter),
                              label='INFERRED — indexed strand with study i7 unassigned')
    g.annotate(DetailView(
        opened.id, 'INFERRED — selected indexed copy of the opened Bar1 strand',
        'The copied strand preserves the Bar1 region and carries the unassigned i7 interval. '
        'This daughter has the opposite universal-primer contact.',
        state=index_product_view))
    copied = universal_reference.product('Representative fully copied single-index descendant')
    copied_duplex = Scene.duplex(list(copied), label='INFERRED — conditional Bar1 library duplex')
    op('pcr','INFERRED reference — amplify the opened Bar1 library in the source PCR',
       ports=tuple(carryports), kind=S.PCR, state=copied_duplex,
       geometry=StrandPCRGeometry(
           opened.state,
           (PCRStrandContact('top', 'carried_primer_supplies_indexed',
                             indexed_reference.primer, indexed_reference.anneal_nt),),
           'INFERRED common indexed-primer contact on the retained opened Bar1 arm. '
           'The universal primer contact is on the indexed daughter. The study '
           'i7 sequence and occupied sites remain open.'))
    g.annotate(DetailView(
        'pcr', 'INFERRED — universal primer on the representative indexed daughter',
        'A complete copy of the opened Bar1 strand produces the opposite 33-base tract. '
        'The vendor universal primer pairs to that daughter. Study-level primer occupancy '
        'and full product distributions remain unresolved.',
        universal_reference))
    clean('ampure_first','Source.9xAMPure', state=copied_duplex)
    clean('ampure_second','Source1xAMPure', state=copied_duplex)
    g.declare_reviewed_scope(
        ('ampure_first_conditions', 'ampure_first', 'ampure_second_conditions', 'ampure_second'),
        'Published RELACS Methods, RELACS ChIP-seq library preparation, line 189',
    )
    qc_source = 'Published RELACS, Library quality control and sequencing, PMC6281648 line 197'
    qubit_sample = g.product('qubit_sample', 'Analytical library aliquot for Qubit', K.QC)
    fragment_sample = g.product('fragment_sample', 'Analytical library aliquot for Fragment Analyzer', K.QC)
    retained = g.product('library_qc_retained', 'Library stock reserved outside the assays',
                         K.MOLECULAR, state=x.state)
    g.react('allocate_library_qc', 'Allocate library material for concentration and sizing assays',
            S.SPLIT, ((x,R.TEMPLATE),), (qubit_sample,fragment_sample,retained),
            changes_molecule=False, source=qc_source)
    qubit = g.input('qubit_dna_hs', 'Qubit DNA HS assay Q32851', K.CONDITION)
    measured = g.product('qubit_qc_used', 'Assayed Qubit material', K.QC)
    concentration = g.product('measured_concentration', 'Measured library DNA concentration', K.CONDITION)
    g.react('measure_qubit', 'Measure library DNA concentration',
            S.GENERIC, ((qubit_sample,R.TEMPLATE),(qubit,R.CONDITION)), (measured,concentration),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Assayed material remains analytical.'))
    sizing = g.input('fragment_analyzer', 'Fragment Analyzer NGS 1–6000 bp HS DNA kit', K.CONDITION)
    sized = g.product('fragment_qc_used', 'Assayed size-distribution material', K.QC)
    g.react('measure_fragments', 'Measure library size distribution',
            S.GENERIC, ((fragment_sample,R.TEMPLATE),(sizing,R.CONDITION)), (sized,),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(sized.id, Disposition.QC,
                             'The study does not state how sizing data enter the molarity calculation.'))
    x = retained
    op('normalize_library', 'Normalize the cleaned library to the desired molarity',
       kind=S.GENERIC, ports=((concentration,R.CONDITION),),
       state=x.state, product='Molar-normalized library stock before pooling',
       reason='The measurement precedes molar normalization. Target, dilution and mass-to-molar conversion are unassigned.')
    g.declare_reviewed_scope(('allocate_library_qc', 'qubit_dna_hs', 'measure_qubit',
                              'fragment_analyzer', 'measure_fragments', 'normalize_library'), qc_source)
    alloc('pool_allocation','Actualmolar-normalizedlibrarycontribution; amountunassigned')
    others=g.input('other_finished_libraries','Other normalized library contributions; count, identities and amounts unassigned',K.MOLECULAR)
    phix=g.input('phix','Actual10percentPhiXspike-inlibrary; wholemoleculesunassembled',K.LIBRARY)
    pool_view = deepcopy(x.state)
    pool_view.strand('other libraries', [role('Other normalized RELACS libraries')],
                     label='Independent indexed sample molecules')
    pool_view.strand('PhiX', [role('PhiX spike-in library')],
                     label='Separate sequencing control molecules')
    final=g.product('library_pool','ActualnormalizedRELACSlibrarypoolwith10percentPhiX',
                    K.MOLECULAR,state=pool_view)
    g.react('final_pool','Pool normalized contributions and PhiX',S.POOL,
            ((x,R.TEMPLATE),(others,R.TEMPLATE),(phix,R.TEMPLATE)),(final,),
            changes_molecule=False)
    x=final
    loading_source = 'Published RELACS, PMC6281648 Methods line 197, library quality control and sequencing'
    denaturing = g.input('denaturation_conditions',
                         'INFERRED — standard Illumina alkaline denaturation for HiSeq loading; '
                         'the study names no guide revision',
                         K.CONDITION, source=loading_source + '; Illumina HiSeq guides 15066495 Rev. A '
                         'and 15050107 v06 (standard vendor workflow, no exact revision required)')
    denatured_view = Scene()
    populations = []
    for name, material_id, label in (
        ('top', 'denatured_top', 'Representative RELACS strand from the top of the duplex'),
        ('bottom', 'denatured_bottom', 'Representative RELACS strand from the bottom of the duplex'),
        ('other libraries', 'denatured_other_libraries', 'Independent RELACS library populations'),
        ('PhiX', 'denatured_phix', 'Independent PhiX control population'),
    ):
        strand = x.state.strands[name]
        population_view = Scene()
        for view in (population_view, denatured_view):
            view.strand(name, strand.segs, mod5=strand.mod5, mod3=strand.mod3, label=label)
        populations.append(g.product(material_id, label, K.MOLECULAR, state=population_view))
    g.react('denature', 'Separate the duplex strands in the pooled libraries for loading',
            S.STRAND_SEPARATION, ((x, R.TEMPLATE), (denaturing, R.CONDITION)), populations,
            source=loading_source,
            reason='The study reports denaturation and delegates the working conditions to an unnamed Illumina guide.')
    x = g.product('denature_product', 'Denatured pool with both RELACS strand classes and controls',
                  K.MOLECULAR, state=denatured_view)
    g.react('denatured_inventory', 'Both strand classes remain co-present with the other libraries and PhiX',
            S.GENERIC, tuple((population, R.TEMPLATE) for population in populations), (x,),
            changes_molecule=False, source=loading_source)
    alloc('loading','ActualHiSeqloadingallocation; volumeunassigned')
    library = g.product('library', 'RELACS H3K27ac sequencing library', K.LIBRARY, state=x.state)
    archive_url = 'https://www.ebi.ac.uk/ena/browser/api/xml/SRR6761485'
    hiseq = g.input('matched_hiseq', 'Illumina HiSeq 2000, matched HepG2 H3K27ac archive',
                    K.CONDITION, source=archive_url)
    g.react('load', 'Submit the recovered library to the matched paired-end HiSeq run', S.GENERIC,
            ((x, R.TEMPLATE), (hiseq, R.CONDITION)), (library,),
            changes_molecule=False, source=archive_url)
    g.declare_reviewed_scope((hiseq.id,), archive_url)
    g.sequence(library, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        deposited_reads=(DepositedReadLayout(
            'SRR6761485', (('Read 1', 75), ('Read 2', 75)), archive_url,
        ),),
        read_uses={
            'Read 1': 'extract_then_include', 'Read 2': 'extract_then_include',
        },
        limitation='Supplementary Figure 1 identifies the nuclear barcodes and the separate index read. '
                   'The main Methods report 75-base paired ends on HiSeq 3000. The matched HepG2 H3K27ac '
                   'deposit GSM3019929/SRR6761485 lists HiSeq 2000 and two deposited '
                   '75-base application reads. The companion Protocol Exchange §7, step 58 recommends '
                   '50–75 bases per paired end and eight index cycles. The actual matched run '
                   'template and index cycle counts and native primer landings remain open. '
                   'During analysis, the demultiplexer excludes reads without a barcode '
                   'or with more than one mismatch between the mate barcodes. TrimGalore '
                   'trimming is a separate computational step.',
    ))
    g.declare_reviewed_scope(
        ('fixed_cells', 'nuclei_pellet_conditions', 'nuclei_pellet', 'cviki', 'digest_conditions',
         'digest', 'wash_bsa', 'nuclei_wash_conditions', 'nuclei_wash', 'digest_qc',
         'barcode_pellet_conditions', 'barcode_pellet', 'barcode_well'),
        'Published RELACS, PMC6281648 Methods lines 129, 137 and 155–165, fixed HepG2 input '
        'and CviKI-1 digestion, wash and allocation.')
    g.declare_reviewed_scope(
        ('digest_qc_buffer', 'digest_qc_rnase', 'digest_qc_protease', 'digest_qc_treatment',
         'digest_qc_column', 'digest_qc_workup'),
        'Published RELACS, PMC6281648 Methods line 177, separate digestion QC workup.')
    g.declare_reviewed_scope(
        ('hairpin_buffer', 'hairpin_anneal', 'hairpin_allocation', 'endprep_mix',
         'endprep_mix_components', 'endprep_buffer', 'endprep', 'ligation_master',
         'ligation_master_components', 'lig_enhancer', 'barcode_ligate'),
        'Published RELACS, PMC6281648 Methods lines 145 and 169 and Supplementary Table 2, '
        'hairpin preparation and in-nucleus end preparation and ligation.')
    g.declare_reviewed_scope(
        ('lig_stop', 'inhibit_ligase', 'other_barcoded_nuclei', 'pool_nuclei', 'first_spin',
         'rescue_spin', 'combine_pellets'),
        'Published RELACS, PMC6281648 Methods line 173, ligase stop, pooling and rescue spin.')
    g.declare_reviewed_scope(
        ('ic1_stock', 'chip_dilute', 'chip_aliquot', 'h3k27ac', 'antibody', 'protein_a_beads',
         'chip_capture', 'chip_wash_1_conditions', 'chip_wash_1', 'chip_wash_2_conditions',
         'chip_wash_2', 'chip_wash_3_conditions', 'chip_wash_3', 'chip_wash_4_conditions',
         'chip_wash_4', 'chip_elute'),
        'Published RELACS, PMC6281648 Methods lines 181–185, H3K27ac ChIP, four washes and '
        'manual eluate recovery; exact iDeal elution supplies remain open.')
    g.declare_reviewed_scope(
        ('pcr_input', 'pcr_master', 'pcr_master_components', 'user', 'primer_supplies',
         'primer_supplies_components', 'user_open', 'pcr'),
        'Published RELACS, PMC6281648 Methods line 189, USER opening and enrichment PCR. '
        'Exact native universal and indexed primer orders remain open.')
    g.declare_reviewed_scope(
        ('pool_allocation', 'other_finished_libraries', 'phix', 'final_pool', 'denature', 'denatured_inventory', 'denaturation_conditions',
         'loading', 'load', library.id),
        'Published RELACS, PMC6281648 Methods line 197, library pool, denaturation and loading; '
        'matched archive SRR6761485 identifies the selected instrument record.')
    g.add_source_item(SourceItem('source_literals','Main145prints100mMstock/15mManneal; Table2physical5P/dU/PSbondbeforeterminalT.','RetainliteralunitswithoutuMrepair/publicationerrorclaim.20baselinebarcodes+15UMIvariants; representativeBar1doesnotassignactualexperimentalsample.'))
    g.cover_source_item(SourceCoverage('source_literals', 'modelled', 'hairpin_stock'))
    g.add_source_item(SourceItem(
        'single_index_pcr_arms', 'Common indexed and universal PCR primer arms',
        PCR_ARMS_SOURCE + ' The paired example covers the common arms. The historical '
        'lot, i7 interval and occupied PCR sites remain unassigned.'))
    g.cover_source_item(SourceCoverage('single_index_pcr_arms', 'modelled', 'pcr'))
    g.add_source_item(SourceItem(
        'instrument_loading_original', 'Illumina guidelines delegated for denaturation and instrument loading',
        'Published RELACS Methods line 197 explicitly delegates pooled library denaturation '
        'and preparation for loading. Companion Protocol Exchange v1 §7 step 58 also refers '
        'to unnamed Illumina guidelines. The HiSeq 3000/4000 cluster guide 15066495 Rev. A '
        'and HiSeq 2000-compatible dilution guide 15050107 v06 describe distinct workflows. '
        'Matched GEO sample GSM3019929 names NEBNext Ultra II for the PCR finish '
        'and specifies HiSeq 2000, while the article reports HiSeq 3000. The '
        '2016–2018 institutional report confirms HiSeq 3000 availability but '
        'does not identify the workflow used for GSM3019929. Denaturation is '
        'part of the modelled production route.'))
    # User decision 2026-12-20: standard Illumina denaturation and loading needs no exact
    # manual revision. Both reviewed HiSeq guides use alkaline denaturation before loading.
    g.cover_source_item(SourceCoverage(
        'instrument_loading_original', 'modelled', 'denature'))
    g.annotate(SourceDiscrepancy(
        target='hairpin_anneal', title='Hairpin stock units differ between the article and the protocol',
        claims=(SourceClaim('Published Methods, hairpin barcode adapters (PMC6281648)',
                            'Oligos resuspended to a final 100 mM and diluted to 15 mM before annealing.'),
                SourceClaim('Protocol Exchange v1 Appendix I and section 7',
                            'Oligos resuspended to 100 µM and diluted to 15 µM; 15 µM adapter added to ligation.')),
        model_choice='The schematic shows no stock concentration on the molecules. The condition '
                     'record keeps the article value as printed.',
        evidence='The two authoritative sources print different units for the same stock and dilution.',
        uncertainty='The concentration actually used for the HepG2 libraries is not independently recorded.',
        slot=AnnotationSlot.BEFORE_WORKFLOW))
    g.annotate(SourceDiscrepancy(
        target='ampure_first', title='First post-PCR bead ratio differs between the article and the protocol',
        claims=(SourceClaim('Published Methods, RELACS ChIP-seq library preparation (PMC6281648)',
                            'PCR-amplified samples purified twice with AMPure XP at 0.9× and 1×.'),
                SourceClaim('Protocol Exchange v1 section 7, step 48',
                            '40 µl AMPure beads per sample, a 0.8× ratio.')),
        model_choice='The model follows the article (0.9× then 1×) for the selected experiment.',
        evidence='Both sources describe the same post-PCR cleanup.',
        uncertainty='The ratio used for the selected HepG2 library is not independently recorded.',
        slot=AnnotationSlot.BEFORE_WORKFLOW))
    g.annotate(SourceDiscrepancy(
        target='load', title='Sequencing instrument differs between the article and the archive',
        claims=(SourceClaim('Published Methods, Library quality control and sequencing (PMC6281648)',
                            'Paired-end 75-base reads on an Illumina HiSeq 3000.'),
                SourceClaim('GEO GSM3019929 / ENA SRR6761485 run record',
                            'Illumina HiSeq 2000 with two 75-base deposited reads.')),
        model_choice='The selected HepG2 H3K27ac readout follows the matched archive record.',
        evidence='The archive record is specific to the selected sample; the article statement covers all libraries.',
        uncertainty='Which instrument produced the deposited HepG2 reads cannot be settled from the two records.',
        slot=AnnotationSlot.SEQUENCING))
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();p=sources_root()/HERE.parent.name/'s42003-018-0219-z_supp_42003_2018_219_MOESM1_ESM.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1038/s42003-018-0219-z')):
        t=''.join(p.read_text().split())
        for n,raw in enumerate(SOURCE_ORDERS,1):c('WholemodifiedTable2order '+str(n),raw in t,True)
        c('SourcePSprotectsterminalT','phosphorothioatedbond'in t,True)
    main=p.parent/'s42003-018-0219-z_PMC6281648.xml.txt'
    if have(c,Source(main,'https://doi.org/10.1038/s42003-018-0219-z')):
        t=''.join(main.read_text().split());c('Source100mMstockliteral','final100mMconcentration'in t,True);c('Source15mMannealliteral','dilutedto15mM'in t,True)
    actual=''.join(s.top for st in hairpin_scene().strands.values()for s in st.segs)
    expected=SOURCE_ORDERS[0].removeprefix('/5Phos/').replace('/ideoxyU/','U').replace('*','')
    c('Wholebaselinepolymermatchesmodifiedorder',actual,expected)
    c('Nuclearbarcodemeanspopulation',hairpin_scene().strands['hairpin'].segs[0].feature.role,'sample_index')
    c('Only20baselinechoices',len(BARCODES),20)
    try:hairpin_scene('AAAAAAAA');bad=False
    except ValueError:bad=True
    c('Rejectunlistedbarcode',bad,True)
    c('Digestion QC treatment uses the analytical aliquot',
      g.steps['digest_qc_treatment'].inputs[0].material,'digest_qc_used')
    c('Digestion QC column receives the treated aliquot',
      g.steps['digest_qc_workup'].inputs[0].material,'digest_qc_treated')
    c('DigestionQCterminalisanalyticalDNA',g.terminals['digest_qc_dna'].disposition,Disposition.QC)
    c('Rescuespinsactualfirstsupernatant',g.steps['rescue_spin'].inputs[0].material,'super_first')
    c('Combinebothphysicalpellets',set(p.material for p in g.steps['combine_pellets'].inputs),{'pellet_first','pellet_rescue'})
    c('Finalsupernatantnotreturned',g.terminals['super_final'].disposition,Disposition.UNRESOLVED)
    c('ChIPuses200ulallocation',g.steps['antibody'].inputs[0].material,'chip_aliquot_used')
    c('PCRpreparationuses18of20',g.steps['user_open'].inputs[0].material,'pcr_input_used')
    c('2ulDNAstockremainderretained',g.terminals['pcr_input_rest'].disposition,Disposition.UNRESOLVED)
    c('PCRNTscarriedthroughUSERnotnewdose',g.producer_of('carried_pcr_master_nts').id,'user_open')
    c('PCRprimerscarriedthroughUSER',g.producer_of('carried_primer_supplies_universal').id,'user_open')
    c('PCRusesactualopenedDNA',g.steps['pcr'].inputs[0].material,'user_open_product')
    c('QubitQCnotproduction',g.terminals['qubit_qc_used'].disposition,Disposition.QC)
    c('Normalization uses retained library and the measured concentration',
      tuple((port.material, port.role) for port in g.steps['normalize_library'].inputs),
      (('library_qc_retained', R.TEMPLATE), ('measured_concentration', R.CONDITION)))
    c('PhiXisactualfinalpoolinput','phix'in{p.material for p in g.steps['final_pool'].inputs},True)
    c('Both denatured library strands and controls remain in the loading pool',
      (g.steps['denature'].kind, set(g.materials['denature_product'].state.strands),
       g.steps['loading'].inputs[0].material),
      (S.STRAND_SEPARATION, {'top', 'bottom', 'other libraries', 'PhiX'}, 'denature_product'))
    c('Only the conditional indexed input contact is assigned',
      tuple(contact.primer_id for contact in g.steps['pcr'].geometry.contacts),
      ('carried_primer_supplies_indexed',))
    c('Publishable',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
