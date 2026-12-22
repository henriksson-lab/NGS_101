"""Private source-qualified partial preparation; no complete molecular/absence claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, feature, revcomp
from illumina import P5, P7, TRUSEQ_SMALL_RNA_RA3, TRUSEQ_SMALL_RNA_RA5, TRUSEQ_SMALL_RNA_PCR_ARM
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,DepositedReadLayout,Terminal,Disposition,DetailView
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from seqprimers import custom
class B:
    def __init__(self,title,authority,label,kind=K.MOLECULAR):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',label,kind,primary=True)
    def stock(self,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cat(self,key,label):return self.stock(key,label,K.CATALYST,R.CATALYST)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind=S.MAGIC,inputs=(),product='Actual source preparation; whole occupied substrates/products/side products and conversion unassembled',**kw):
        state=kw.pop('state',None)
        product_kind=kw.pop('product_kind',K.MOLECULAR)
        y=self.g.product(key+'_product',product,product_kind,state=state)
        if kind==S.MAGIC:kw.setdefault('reason','Positive source operation; whole occupied molecules, end distributions, detailed molecular products and conversion unassembled, not a source-absence claim.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def aliquot(self,key,label,kept='Selected source aliquot',rest='Untransferred stock, amount/fate unassigned',qc=False,state=None):
        y=self.g.product(key+'_selected',kept,K.MOLECULAR,state=state);r=self.g.product(key+'_remainder',rest,K.MOLECULAR)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r))
        if qc:self.g.mark_terminal(Terminal(y.id,Disposition.QC,kept));self.x=r;return r
        self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,rest));self.x=y;return y
AUTHORITY = (
    'Published English article, pp. 1587–1588, Scheme 1 and main text; '
    'associated manuscript NIHMS676610/PMC4396828; Illumina kit-family references.'
)
def protected_rna(*, prepared_ends=False):
    scene = Scene()
    scene.strand("rna", [Segment("Protected RNA fragment", "[RNA body]", placeholder=True)],
                 label="Selected antibody-protected RNA class",
                 mod5="P" if prepared_ends else "", mod3="OH" if prepared_ends else "")
    return scene

KIT_GUIDE = (
    "Illumina TruSeq Small RNA Sample Preparation Guide, part 15004197 Rev. C "
    "(2011), pp. 3–4, 19–28, 29–34"
)
KIT_COMPONENTS = (
    "Illumina Adapter Sequences #1000000002694 v22, TruSeq Small RNA, "
    "https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm"
)


READ1 = custom(
    "Read 1", "INFERRED — candidate Read 1 contact on the RA5 copy", TRUSEQ_SMALL_RNA_RA5,
    KIT_COMPONENTS,
    "Kit-family RA5 sequence as DNA; the read starts at the first insert base. The loaded "
    "Genome Analyzer primer is not named in the study.")


def kit_adapter(end, polarity):
    name = f"{end}′ RNA adapter region"
    scene = Scene()
    order = (TRUSEQ_SMALL_RNA_RA5.replace("T", "U") if end == 5 else
             TRUSEQ_SMALL_RNA_RA3)
    scene.strand("adapter", [Segment(name, order, inferred=True)],
                 label=f"INFERRED — Illumina reference RA{end}")
    scene.ligation_end("adapter", name, kind="single-strand", polarity=polarity,
                       text=f"Kit-family {polarity[0]}′ ligating end")
    return scene


def three_prime_ligation(substrate, adapter):
    retained = next(iter(substrate.strands.values()))
    body, = retained.segs
    adapter3, = adapter.strands["adapter"].segs
    scene = Scene()
    scene.strand("RNA", (body, adapter3), mod5=retained.mod5)
    scene.junction("RNA", body.name, adapter3.name, "3′ adapter junction")
    scene.ligation_end("RNA", body.name, kind="single-strand", polarity="5-prime",
                       owner="substrate", text="Retained RNA 5′ monophosphate")
    return scene


def five_prime_ligation(substrate, adapter):
    retained = substrate.strands["RNA"]
    body, adapter3 = retained.segs
    adapter5, = adapter.strands["adapter"].segs
    scene = Scene()
    scene.strand("RNA", (adapter5, *retained.segs), mod3=retained.mod3)
    scene.junction("RNA", adapter5.name, body.name, "5′ adapter junction")
    scene.junction("RNA", body.name, adapter3.name, "Retained 3′ adapter junction")
    return scene


def build_library(b):
    """Expand the named kit at documented family scope on the recovered RNA."""
    g = b.g
    adapter3 = kit_adapter(3, "5-prime")
    adapter5 = kit_adapter(5, "3-prime")
    b.op(
        "ligate3", "TruSeq Small RNA family: ligate the adapter to the RNA 3′ end",
        S.LIGATION, (
            b.stock("adapter3", "Kit-family 3′ adapter, exact reagent unassigned",
                    K.ADAPTER, state=adapter3),
            b.cat("ligase3", "Kit-family 3′ adapter ligase"),
        ),
        geometry=AdapterLigationGeometry.known(
            "single-strand", b.x.state, adapter3,
            statement="Kit-family adapter 5′ end ligated to the recovered RNA 3′ hydroxyl. "
                      "The vendor reference bases are conditional. The study stock and activation are unassigned.",
        ),
        state=three_prime_ligation(b.x.state, adapter3), product="RNA bearing the kit-family 3′ adapter",
    )
    b.op(
        "ligate5", "TruSeq Small RNA family: ligate the adapter to the RNA 5′ end",
        S.LIGATION, (
            b.stock("adapter5", "Kit-family 5′ adapter, exact reagent unassigned",
                    K.ADAPTER, state=adapter5),
            b.cat("ligase5", "Kit-family 5′ adapter ligase"),
        ),
        geometry=AdapterLigationGeometry.known(
            "single-strand", b.x.state, adapter5,
            statement="Kit-family adapter 3′ end ligated to the RNA 5′ phosphate. "
                      "The vendor reference bases are conditional. Study stock and end modifications are unassigned.",
        ),
        state=five_prime_ligation(b.x.state, adapter5), product="RNA bearing both kit-family adapters",
    )
    original = next(iter(b.x.state.strands.values()))
    cdna = Scene()
    cdna.strand("retained adapted RNA", original.segs, mod3=original.mod3,
                label="RNA template retained through cDNA copying; occupancy unassigned")
    upstream, body, downstream = original.segs
    cdna.junction("retained adapted RNA", upstream.name, body.name, "Retained 5′ adapter junction")
    cdna.junction("retained adapted RNA", body.name, downstream.name, "Retained 3′ adapter junction")
    rtp = Construct([Segment("RTP", "G" + revcomp(downstream.top), inferred=True)])
    cdna.strand("cDNA", [
        *rtp.segments,
        Segment("Protected RNA-derived insert", "X" * 24, placeholder=True),
        Segment("Copied RA5", revcomp(upstream.top), inferred=True),
    ], label="INFERRED — cDNA from the Illumina reference adapters")
    b.op(
        "reverse_transcribe", "TruSeq Small RNA family: copy the adapter-ligated RNA",
        S.REVERSE_TRANSCRIPTION, (
            b.stock("rt_primer", "Kit-family RT primer binding the 3′ adapter region", K.OLIGO,
                    state=rtp, source=KIT_COMPONENTS, inferred=True),
            b.cat("rt_enzyme", "Kit-family reverse transcriptase"),
        ),
        state=cdna, product="Single-stranded first cDNA with adapter-derived PCR regions",
    )
    index_interval = Segment("Unassigned sample index", "NNNNNN", placeholder=True, inferred=True,
                             feature=feature("pa_m6a.study_index", "sample_index", "unknown"))
    common = Construct([Segment("RP1", P5 + TRUSEQ_SMALL_RNA_RA5[:21], inferred=True)])
    indexed = Construct([
        Segment("P7", P7, inferred=True),
        index_interval,
        Segment("Indexed primer adapter arm", TRUSEQ_SMALL_RNA_PCR_ARM, inferred=True),
    ])
    common_stock = b.stock("pcr_common", "Kit-family common PCR primer RP1", K.OLIGO,
                           state=common, source=KIT_COMPONENTS, inferred=True)
    indexed_stock = b.stock(
        "pcr_indexed", "Kit-family indexed PCR primer, selected member unassigned", K.OLIGO,
        state=indexed, source=KIT_COMPONENTS, inferred=True,
    )
    geometry = StrandPCRGeometry(
        cdna, (PCRStrandContact("cDNA", common_stock[0].id, common, 21),),
        "INFERRED — RP1 binds the RA5 copy on the conditional kit-family cDNA.",
    )
    first_copy, = geometry.bindings()
    indexed_copy = PrimerExtension(
        first_copy.product(), indexed, len(TRUSEQ_SMALL_RNA_RA3),
        "INFERRED — the indexed primer binds the copied RA3 interval after RP1 extends.",
    )
    library = indexed_copy.product(name="INFERRED — indexed TruSeq Small RNA reference")
    b.op(
        "library_pcr", "INFERRED — amplify and index the kit-family cDNA",
        S.PCR, (common_stock, indexed_stock, b.cat("pcr_polymerase", "Kit-family PCR enzyme mixture")),
        geometry=geometry,
        state=Scene.duplex(library.segments, label=library.name),
        product="Indexed small-RNA library, represented at kit-family scope",
    )
    g.annotate(DetailView("library_pcr", "INFERRED — RP1 contact on the kit-family reference",
                          first_copy.statement, state=first_copy.rows()))
    g.annotate(DetailView("library_pcr", "INFERRED — indexed primer contact on the copied kit-family reference",
                          indexed_copy.statement, state=indexed_copy.rows()))
    gel = g.input(
        "kit_page", "TruSeq Small RNA Rev. C 6% TBE PAGE and DNA ladder",
        K.SELECTION, source=KIT_GUIDE, inferred=True,
    )
    selected = g.product(
        "gel_selected", "Recovered adapter-bearing DNA in the kit-family size fraction",
        K.MOLECULAR, state=b.x.state, source=KIT_GUIDE, inferred=True,
    )
    excluded = g.product("gel_excluded", "Amplicon material outside the recovered gel fraction",
                         K.WASTE, source=KIT_GUIDE, inferred=True)
    g.react(
        "library_size_selection", "INFERRED — select and recover amplified DNA by PAGE",
        S.SELECTION, ((b.x, R.TEMPLATE), (gel, R.SELECTION)), (selected, excluded),
        source=KIT_GUIDE, changes_molecule=False,
        reason="Rev. C describes excision relative to the 145 bp and 160 bp DNA ladder "
               "bands. The actual PA-m6A-seq fraction and study kit revision remain open.",
    )
    g.discard(excluded, "Only the recovered gel fraction continues in this kit-family route.")
    b.x = selected
    endpoint = g.product("library", "PA-m6A-seq sequencing library", K.LIBRARY, state=selected.state)
    g.react("library_load", "Submit the prepared library for sequencing", S.GENERIC,
            ((b.x, R.TEMPLATE),), (endpoint,), changes_molecule=False)
    g.sequence(endpoint, SequencingPlan(
        library=library, primers=(READ1,), acquired_roles=("Read 1",),
        read_lengths={"Read 1": 50},
        deposited_reads=(DepositedReadLayout(
            "SRR1168293", (("Read 1", 50),),
            "https://www.ncbi.nlm.nih.gov/sra/SRR1168293",
        ),),
        limitation="For the human anti-m6A replicate GSM1326565, NCBI SRR1168293 reports "
                   "a single 50-base archived read on an Illumina Genome Analyzer. The "
                   "50-cycle read and its RA5 contact are inferred from that record and the kit "
                   "design. The published Experimental Section trims adapters "
                   "and the first and last bases before alignment to the human reference.",
    ))
    g.add_source_item(SourceItem(
        "kit_family", KIT_GUIDE,
        "The 2015 English issue, pp. 1587–1588, enters the named TruSeq Small RNA "
        "kit with purified RNA fragments prepared with 5′ phosphate and 3′ hydroxyl. "
        "The guide supports the conditional library continuation. Exact study revision, "
        "oligo orders, gel window and sequencing settings remain open.",
    ))
    g.cover_source_item(SourceCoverage(
        "kit_family", "modelled", "library_pcr",
        "Reviewed 2026-12-21: TruSeq Small RNA is standard Illumina chemistry. Under the "
        "2026-12-20 vendor rule the v22 component orders and the Rev. C gel window are drawn "
        "as inferred with the kit named; no exact study revision is needed.",
    ))


def protocol_graph():
    b=B('PA-m6A-seq associatedEnglishsource preparation',AUTHORITY,'ActualHeLacells; upstreamcultureconditionsoutsidegraph',K.BIOLOGICAL);g=b.g
    b.op('label_4su','Incorporate 4-thiouridine into HeLa RNA',inputs=(b.stock('four_su','4-thiouridine at 200 µM in the culture medium (SI p. S6)'),b.cond('label_conditions','Culture as in PAR-CLIP (Hafner et al. 2010, supplement): 4SU added about 14 h before harvest; inherited timing, inferred')),product='SourceRNAcellularpopulations including4SU/m6Apositionsunassigned; no4SU-to-Cchemicalconversion')
    b.op('extract_rna','SourceRNApreparationbeforeoligodTselection, detailedstocksunassembled',S.MAGIC,(b.stock('rna_extract_stock','ActualRNAextractionpreparationmolecularstock; internalworkup/fractionsunassembled'),))
    mrna=g.product('mrna_bound','SourceoligodT-capturedfull-length4SU-mRNApreparation, yield/lengthdistributionunassigned',K.MOLECULAR);flow=g.product('polya_flow','ActualnonretainedRNA/workupfraction',K.MOLECULAR)
    g.react('polya_capture','SourceoligodT-conjugatedmagneticbeadspurify4SU-mRNA',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),b.stock('oligodt_beads','ActualsourceoligodTmagneticbeads; wholecapturearm/formulationunassembled',K.SELECTION,R.SELECTION)),(mrna,flow));g.mark_terminal(Terminal(flow.id,Disposition.UNRESOLVED,'NonretainedRNAfractionnotimplicitlysequenced.'));b.x=mrna
    recovered = Scene()
    mrna_parts = [Segment('unknown mRNA body', '[mRNA]', placeholder=True),
                  Segment('Local poly(A) interval', 'AAAAAA',
                          note='Regional view; complete tail length unassigned')]
    recovered.strand('mRNA', mrna_parts)
    b.op('mrna_recover', 'Recover purified polyadenylated mRNA before immunoprecipitation',
         S.EXTRACTION,
         inputs=(b.cond('mrna_recovery_stock', 'Magnetic-bead recovery, exact elution conditions unresolved'),),
         product='Recovered full-length mRNA preparation', state=recovered,
         source='Published PMC4396828 JATS, oligo-dT selection before immunoprecipitation')
    capture_source = 'Published PA-m6A-seq Supporting Materials and Methods p. S6'
    held_rna = Scene()
    held_rna.strand('mRNA', mrna_parts, label='Full-length mRNA in the soluble antibody mixture')
    antibody = b.stock('anti_m6a', 'Source anti-m6A antibody')
    ip_buffer = b.cond('ip_conditions', 'Source immunoprecipitation buffer')
    b.op('antibody_bind', 'Bind anti-m6A antibody to full-length RNA in solution',
         S.BINDING, (antibody, ip_buffer), state=held_rna, source=capture_source)
    b.op('uv', 'Crosslink the antibody–RNA mixture by UV', S.CROSS_LINKING,
         (b.cond('uv_365', 'Source UV irradiation'),),
         product='Crosslinked and unreacted RNA classes in solution', source=capture_source)
    b.op('rnase_t1', 'Trim RNA in the crosslinked mixture',
         S.DIGESTION, (b.cat('t1', 'RNase T1, first treatment'),), state=protected_rna(),
         product='Crosslinked RNA fragments and other products in solution', source=capture_source)
    beads = b.stock('protein_a_beads', 'Source preblocked protein A beads', K.SELECTION, R.SELECTION)
    bound = g.product('m6a_ip_bound', 'Bead-retained antibody–RNA fragments',
                      K.MOLECULAR, state=b.x.state)
    unbound = g.product('m6a_ip_unbound', 'Material outside the retained bead fraction', K.MOLECULAR)
    g.react('m6a_ip', 'Capture the antibody complexes after the first RNA digestion',
            S.AFFINITY_CAPTURE, ((b.x, R.TEMPLATE), beads), (bound, unbound), source=capture_source)
    g.mark_terminal(Terminal(unbound.id, Disposition.UNRESOLVED, 'The unbound fraction leaves the production path.'))
    b.x = bound

    def wash(key, label):
        kept = g.product(key + '_kept', 'Retained bead-associated RNA', K.MOLECULAR, state=b.x.state)
        removed = g.product(key + '_removed', 'Separated wash material', K.WASTE)
        g.react(key, label, S.CLEANUP, ((b.x, R.TEMPLATE), b.cond(key + '_buffer', label)),
                (kept, removed), source=capture_source)
        g.discard(removed, 'Separated wash material.')
        b.x = kept

    wash('ip_bead_wash', 'Wash the captured antibody complexes')
    b.op('rnase_t1_second', 'Trim the retained RNA again on the beads', S.DIGESTION,
         (b.cat('t1_second', 'RNase T1, second treatment'),), state=protected_rna(),
         product='Protected RNA fragments and on-bead digestion companions', source=capture_source)
    wash('high_salt_wash', 'Wash the beads after the second digestion')
    b.op('dephosphorylate', 'Treat the retained RNA ends with Antarctic phosphatase',
         S.DEPHOSPHORYLATION, (b.cat('phosphatase', 'Source Antarctic phosphatase'),),
         state=protected_rna(), source=capture_source)
    wash('phosphatase_wash', 'Wash the beads and exchange into kinase buffer')
    b.op('end_process', 'Treat the RNA with T4 PNK before adding ATP',
         S.END_REPAIR, (b.cat('pnk', 'Source T4 polynucleotide kinase'),
                        b.stock('atp', 'Source ATP', K.MOLECULAR, R.NUCLEOTIDES)),
         state=protected_rna(prepared_ends=True),
         product='Selected RNA with ligatable 5′ phosphate and 3′ hydroxyl', source=capture_source)
    b.op('pk_digest', 'Digest RNA-associated proteins with proteinase K',
         S.DEPROTEINIZATION, (b.cat('pk', 'Source proteinase K'),),
         product='RNA and protein digestion products before extraction',
         state=b.x.state, source=capture_source)
    kept = g.product('released_rna', 'RNA recovered with TRIzol; residual peptide and end '
                     'distributions unassigned', K.MOLECULAR, state=b.x.state)
    residue = g.product('workup_other', 'Nonretained TRIzol extraction fractions', K.MOLECULAR)
    g.react('pk_rna_workup', 'Extract the protected RNA with TRIzol',
            S.CLEANUP, ((b.x, R.TEMPLATE), b.stock('trizol', 'Source TRIzol extraction',
                                                   K.SELECTION, R.SELECTION)),
            (kept, residue), source=capture_source)
    g.mark_terminal(Terminal(residue.id, Disposition.UNRESOLVED, 'Other workup fractions'))
    b.x = kept
    build_library(b)
    g.declare_reviewed_scope(
        ('source', 'four_su', 'label_conditions', 'label_4su', 'rna_extract_stock', 'extract_rna',
         'oligodt_beads', 'polya_capture', 'mrna_recovery_stock', 'mrna_recover',
         'anti_m6a', 'ip_conditions', 'antibody_bind', 'uv_365', 'uv', 't1', 'rnase_t1',
         'protein_a_beads', 'm6a_ip', 'ip_bead_wash', 'ip_bead_wash_buffer',
         't1_second', 'rnase_t1_second', 'high_salt_wash', 'high_salt_wash_buffer',
         'dephosphorylate', 'phosphatase', 'phosphatase_wash', 'phosphatase_wash_buffer',
         'pnk', 'atp', 'end_process', 'pk', 'pk_digest', 'trizol', 'pk_rna_workup'),
        'Published PA-m6A-seq pp. 1587–1588, Scheme 1 and human HeLa method, and '
        + capture_source + '. The detailed procedure places physical bead capture after UV and the first RNase treatment.',
    )
    g.declare_reviewed_scope(('library', 'library_load'),
                             'Published experimental section, sequencing; matched SRR1168293 record')
    g.declare_reviewed_scope(
        ('adapter3', 'ligase3', 'ligate3', 'adapter5', 'ligase5', 'ligate5',
         'rt_primer', 'rt_enzyme', 'reverse_transcribe', 'pcr_common', 'pcr_indexed',
         'pcr_polymerase', 'library_pcr', 'kit_page', 'library_size_selection'),
        KIT_GUIDE + '. Conditional kit-family process and product reference.',
    )
    g.add_source_item(SourceItem(
        'source_limits', 'Study-specific TruSeq Small RNA library details',
        'The published main verifies the named kit and both HeLa biological replicates. '
        'Supporting Materials and Methods p. S8 assigns the printed short primers to the '
        'separate 21-mer Sanger model. Study index, gel selection and exact occupied sequencing contacts remain open.',
    ))
    g.cover_source_item(SourceCoverage(
        'source_limits', 'modelled', 'library',
        'Reviewed 2026-12-21: the per-sample RPI index stays a labelled sample-index '
        'placeholder; the gel window follows the kit guide (inferred); Read 1 is a candidate '
        'contact on the RA5 copy matching SRR1168293 single 50-base reads.',
    ))
    return g

PAGE_FILE = 'pa-m6a-seq.html'


def render_page():
    from chemdraw import MolecularState, Workflow, panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import deposited_read_layouts
    from seqprimers import diagram, read_spec, read_spec_table

    graph = protocol_graph()
    title = 'PA-m6A-seq library preparation'
    plan = graph.sequencing['library']
    library_view = graph.materials['library'].state
    recovered = graph.materials['mrna_recover_product'].state
    workflow = Workflow(MolecularState('Recovered full-length poly(A) RNA', tuple(recovered.rows())),
                        track_graph=False)
    for material, step_title in (
        ('antibody_bind_product', 'Bind anti-m6A antibody to full-length mRNA'),
        ('rnase_t1_product', 'Crosslink the RNA–antibody mixture and trim the RNA'),
        ('rnase_t1_second_product', 'Capture the crosslinked complexes and trim the retained RNA again'),
        ('released_rna', 'Prepare the protected RNA ends and extract the fragments'),
        ('ligate3_product', 'INFERRED — attach RA3 at the RNA 3′ end'),
        ('ligate5_product', 'INFERRED — attach RA5 at the RNA 5′ end'),
        ('reverse_transcribe_product', 'INFERRED — copy the adapted RNA'),
    ):
        workflow.react(step_title, graph.materials[material].state.rows())
    workflow.react('INFERRED — amplify and recover the indexed library', library_view.rows())
    graph.require_publishable()
    return "\n".join((
        head(title),
        '<main class="wrap" data-protocol-complete="true"><h1>' + title + '</h1>',
        '<p><a href="01_pa-m6a-seq.html">Research notes</a></p>',
        info('The named TruSeq Small RNA kit supplies the adapter and primer positions, drawn as '
             'inferred from Illumina documents. The study index sequence remains a placeholder. '
             '<a href="#sequencing-readout">Sequencing readout</a>'),
        '<h2>From poly(A) RNA to the indexed library</h2>',
        workflow_panel(workflow),
        '<details><summary>Full affinity capture, UV treatment and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Independent normal rabbit IgG control</summary>',
        info('Figure 1a uses a parallel rabbit IgG precipitation and the same UV step to '
             'check the antibody-associated signal. The reported sequencing route uses anti-m6A.'),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        diagram(Construct(library_view.strands['top'].segs), (READ1,),
                caption='INFERRED — TruSeq Small RNA library and candidate Read 1 contact'),
        read_spec_table((read_spec('Read 1', 50, 'Antibody-protected RNA fragment; a T-to-C '
                                   'transition can locate a nearby crosslinked 4-thiouridine',
                                   'include'),),
                        plan.limitation),
        '<details><summary>Matched HeLa replicate archive</summary>',
        deposited_read_layouts(plan), '</details>',
        '</section>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Antibody binding in solution precedes UV',
      g.steps['uv'].inputs[0].material, 'antibody_bind_product')
    c('Physical bead capture follows the first RNase treatment',
      g.steps['m6a_ip'].inputs[0].material, 'rnase_t1_product')
    c('Second RNA trimming follows the captured bead wash',
      g.steps['rnase_t1_second'].inputs[0].material, 'ip_bead_wash_kept')
    c('T1trimfollowsactualUVmixture',g.steps['rnase_t1'].inputs[0].material,'uv_product')
    c('EndprocessingbeforePKworkup',g.steps['pk_digest'].inputs[0].material,'end_process_product')
    c('Kit uses the recovered RNA', g.steps['ligate3'].inputs[0].material, 'released_rna')
    c('PCR geometry uses the actual first-strand precursor scene',
      g.steps['library_pcr'].geometry.template is g.materials['reverse_transcribe_product'].state, True)
    c('Library retains the conditional copied duplex through gel recovery',
      g.materials['library'].state is g.materials['library_pcr_product'].state, True)
    c('Kinase processing receives the phosphatase-treated and washed bead material',
      g.steps['end_process'].inputs[0].material, 'phosphatase_wash_kept')
    c('The separate IgG control remains visible outside the production workflow',
      'Independent normal rabbit IgG control' in render_page(), True)
    c('UnboundIPfractionnotreturned',g.terminals['m6a_ip_unbound'].disposition,Disposition.UNRESOLVED)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'anie.201410647_PMC4396828.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1002/anie.201410647')):
        t=''.join(p.read_text().split());c('SourceUVafterIP','AftertheIPstep,thesampleisirradiatedby365nmUV'in t,True);c('Sourcefull-lengthratherthanfragmented','full-lengthratherthanfragmentedmRNA'in t,True);c('SourceT1notgenericpreIPfragmentation','around30ntusingRNaseT1'in t,True)
    components = p.parent / 'illumina_TruSeq-SmallRNA.htm.txt'
    if have(c, Source(components, KIT_COMPONENTS)):
        text = ''.join(components.read_text().split()).replace('[6bases]', 'NNNNNN')
        orders = [
            g.materials[key].state.strands['adapter'].segs[0].top
            for key in ('adapter5', 'adapter3')
        ] + [g.materials[key].state.top() for key in ('rt_primer', 'pcr_common', 'pcr_indexed')]
        c('Five conditional adapter and primer orders match the vendor component sheet',
          [order in text for order in orders], [True] * 5)
    c('Publishable graph',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
