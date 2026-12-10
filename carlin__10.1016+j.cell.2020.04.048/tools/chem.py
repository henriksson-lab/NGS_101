"""CARLIN accepted-manuscript recovery variants;gated final primer original not substituted."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene,Segment,feature
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SequencingPlan
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry
from illumina import P5, P7, TRUSEQ_READ1
from page import head
from seqprimers import read_spec, read_spec_table
PAGE_FILE='chem.html'
TITLE='CARLIN — genomic,bulk RNA and single-cell array recovery'
SOURCE='Conditional accepted author manuscript PMC7529102 Methods design/assembly193–203,bulk232–236,singlecell238–244;publishedarticleHTTP403,S1primeroriginalgated;no supersededpreprintSI primers imported'
LIMIT='Private accepted-manuscript source model. The cited Chromium guides establish the v2 and v3 Gene Expression preparation references. The CARLIN-specific primer and modified-strand geometry remain open while the final article and Table S1 are inaccessible.'
LINEAGE=feature('carlin.array','lineage_barcode','unknown',note='Inherited edited array shared by descendants;not unique current-cell or molecule identity.')
CELL=feature('carlin.cell','cell_barcode','unknown')
SCUMI=feature('carlin.sc_umi','umi','unknown')
BULKUMI=feature('carlin.bulk_umi','umi','random')

@dataclass(frozen=True)
class RecorderContext:
    target_sites:int=10
    preserved_gestalt_guide_designs:int=6
    newly_designed_guides:int=4
    def rows(self):
        sc=Scene();sc.strand('array',[Segment('CARLIN edited recorder','[source/sample-dependent array allele]',placeholder=True,feature=LINEAGE)])
        sc.note('array','Source array has10sense-oriented20bp target sites with3bpPAM/4bp linkers;fullsequence/editedlength unassembled. GFP3primeUTR recorder creation/induction is upstream of this assay.');return sc.rows()

@dataclass(frozen=True)
class BiotinPrimer:
    source_name:str='10X-CARLIN_1-bio'
    modification:str='biotin'
    position:int|None=None
    def rows(self):
        sc=Scene();sc.strand('primer',[Segment(self.source_name,'[full primer and attachment position unassembled]',placeholder=True)])
        sc.note('primer','Source biotin-bearing primer;exact attachment position/strand geometry awaits actual S1Table. Biotin is not automatically copied into all new strands.');return sc.rows()

@dataclass(frozen=True)
class BiotinProduct:
    beads:bool=False
    biotin_origin:str='source biotin-primer-derived strand;full duplex and product population unassembled'
    def rows(self):
        sc=Scene();sc.strand('mixture',[Segment('source target preparation','[heterogeneous CARLIN DNA and reaction species]',placeholder=True)],label='bead-associated preparation' if self.beads else 'source biotin-PCR preparation')
        sc.note('mixture','Biotin origin: '+self.biotin_origin+';no claim of biotin on every complementary copy or perfect capture.');return sc.rows()

def feature_inventory(single_cell=False,umi_only=False,index_width=None):
    sc=Scene()
    if not umi_only and not index_width:sc.strand('lineage',[Segment('inherited recorder','[edited allele]',placeholder=True,feature=LINEAGE)],label='Component class only;not a joined full molecule')
    if single_cell:
        sc.strand('cell',[Segment('Chromium cellID','[width/placement unassembled]',placeholder=True,feature=CELL)])
        sc.strand('umi',[Segment('Chromium UMI','[width/placement unassembled]',placeholder=True,feature=SCUMI)])
    elif umi_only:sc.strand('umi',[Segment('source bulk recovery UMI','N'*10,placeholder=True,feature=BULKUMI)],label='Known component only;full primer and placement unassembled')
    if index_width:
        sc.strand('index',[Segment('source library index','N'*index_width,'idx',placeholder=True,feature=feature('carlin.library_index','sample_index','unknown'))],label='Run index width known,actual primer/member unassembled')
    return sc

def v3_transcriptome_ends():
    """Representative fragmented cDNA with reciprocal 3′ dA overhangs."""
    insert = Segment("cDNA insert", "N" * 25, placeholder=True,
                     note="Schematic width; cDNA length and identifier interval are not drawn")
    tail = Segment("3′ dA", "A", inferred=True)
    sc = Scene()
    sc.strand("cDNA strand", [insert, tail])
    sc.anneal("reciprocal cDNA strand", [insert, tail], to="cDNA strand",
              pair=(insert.name, insert.name))
    return sc


def nested_amplicon_view():
    """Representative duplex from the soluble nested-PCR product class."""
    insert = Segment('nested CARLIN amplicon', 'N' * 25, placeholder=True,
                     note='Schematic width; amplicon length unresolved')
    view = Scene()
    view.strand('amplicon', [insert], label='INFERRED — representative nested PCR duplex')
    view.anneal('opposite strand', [insert], to='amplicon', pair=(insert.name, insert.name))
    view.note('amplicon', 'Ends and modification placements remain unresolved. '
                         'The preparation can contain other molecular species.')
    return view


def variant_graph(variant):
    if variant not in ('single_cell_v2','single_cell_v3','bulk_dna','bulk_rna_in_vitro','bulk_rna_in_vivo'):raise ValueError('Choose a source-defined CARLIN recovery variant')
    g=ProtocolGraph(TITLE+' / '+variant,authority=SOURCE)
    def inp(key,label,kind=K.CATALYST,state=None):return g.input(key,label,kind,state=state)
    def op(key,x,label,kind,reagents=(),geometry=None,state=None):
        y=g.product(key+'_product',label+' preparation;residual species retained until physical workup',K.MOLECULAR,state=state);kw={} if geometry is None else {'geometry':geometry}
        g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(reagents),(y,),**kw);return y
    def clean(key,x,label,state=None):
        sel=inp(key+'_selection',label,K.SELECTION);y=g.product(key+'_kept','Source physically retained DNA preparation',K.MOLECULAR,state=state);w=g.product(key+'_waste','Removed source workup fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(sel,R.SELECTION)),(y,w));g.discard(w,'Source physical separation;purity/yield/carryover not quantified');return y
    def pcr(key,x,forward,reverse,label,polymerase,state=None):
        f=inp(key+'_forward',forward,K.OLIGO);r=inp(key+'_reverse',reverse,K.OLIGO)
        enzyme=inp(key+'_enzyme',polymerase)
        return op(key,x,label,S.PCR,((f,R.STRUCTURAL),(r,R.STRUCTURAL),(enzyme,R.CATALYST)),PCRGeometry.unavailable(x.state or Scene(),reason='Actual sourceS1primer original is gated;no whole polymer/primer geometry filled from preprint or another assay.'),state)
    def take(key,x,label,remainder):
        chosen=g.product(key+'_chosen',label,K.MOLECULAR,state=x.state);unused=g.product(key+'_unused',remainder,K.MOLECULAR,state=x.state)
        g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(chosen,unused));g.mark_terminal(Terminal(unused.id,Disposition.UNRESOLVED,'Untransferred source fraction not presumed disposed.'));return chosen
    if variant.startswith('single_cell'):
        cdna=g.input('cdna','Source Chromium3prime'+('v2' if variant.endswith('v2') else 'v3')+' amplified whole cDNA at source Step 2.3',K.MOLECULAR,primary=True,state=feature_inventory(True))
        target=g.product('target_aliquot','3–5ng amplified whole-cDNA mixture for CARLIN capture',K.MOLECULAR,state=cdna.state)
        gene=g.product('gene_aliquot','Distinct source amplifiedcDNA aliquot for whole-transcriptome library',K.MOLECULAR)
        unused=g.product('unused_cdna','Unallocated source cDNA preparation',K.MOLECULAR)
        g.react('library_allocation','Allocate independent aliquots;not physical CARLIN purification',S.SPLIT,((cdna,R.TEMPLATE),),(target,gene,unused));g.mark_terminal(Terminal(unused.id,Disposition.UNRESOLVED,'Amounts outside source3–5ng target allocation not assigned disposal.'))
        v3 = variant == 'single_cell_v3'
        if v3:
            end_prep = inp('gene_end_prep_enzyme',
                           'CG000183 Rev A v3 fragmentation/end repair/A-tailing mix')
            gene = op('gene_end_prep', gene, 'INFERRED — fragment, repair and A-tail cDNA',
                      S.FRAGMENTATION, ((end_prep, R.CATALYST),), state=v3_transcriptome_ends())
            gene = clean('gene_fragment_size_selection', gene,
                         'INFERRED — v3 post-fragmentation double-sided SPRIselect',
                         v3_transcriptome_ends())
        if v3:
            adapter = inp('gene_adapter', 'CG000183 Rev A v3 gene-expression adapter reference', K.ADAPTER)
            ligase = inp('gene_ligation_mix', 'CG000183 Rev A v3 ligation mix reference')
            reference_source = 'Study-cited 10x CG000183 Rev A, steps 3.3–3.6 and oligonucleotide appendix'
            adapted_state = Scene()
            adapted_state.strand('adapter-ligated fragment', [
                Segment('adapter-bearing transcript fragment',
                        '[unassigned adapter and cDNA intervals]', placeholder=True),
            ], label='INFERRED — pre-index adapter-ligated cDNA class')
            ligated = g.product('gene_ligated', 'Adapter-ligated transcriptome reference', K.MOLECULAR,
                                state=adapted_state, inferred=True, source=reference_source)
            g.react('gene_ligate', 'INFERRED — ligate transcript library adapters',
                    S.LIGATION, ((gene, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
                    (ligated,), source=reference_source,
                    geometry=AdapterLigationGeometry.unavailable(
                        'The reference guide specifies adapter ligation. Study-specific adapter order '
                        'and exact sealed junctions remain open.', gene.state))
            adapted = clean('gene_ligation_cleanup', ligated, 'INFERRED — post-ligation SPRIselect cleanup',
                            adapted_state)
            forward = g.input('gene_index_forward', 'Rev A PN-2000095 primer reference', K.OLIGO,
                              state=Segment('P5 and partial Read 1', P5[:25] + TRUSEQ_READ1[:24], inferred=True),
                              inferred=True)
            reverse = g.input('gene_index_reverse', 'Rev A PN-220103 indexed primer reference', K.OLIGO,
                              state=[Segment('P7', P7),
                                     Segment('Sample index', 'N' * 8, placeholder=True,
                                             feature=feature('carlin.v3_gex_index', 'sample_index', 'unknown')),
                                     Segment('Partial Read 2', 'GTGACTGGAGTTCAGACGTGT')],
                              inferred=True)
            mix = inp('gene_index_mix', 'Rev A sample-index amplification mix reference')
            indexed_state = Scene()
            indexed_state.strand('Gene Expression reference', [
                forward.state,
                Segment('Remaining Read 1 arm', TRUSEQ_READ1[24:], inferred=True),
                Segment('v3 cell barcode', 'N' * 16, placeholder=True, feature=CELL),
                Segment('v3 UMI', 'N' * 12, placeholder=True, feature=SCUMI),
                Segment('Guide poly(dT) tract', 'T' * 30, inferred=True),
                Segment('Endogenous transcript cDNA', '[transcript interval]', placeholder=True),
                Segment('Indexed opposite end', '[study i7 member unassigned]', placeholder=True,
                        inferred=True, feature=feature('carlin.v3_gex_index', 'sample_index', 'unknown')),
            ], label='INFERRED — study-cited v3 library class, one strand shown')
            indexed_state.note('Gene Expression reference',
                               'The guide prints the primer family and library layout. The selected index is open.')
            indexed = op('gene_index_pcr', adapted, 'INFERRED — amplify and index the transcript library',
                         S.PCR, ((forward, R.STRUCTURAL), (reverse, R.STRUCTURAL), (mix, R.CATALYST)),
                         PCRGeometry.unavailable(adapted.state, reason='Rev A primer references are known. '
                                                 'The study-specific precursor and i7 member remain open.'),
                         state=indexed_state)
            first_cut = clean('gene_first_indexed_cut', indexed,
                              'INFERRED — keep the first SPRIselect supernatant', indexed.state)
            selected = clean('gene_final_cleanup', first_cut,
                             'INFERRED — recover the second SPRIselect bead fraction', first_cut.state)
            gene_product = g.product('gene_library', 'Whole-transcriptome library',
                                     K.LIBRARY, state=selected.state, source=reference_source)
            g.react('gene_library_ready', 'Retain the transcriptome sequencing fraction', S.GENERIC,
                    ((selected, R.TEMPLATE),), (gene_product,), changes_molecule=False)
        else:
            gene_product = g.product('gene_library', 'Whole-transcriptome library; complete ends unresolved',
                                     K.LIBRARY)
            kit = inp('gene_kit', 'CG00052 Rev F Chromium transcriptome library reagents', K.CONDITION)
            g.react('transcriptome_kit', 'Historical transcriptome library continuation', S.MAGIC,
                    ((gene, R.TEMPLATE), (kit, R.CONDITION)), (gene_product,),
                    reason='The study-linked CG00052 Rev F guide establishes the preparation order. '
                           'Native v2 molecular boundaries are still unassembled.')
        read_scope = ('CG000183 Rev A v3: Read 1 is 16-nt cell barcode then 12-nt UMI; i7 is the '
                      'sample index and Read 2 is cDNA.' if v3 else
                      'CG00052 Rev F v2 defines a 16-nt cell barcode and 10-nt UMI. '
                      'The study reports a 28-cycle Read 1; acquisition of two extra cycles '
                      'does not establish an extended UMI.')
        g.sequence(gene_product, SequencingPlan(acquired_roles=('Read 1', 'Index 1', 'Read 2'),
                   read_lengths={'Read 1': 28, 'Index 1': 8, 'Read 2': 91},
                   limitation='Manuscript NextSeq 500 transcriptome run. ' + read_scope))
        bio=inp('biotin_forward','Source10X-CARLIN_1-bio;exactmodifiedoligo not located',K.OLIGO,BiotinPrimer())
        p5=inp('p5_pr1','SourceP5-PR1;full sequence unassembled',K.OLIGO)
        enzyme=inp('sc_polymerase','Polymerase supplied with10Xv3kit used forALL source10XPCRs,includingv2capture inputs')
        x=op('target_pcr1',target,'15cycle initial biotin-targeted CARLINPCR',S.PCR,((bio,R.STRUCTURAL),(p5,R.STRUCTURAL),(enzyme,R.CATALYST)),PCRGeometry.unavailable(target.state,reason='GatedsourceTable1 prevents full primer/binding/end reconstruction;source biotin modification class known.'),BiotinProduct())
        x=clean('target_spri',x,'0.8×SPRIselect cleanup',BiotinProduct())
        beads=inp('dynabeads','SourceDynabeads kilobaseBINDER3h roomtemperature roller',K.SELECTION)
        bound=g.product('bound','Source biotin-DNA/Dynabead retained fraction',K.MOLECULAR,state=BiotinProduct(True));w=g.product('unbound','Source supernatant/wash fractions',K.WASTE)
        g.react('biotin_capture','Capture biotinPCR products;magnetremove supernatant/wash',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(bound,w));g.discard(w,'Actual source magnetic separation/washes;capture purity not assumed')
        half=take('half_beads',bound,'Half sourceCARLIN-tagged Dynabeads for nestedPCR','Remaining bound beads not transferred')
        nested=inp('nested_forward','Source10X-CARLIN_2;sequence/modifications unassembled',K.OLIGO)
        x=op('target_pcr2',half,'15cycle nestedPCR from bound template',S.PCR,((nested,R.STRUCTURAL),(p5,R.STRUCTURAL),(enzyme,R.CATALYST)),PCRGeometry.unavailable(half.state,reason='Exactsource nestedprimer/duplex geometry unassembled.No copied biotin on every new strand asserted.'),BiotinProduct(True))
        soluble_duplex = nested_amplicon_view()
        x=clean('remove_beads',x,'Magnetic Dynabead removal;retain library-containing supernatant',
                state=soluble_duplex)
        x=clean('nested_spri',x,'0.8×SPRIselect purification',state=x.state)
        x=take('index_aliquot',x,'One tenth nestedPCR product for indexing','Untransferred nestedPCR products')
        si=inp('si_primer','SourceSIprimer;sequence unassembled',K.OLIGO)
        i7=inp('chromium_i7','Source Chromiumi7 sampleprimer;member/full sequence unassembled',K.OLIGO,state=feature_inventory(umi_only=False,index_width=8))
        x=op('index_pcr',x,'8cycle source indexingPCR',S.PCR,((si,R.STRUCTURAL),(i7,R.STRUCTURAL),(enzyme,R.CATALYST)),PCRGeometry.unavailable(x.state,reason='The nested amplicon duplex is shown schematically. Its ends, occupied primer sites and complete indexed product remain unresolved.'))
        g.sequence(x,SequencingPlan(acquired_roles=('Read 1','Index 1','Read 2'),read_lengths={'Read 1':28,'Index 1':8,'Read 2':350},limitation='Source MiSeq500cyclev2kit with10%PhiX;named acquisition preserved.Fullcell/UMI/array read spans and priming positions unassembled.'))
    elif variant=='bulk_dna':
        dna=g.input('dna','Source genomicDNA of pooled cells,up to250ng',K.MOLECULAR,primary=True,state=RecorderContext())
        primer=inp('umi_primer','SourceNGS_UIM_D_F (source spelling),10ntUMI withCARLIN_fwd2/adaptor;full oligo unassembled',K.OLIGO,state=feature_inventory(umi_only=True))
        enzyme=inp('umi_extension_reagents','Source extension polymerase/conditions unassembled;not copied from bulkRNA')
        x=op('umi_extension',dna,'Singleextension UMI tagging;five anneal/extend ramps WITHOUT repeated denaturation',S.EXTENSION,((primer,R.STRUCTURAL),(enzyme,R.CATALYST)))
        x=clean('extension_ampure',x,'AMPureXP purification;source ratio unassigned')
        x=pcr('bulk_pcr',x,'NGS2_F','NGS1_R','35cycle genomic targetPCR','Source gDNAPCR enzyme identity not assigned in inspectedparagraph')
        x=pcr('bulk_index',x,'P5','NGS2R_I#','10cycle genomic indexingPCR','Source bulkindexPCR reagent identity unassembled')
        g.sequence(x,SequencingPlan(acquired_roles=('Read 1','Index 1','Read 2'),read_lengths={'Read 1':250,'Index 1':6,'Read 2':250},limitation='Bulksection sourceMiSeq250/6/250;exact gDNAfinalworkup/primer/indexmember geometry unassembled.SourceRNA-only cleanup ratios are not silently assigned here.'))
    else:
        rna=g.input('rna','Source pooled-cell totalRNA,up to1ug;upstream isolation outsidegraph',K.MOLECULAR,primary=True,state=RecorderContext())
        primer=inp('bulk_rt_primer','RT_Bulk_CARLIN gene-specific source10ntUMI primer;fulloligo unassembled',K.OLIGO,state=feature_inventory(umi_only=True))
        ssiii=inp('ssiii','SourceSuperScriptIII')
        x=op('bulk_rt',rna,'Gene-specific UMI reverse transcription',S.REVERSE_TRANSCRIPTION,((primer,R.STRUCTURAL),(ssiii,R.CATALYST)))
        if variant.endswith('in_vitro'):
            x=clean('rt_cleanup',x,'Sourceinvitro1×AMPure cDNA purification')
            x=pcr('rna_pcr',x,'NGS2_F','NGS1_Bulk_R','35cycle invitroRNA targetPCR','SourcePlatinumTaq')
            x=clean('rna_pcr_cleanup',x,'0.8×AMPure cleanup')
            x=pcr('rna_index',x,'P5','NGS2R_I#','10cycle invitroRNA indexingPCR','Source indexingPCR mixture unassembled')
        else:
            x=clean('rt_cleanup',x,'Sourceinvivo purifiedcDNA;exact initialcleanup ratio not assigned')
            x=pcr('rna_pcr1',x,'NGS1_F','NGS1_Bulk_R','15cycle invivoRNA firstPCR','SourceQ5HighFidelity')
            x=clean('rna_pcr1_cleanup',x,'0.8×AMPure cleanup')
            x=take('rna_half',x,'Half firstPCR product for secondPCR','Untransferred firstPCR material')
            x=pcr('rna_pcr2',x,'NGS2_F','NGS1_Bulk_R','15cycle invivoRNA nestedPCR','SourceQ5HighFidelity')
            x=clean('rna_pcr2_cleanup',x,'0.8×AMPure cleanup')
            x=pcr('rna_index',x,'P5','NGS2R_I#','9cycle invivoRNA indexingPCR','Source indexingPCR mixture unassembled')
        x=clean('final_rna_cleanup',x,'Source bulkRNAfinal0.8×AMPure purification')
        g.sequence(x,SequencingPlan(acquired_roles=('Read 1','Index 1','Read 2'),read_lengths={'Read 1':250,'Index 1':6,'Read 2':250},limitation='SourcebulkRNA MiSeq500cyclev2kit,10%PhiX;full molecular priming/index geometry unassembled.10ntbulkUMI is independent of Chromiumcell/UMI identity.'))
    g.declare_reviewed_scope(tuple(g.materials)+tuple(g.steps),SOURCE);g.add_source_item(SourceItem('actual_source_table','Actual final-version CARLINTableS1/array/primer original',LIMIT));return g

def protocol_graph():return variant_graph('single_cell_v2')

def render_page():
    return '\n'.join((
        head('CARLIN — targeted single-cell readout'), '<main class="wrap">',
        '<h1>CARLIN</h1>',
        '<p>The selected single-cell amplicon library is from mouse bone-marrow LSK cells '
        '(GSM4413319). It reports the lineage allele carried by a transcript.</p>',
        '<h2>Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', 28, 'Chromium cell barcode and transcript UMI.', 'extract'),
            read_spec('Read 2', 350, 'Array-derived cDNA sequence used to call the lineage allele.', 'include'),
            read_spec('Index 1 (i7)', 8, 'Sample index for the sequencing library.', 'demultiplex'),
        ), 'The cycle counts are reported in the associated manuscript for targeted MiSeq '
           'single-cell libraries. The selected MiSeq run SRR11312002 stores fixed fields of '
           '28 and 350 bases. No separate index field is identified in its record.'),
        '<p>The selected sample’s Chromium version and native priming sites remain open.</p>',
        '<p>The cell barcode can link the call to expression data from a separate transcriptome '
        'library. The UMI groups copies of one transcript. The i7 read identifies the sample.</p>',
        '</main>',
    ))

def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph();dna=variant_graph('bulk_dna');vitro=variant_graph('bulk_rna_in_vitro');vivo=variant_graph('bulk_rna_in_vivo');v3=variant_graph('single_cell_v3')
    c('Allvariants private',any(x.publishable for x in (g,dna,vitro,vivo,v3)),False);c('No finished marker','data-protocol-complete=' in render_page(),False)
    c('TargetedPCR uses wholecDNA aliquot',g.steps['target_pcr1'].inputs[0].material,'target_aliquot')
    c('Biotin belongs to actual source primer state',g.materials['biotin_forward'].state.modification,'biotin')
    c('NestedPCR takes only sourcehalfbeads',g.steps['target_pcr2'].inputs[0].material,'half_beads_chosen')
    c('Magnet removal precedes postnestedSPRI',g.steps['nested_spri'].inputs[0].material,'remove_beads_kept')
    c('IndexPCR takes onlyonetenth',g.steps['index_pcr'].inputs[0].material,'index_aliquot_chosen')
    c('gDNAUMItagging is extension notPCR',dna.steps['umi_extension'].kind,S.EXTENSION)
    c('InvivoRNA nestedPCR uses allocatedhalf',vivo.steps['rna_pcr2'].inputs[0].material,'rna_half_chosen')
    c('InvitroRNA doesnot silentlyuseQ5nestedroute','rna_pcr2' in vitro.steps,False)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'j.cell.2020.04.048_PMC7529102.xml.txt'
    if p.exists():
        text=' '.join(p.read_text().split())
        c('Selectedsource explicitlyspecifiesno-repeatdenaturation','five cycles without a denaturalization step' in text,True)
        c('Selectedsource biotincapture andhalfbeads','Half of the CARLIN-tagged Dynabeads' in text and '3h at room temperature' in text,True)
    else:c.skip('Source operation transcriptions','External original unavailable')
    c.report()
