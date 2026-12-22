"""LINNAEUS source-qualified conditional Methods routes and published SI primer inventory."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
import illumina as il
from chemdraw import Construct,Scene,Segment,feature,revcomp
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SequencingPlan
from pcr import PCRGeometry, PCRPrimer
from adapter_ligation import AdapterLigationGeometry
from protocol_model import role
from page import head
from seqprimers import read_spec, read_spec_table
PAGE_FILE='chem.html'
TITLE='LINNAEUS — transcriptome and RFP-scar recovery'
SOURCE='Published Online Methods (version of record, read 2026-12-22; agrees with accepted manuscript PMC5942543 Methods82–90) plus published SI MOESM11 Table 1 original PDF page 41'
GUIDE='10x Genomics CG00026 Rev B, PN-120233, introduction and Steps 4–5'
LIMIT='Private model. The published Methods name Chromium PN-120233 (v1; CG00026 Rev B bead primer carries P7/Read 2), but the published scar reverse primer is the 3′ end of TruSeq Read 1, which has no site on unfragmented v1 cDNA. Until reads or another source resolve the bead chemistry, the scar amplicon, its read layout and the transcriptome kit architecture stay open. The scar PCR views show inferred primer-defined ends of successful amplicons.'
TABLE='nbt.4124_41587_2018_BFnbt4124_MOESM11_ESM.pdf.txt'
RFP1='CGGCACGCTGATCTACAAGG'
RFP2=il.TRUSEQ_READ2+'GAGTTCAAGACCATCTACATGGCC'
REVERSE=il.TRUSEQ_READ1[-22:]
BULK_HANDLE='CCTTGGCACCCGAGAATTCCA'
BULK_REVERSE='GTTCAGAGTTCTACAGTCCGACGATC'+'GTCCTCGTTGTGGGAGGTG'
LINEAGE=feature('linnaeus.rfp_scar','lineage_barcode','unknown',note='Inherited RFP scars;multiple independently integrated reporter loci per cell,not a unique current-cell barcode.')
CELL=feature('linnaeus.chromium_cell','cell_barcode','unknown')
UMI=feature('linnaeus.chromium_umi','umi','unknown')

@dataclass(frozen=True)
class RecorderContext:
    independent_integrations:str='16–32 source ZebrabowM RFP integrations'
    guide_target:str='One source RFP target per reporter'
    def rows(self):
        sc=Scene();sc.strand('scar',[Segment('source RFP scar','[source/sample-dependent RFP indel allele]',placeholder=True,feature=LINEAGE)])
        sc.note('scar',self.independent_integrations+';creation/editing upstream of recovery,not an indel/cell-uniqueness prediction.');return sc.rows()

def bulk_forward(which):
    barcode={'a':'CTGGTCGG','b':'AGGCTCTA'}[which]
    return Construct([Segment('source bulkPCR handle',BULK_HANDLE),Segment('source inline sample barcode',barcode,'idx',feature=feature('linnaeus.bulk_sample','sample_index','fixed')),
        Segment('RFP forward arm',RFP1)],'Published bulk forward'+('1' if which=='a' else '2'))

def scar_template(label):
    scene = Scene()
    scene.strand('Scar-bearing input contribution', [
        role('RFP scar interval', molecular_feature=LINEAGE),
    ], label=label)
    scene.note('Scar-bearing input contribution',
               'Only the scar-bearing strand contribution is projected. Full boundaries remain open.')
    return scene


def scar_amplicon(forward_parts, reverse, *intervening):
    return Construct([
        *(replace(part, inferred=True) for part in forward_parts),
        role('RFP scar interval', molecular_feature=LINEAGE),
        *intervening,
        Segment('Reverse-primer-derived end', revcomp(reverse), inferred=True),
    ], name='INFERRED — Successful RFP PCR product class')



def bead_inventory():
    sc = Scene()
    for label, width, barcode in (("cell barcode", 14, CELL), ("UMI", 10, UMI)):
        sc.strand(label, [Segment(label, "N" * width, placeholder=True,
                                 inferred=True, feature=barcode)],
                  label="CG00026 Rev B component")
    return sc


def transcriptome_end_prep(fragment):
    tail = Segment("3′ dA", "A", inferred=True)
    sc = Scene()
    sc.strand("cDNA strand", [fragment, tail])
    sc.anneal("reciprocal cDNA strand", [fragment, tail], to="cDNA strand",
              pair=(fragment.name, fragment.name))
    return sc


def variant_graph(variant):
    if variant not in ('single_cell','bulk_dna','bulk_rna'):raise ValueError('Choose a source-defined recovery branch')
    g=ProtocolGraph(TITLE+' / '+variant,authority=SOURCE)
    def inp(key,label,kind=K.CATALYST,state=None):return g.input(key,label,kind,state=state)
    def op(key,x,label,kind,reagents=(),geometry=None,*,state=None):
        y=g.product(key+'_product',label+' reaction preparation;mixture not presumed pure',K.MOLECULAR,state=state);kw={} if geometry is None else {'geometry':geometry}
        g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(reagents),(y,),**kw);return y
    def clean(key,x,label):
        sel=inp(key+'_selection',label,K.SELECTION);y=g.product(key+'_kept','Source retained preparation',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Physically removed workup fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(sel,R.SELECTION)),(y,w));g.discard(w,'Actual source workup,not computational scar filtering or complete purity assertion');return y
    def pcr(key,x,f,r,label,*,reason=None,geometry=None,state=None):
        enzyme=inp(key+'_polymerase','Source PCR reagent/program unassembled')
        if geometry is None:
            geometry = PCRGeometry.unavailable(x.state, reason=reason)
        return op(key,x,label,S.PCR,((f,R.STRUCTURAL),(r,R.STRUCTURAL),(enzyme,R.CATALYST)),
                  geometry,state=state)
    if variant=='single_cell':
        cells=g.input('cells','Source scarred ZebrabowM single-cell suspension',K.BIOLOGICAL,primary=True,state=RecorderContext())
        bead=inp('bead','Historical Chromium PN-120233 bead components; CG00026 Rev B widths',K.OLIGO,bead_inventory())
        droplets=g.product('encapsulate_product','Source droplet cellular component; co-present bead oligo represented separately, not a physical fraction',K.MOLECULAR)
        retained_bead=g.product('retained_bead','Co-present source bead oligo retained from the one encapsulation supply; not a second addition or isolated fraction',K.OLIGO,state=bead_inventory())
        g.react('encapsulate','Source single-cell/barcoded-bead droplet encapsulation',S.GENERIC,((cells,R.TEMPLATE),(bead,R.STRUCTURAL)),(droplets,retained_bead),changes_molecule=False)
        lysis=inp('lysis_reagents','Historical source Chromium lysis chemistry unassembled',K.CONDITION)
        lysed=op('cell_lysis',droplets,'Source droplet cell lysis;soluble/insoluble species remain co-present',S.GENERIC,((lysis,R.CONDITION),))
        enzyme=inp('rt_enzyme','Historical source Chromium RT reagents unassembled')
        cdna=op('capture_rt',lysed,'PolyT reverse transcription introduces cell identifier/UMI',S.REVERSE_TRANSCRIPTION,((retained_bead,R.STRUCTURAL),(enzyme,R.CATALYST)))
        pooled=op('pool_cdna',cdna,'Source pooling of droplet-derived material;exact emulsion workup not reviewed',S.GENERIC)
        amp=inp('wta_reagents','Source first-amplification reagents/primers unassembled')
        amplified=op('initial_amplification',pooled,'Source first cDNA amplification',S.GENERIC,((amp,R.CATALYST),))
        gene=g.product('transcriptome_half','Half amplified whole-cDNA mixture for fragmented transcriptome library',K.MOLECULAR)
        scar=g.product('scar_half','Half amplified whole-cDNA mixture retained unfragmented for targeted RFP',K.MOLECULAR,
                       state=scar_template('Unfragmented RFP cDNA contribution'))
        g.react('library_split','Source half-and-half material allocation;not modality purification',S.SPLIT,((amplified,R.TEMPLATE),),(gene,scar))
        frag = inp('gene_fragmentation', 'Guide Covaris acoustic shearing reference', K.CONDITION)
        retained_interval = Segment('Host transcriptome cDNA fragment', 'N' * 25,
                                    placeholder=True, note='Schematic width; actual fragment ends unassigned')
        sheared = Scene.duplex((retained_interval,), label='Representative host transcriptome fragment')
        gene = op('gene_fragment', gene, 'Fragment transcriptome cDNA only',
                  S.FRAGMENTATION, ((frag, R.CONDITION),), state=sheared)
        gene = clean('gene_size_selection', gene, 'INFERRED — size-select the sheared transcriptome cDNA per ' + GUIDE)
        end_repair = inp('gene_end_prep_enzyme', 'Reference End Repair and A-tailing Enzyme, PN-220047')
        end_buffer = inp('gene_end_prep_buffer', 'Reference End Repair and A-tailing Buffer, PN-220046', K.CONDITION)
        prep = g.product('gene_end_prep_product', 'Representative dA-tailed transcriptome cDNA duplex',
                         K.MOLECULAR, state=transcriptome_end_prep(gene.state.strands['top'].segs[0]),
                         source=GUIDE)
        g.react('gene_end_prep', 'INFERRED — repair fragmented cDNA ends and add 3′ dA',
                S.END_REPAIR, ((gene, R.TEMPLATE), (end_repair, R.CATALYST), (end_buffer, R.CONDITION)),
                (prep,), source=GUIDE)
        r1_stock = Scene()
        r1_stock.strand('R1 adapter stock', [role('Historical R1 adapter; strand ends unresolved')])
        adapter = inp('gene_r1_adapter', 'Reference R1 Adaptor Mix, PN-220064', K.ADAPTER, r1_stock)
        ligase = inp('gene_ligase', 'Reference DNA Ligase, PN-220049')
        ligated_view = Scene()
        ligated_view.strand('adapter-bearing fragment', [role('R1 adapter region'),
            prep.state.strands['cDNA strand'].segs[0], role('Opposite adapter region unresolved')])
        ligated = op('gene_ligate', prep, 'INFERRED — attach R1 adapters to the prepared cDNA', S.LIGATION,
                     ((adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
                     AdapterLigationGeometry.unavailable(
                         'Rev B identifies the dA-tailed substrate and R1 Adaptor Mix. The original '
                         'adapter strand orders and sealed end geometry remain open.', prep.state, r1_stock),
                     state=ligated_view)
        cleaned = clean('gene_ligation_clean1', ligated, 'INFERRED — first post-ligation SPRIselect cleanup')
        cleaned = clean('gene_ligation_clean2', cleaned, 'INFERRED — second post-ligation SPRIselect cleanup')
        si_primer = inp('gene_si_primer', 'Rev B SI-PCR Primer supplied with the amplification mix', K.OLIGO)
        sample_index = inp('gene_index_primer', 'Rev B Single Cell 3′ Sample Index; study member unassigned', K.OLIGO)
        indexed = pcr('gene_index_pcr', cleaned, si_primer, sample_index,
                      'INFERRED — amplify and index the transcriptome library',
                      reason='Rev B lists an SI-PCR Primer and a selected Sample Index. The actual '
                             'study primer orders and their sites on this ligated preparation remain open.')
        recovered = clean('gene_pcr_clean1', indexed, 'INFERRED — first post-PCR SPRIselect cleanup')
        recovered = clean('gene_pcr_clean2', recovered, 'INFERRED — second post-PCR SPRIselect cleanup')
        lib = g.product('gene_library_product', 'Recovered transcriptome library', K.LIBRARY)
        g.react('gene_library', 'Retain the indexed transcriptome library eluate', S.GENERIC,
                ((recovered, R.TEMPLATE),), (lib,), changes_molecule=False, source=GUIDE)
        g.sequence(lib,SequencingPlan(acquisition='unspecified',limitation='Source reports NextSeq5002×75 andHiSeq25002×100;mapping those runs/primer lengths to each sample and full library geometry unassembled.'))
        f1=inp('rfp_f1','PublishedSI RFP forward1 inventory',K.OLIGO,Construct([Segment('RFP forward1',RFP1)]))
        f2=inp('rfp_f2','PublishedSI nested RFP forward2 inventory',K.OLIGO,Construct([Segment('nested RFP forward2',RFP2)]))
        reverse=inp('scar_reverse','PublishedSI source reverse handle',K.OLIGO,Construct([Segment('reverse',REVERSE)]))
        first_amplicon = scar_amplicon(f1.state.segments, REVERSE,
                                       role('Remaining Chromium-tagged cDNA interval'))
        scar=pcr('scar_pcr1',scar,f1,reverse,'First RFP-targeted PCR on unfragmented cDNA (INFERRED — product boundaries)',
                 reason='Actual occupied RFP and Chromium-adapter sites on the original cDNA are unresolved.',
                 state=first_amplicon)
        second_contact = PCRGeometry.single_contact(
            scar.state, PCRPrimer('Published scar reverse primer', REVERSE, len(REVERSE)),
            strand='top', statement='The reverse primer pairs with its copied end on the successful '
            'first-round duplex. The nested forward contact and exact scar span remain unresolved.')
        second_amplicon = scar_amplicon(f2.state.segments, REVERSE,
                                        role('Remaining Chromium-tagged cDNA interval'))
        scar=pcr('scar_pcr2',scar,f2,reverse,'Second nested RFP PCR (INFERRED — product boundaries)',
                 geometry=second_contact,state=second_amplicon)
        g.sequence(scar,SequencingPlan(acquisition='unspecified',limitation='Source scar reads carry same cell identifier/UMI as transcript reads;NextSeq5002×75 orHiSeq25002×100 reported,full product/primer geometry unassembled. Computational truncation to75nt is not physical DNA trimming.'))
    else:
        rv=inp('bulk_reverse','PublishedSI bulk scar reverse primer',K.OLIGO,Construct([Segment('bulk reverse',BULK_REVERSE)]))
        products=[]
        for key in ('a','b'):
            # Two symbolic samples expose actual physical pooling;the named source
            # primer members do not assign any particular experimental animal.
            sample=g.input(key+'_sample','Independent source sample '+key+';source allele identities unassigned',K.BIOLOGICAL if variant=='bulk_dna' else K.MOLECULAR,primary=True,state=RecorderContext())
            if variant=='bulk_dna':
                alkali=inp(key+'_alkali','50mMNaOH95C20min',K.CONDITION);x=op(key+'_lysis',sample,'Source heated alkaline DNA preparation;debris/reaction species retained',S.EXTRACTION,((alkali,R.CONDITION),))
                tris=inp(key+'_tris','One-tenthvolume1MTris-HClpH8.4',K.CONDITION);x=op(key+'_neutralize',x,'Neutralize without physical purification',S.QUENCHING,((tris,R.CONDITION),))
                used=g.product(key+'_used','20uL source neutralized preparation for PCR',K.MOLECULAR,
                               state=scar_template('Genomic RFP strand contribution'));unused=g.product(key+'_unused','Untransferred DNA preparation',K.MOLECULAR)
                g.react(key+'_aliquot','Take20uL PCR aliquot',S.SPLIT,((x,R.TEMPLATE),),(used,unused));g.mark_terminal(Terminal(unused.id,Disposition.UNRESOLVED,'Remainder not presumed disposed.'));x=used
            else:
                trizol=inp(key+'_trizol','Source TRIzol isolation;vendor detailed phase chemistry unreviewed',K.CONDITION);x=op(key+'_rna_isolation',sample,'Source TRIzol RNA preparation',S.EXTRACTION,((trizol,R.CONDITION),))
                x=clean(key+'_rna_recovery',x,'Isopropanol RNA precipitation;two75%ethanol pellet washes;air dry')
                dt=inp(key+'_polyt','Source polyT RT primer;length/full sequence unassembled',K.OLIGO)
                rt=inp(key+'_ssii','Source SuperScriptII and RNaseOUT at42C2h; supply packaging unassigned')
                nt=inp(key+'_rt_dntps','Source1mMdNTP molecular contribution; total/per-base convention and packaging unassigned',K.MOLECULAR)
                x=op(key+'_rt',x,'PolyT reverse transcription for bulk RNA scar detection',S.REVERSE_TRANSCRIPTION,((dt,R.STRUCTURAL),(rt,R.CATALYST),(nt,R.STRUCTURAL)),
                     state=scar_template('First-strand RFP cDNA contribution'))
            f=inp(key+'_bulk_forward','PublishedSI bulk primer member example;experimental sample assignment unassigned',K.OLIGO,bulk_forward(key))
            products.append(pcr(key+'_bulk_pcr',x,f,rv,'Barcoded RFP scar amplification (INFERRED — product boundaries)',
                                reason='Occupancy of both RFP primer sites on this input remains unresolved.',
                                state=scar_amplicon(f.state.segments,BULK_REVERSE)))
        product_class = scar_amplicon([
            Segment('Source bulk PCR handle', BULK_HANDLE),
            role('8-nt inline sample barcode',
                 molecular_feature=feature('linnaeus.bulk_sample','sample_index','unknown')),
            Segment('RFP forward arm', RFP1),
        ], BULK_REVERSE)
        pool=g.product('bulk_pool','Pooled sample-barcoded first PCR products',K.MOLECULAR,
                       state=product_class)
        g.react('bulk_pooling','Pool firstPCR products before adapterPCR',S.POOL,tuple((x,R.TEMPLATE) for x in products),(pool,))
        pool=clean('bulk_ampure',pool,'AMPure magnetic-bead cleanup')
        f=inp('adapter_pcr_forward','Source Illumina-adapter PCR forward primer;full identity not located in this source pass',K.OLIGO)
        r=inp('adapter_pcr_reverse','Source Illumina-adapter PCR reverse primer;full identity not located in this source pass',K.OLIGO)
        out=pcr('bulk_adapter_pcr',pool,f,r,'Second PCR adds Illumina sequencing adapters',
                reason='The first-round product carries the printed primer-defined ends. The exact '
                       'second-round oligos and their contact lengths remain unresolved.')
        g.sequence(out,SequencingPlan(acquisition='unspecified',limitation='Source bulk scar assay usesNGS;exact final purification/read/index/primer geometry unassembled.No single-cell UMI or cell barcode inferred for this bulk route.'))
    g.declare_reviewed_scope(REVIEWED_INPUT_STEPS[variant],SOURCE)
    g.add_source_item(SourceItem('unassembled_source','Historical kit/final-version/whole strand and read geometry',LIMIT));return g

REVIEWED_INPUT_STEPS={
    'single_cell':('cells','bead','encapsulate','lysis_reagents','cell_lysis','rt_enzyme','capture_rt','pool_cdna','wta_reagents','initial_amplification','library_split','gene_fragmentation','gene_fragment','gene_size_selection_selection','gene_size_selection','gene_end_prep_enzyme','gene_end_prep_buffer','gene_end_prep','gene_r1_adapter','gene_ligase','gene_ligate','gene_ligation_clean1_selection','gene_ligation_clean1','gene_ligation_clean2_selection','gene_ligation_clean2','gene_si_primer','gene_index_primer','gene_index_pcr_polymerase','gene_index_pcr','gene_pcr_clean1_selection','gene_pcr_clean1','gene_pcr_clean2_selection','gene_pcr_clean2','gene_library','rfp_f1','rfp_f2','scar_reverse','scar_pcr1_polymerase','scar_pcr1','scar_pcr2_polymerase','scar_pcr2'),
    'bulk_dna':('bulk_reverse','a_sample','a_alkali','a_lysis','a_tris','a_neutralize','a_aliquot','a_bulk_forward','a_bulk_pcr_polymerase','a_bulk_pcr','b_sample','b_alkali','b_lysis','b_tris','b_neutralize','b_aliquot','b_bulk_forward','b_bulk_pcr_polymerase','b_bulk_pcr','bulk_pooling','bulk_ampure_selection','bulk_ampure','adapter_pcr_forward','adapter_pcr_reverse','bulk_adapter_pcr_polymerase','bulk_adapter_pcr'),
    'bulk_rna':('bulk_reverse','a_sample','a_trizol','a_rna_isolation','a_rna_recovery_selection','a_rna_recovery','a_polyt','a_ssii','a_rt_dntps','a_rt','a_bulk_forward','a_bulk_pcr_polymerase','a_bulk_pcr','b_sample','b_trizol','b_rna_isolation','b_rna_recovery_selection','b_rna_recovery','b_polyt','b_ssii','b_rt_dntps','b_rt','b_bulk_forward','b_bulk_pcr_polymerase','b_bulk_pcr','bulk_pooling','bulk_ampure_selection','bulk_ampure','adapter_pcr_forward','adapter_pcr_reverse','bulk_adapter_pcr_polymerase','bulk_adapter_pcr'),
}

def protocol_graph():return variant_graph('single_cell')

def render_page():
    return '\n'.join((
        head('LINNAEUS — zebrafish single-cell readout'), '<main class="wrap">',
        '<h1>LINNAEUS</h1>',
        '<p>GEO lists two separately sequenced libraries for zebrafish Larva 1. GSM2830049 reports '
        'lineage scars and GSM2830056 reports gene expression.</p>',
        '<h2>Sequencing readout</h2>',
        read_spec_table((
            read_spec('Sequencing output', None,
                      'In the scar library, cDNA sequence identifies the lineage scar. In the expression '
                      'library, gene-derived cDNA identifies cell state.', 'include'),
        ), 'Both libraries carry a cell barcode that links observations from the same cell. '
           'Their molecular UMI groups copies of a transcript within that cell.'),
        '<p>Both selected scar runs, SRR6211477 and SRR6211478, are paired on HiSeq 2500. '
        'Each stores fixed fields of 130, 14 and 16 bases. The archive leaves the field roles '
        'open. The 75-base scar interval in the manuscript is a computational analysis window.</p>',
        '</main>',
    ))

def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph();bulk=variant_graph('bulk_dna');rna=variant_graph('bulk_rna')
    c('Allbranches private',any(x.publishable for x in (g,bulk,rna)),False);c('No finished marker','data-protocol-complete=' in render_page(),False)
    c('Scar branch is not the fragmented gene branch',g.steps['scar_pcr1'].inputs[0].material,'scar_half')
    c('Nested scar PCRs carry previous reaction',g.steps['scar_pcr2'].inputs[0].material,'scar_pcr1_product')
    c('Nested reverse site is checked on the actual first-round product view',
      (g.steps['scar_pcr2'].geometry.template is g.materials['scar_pcr1_product'].state,
       g.steps['scar_pcr2'].geometry.availability), (True, 'single_contact'))
    c('Bulk pooling precedes cleanup',bulk.steps['bulk_ampure'].inputs[0].material,'bulk_pool')
    c('Bulk adapter PCR draws the pooled primer-ended input carried through cleanup',
      bulk.steps['bulk_adapter_pcr'].geometry.template is bulk.materials['bulk_pool'].state, True)
    c('RNA source uses polyT SSII RT before RFP PCR',rna.steps['a_bulk_pcr'].inputs[0].material,'a_rt_product')
    p=sources_root()/Path(__file__).resolve().parents[1].name/TABLE
    if p.exists():
        source=''.join(p.read_text().split())
        for name,seq in (('RFP1',RFP1),('RFP2',RFP2),('reverse',REVERSE),('bulkReverse',BULK_REVERSE),('bulkF1',bulk_forward('a').top()),('bulkF2',bulk_forward('b').top())):c('PublishedTable1transcription '+name,seq in source,True)
    else:c.skip('PublishedTable1primer transcriptions','External original unavailable')
    single=protocol_graph()
    rt_bead=next(p.material for p in single.steps['capture_rt'].inputs if p.role is R.STRUCTURAL)
    c('RT consumes the co-present bead oligo produced by encapsulation',rt_bead in single.steps['encapsulate'].outputs,True)
    c.report()
