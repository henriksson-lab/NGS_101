from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from dataclasses import dataclass,replace
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from page import head,info
import seqprimers as sp
PAGE_FILE='chem.html'

class Operations:
    def __init__(self,g):self.g=g
    def op(self,key,x,label,reagent=None,state=None,chemical_state=None):
        g=self.g;inputs=[(x,R.TEMPLATE)]
        if reagent:
            y=g.input(key+'_condition',reagent,K.CONDITION);inputs.append((y,R.CONDITION))
        y=g.product(key+'_out',label+'; preparation includes unremoved companion species',K.MOLECULAR,state=state,chemical_state=chemical_state)
        g.react(key,label,S.GENERIC,inputs,(y,));return y
    def join(self,key,inputs,label,state=None,chemical_state=None):
        g=self.g;y=g.product(key+'_out',label+'; reaction components remain until an explicit separation',K.MOLECULAR,state=state,chemical_state=chemical_state)
        g.react(key,label,S.GENERIC,tuple((x,R.TEMPLATE if i==0 else R.STRUCTURAL) for i,x in enumerate(inputs)),(y,));return y
    def clean(self,key,x,label,*,state=None):
        g=self.g;z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Source physically retained fraction: '+label,K.MOLECULAR,state=state)
        w=g.product(key+'_removed','Source physically removed fractions; exact composition/purity unassigned',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Only the source physical separation; no perfect selectivity asserted.');return y
    def split(self,key,x,label,other_label,other=Disposition.UNRESOLVED):
        g=self.g;y=g.product(key+'_production',label,K.MOLECULAR)
        z=g.product(key+'_other',other_label,K.MOLECULAR)
        g.react(key,'Source physical allocation: '+label,S.SPLIT,((x,R.TEMPLATE),),(y,z));g.terminals[z.id]=Terminal(z.id,other,other_label);return y,z
    def qc(self,key,x,label):
        g=self.g;y=g.product(key+'_production','Production preparation retained independently from analytical aliquot',K.MOLECULAR)
        z=g.product(key+'_assay',label,K.QC)
        g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,z));g.terminals[z.id]=Terminal(z.id,Disposition.QC,'Analytical aliquot does not become the sequencing substrate.');return y
    def opaque(self,key,x,label):
        g=self.g;y=g.product(key+'_out',label,K.MOLECULAR)
        g.react(key,label,S.MAGIC,((x,R.TEMPLATE),),(y,),reason='Selected originals establish this operational continuation; full molecular inventory/geometry remains unassembled.');return y

def finish(g,x,readout):
    g.sequence(x,SequencingPlan(acquisition='unspecified',limitation=readout))
    g.declare_reviewed_scope(tuple(g.materials)+tuple(g.steps),SOURCE)
    g.add_source_item(SourceItem('unassembled','Unassembled source inputs, molecular geometry and directly linked targets',LIMIT));return g

def render_page():
    graph = protocol_graph()
    _, indexed_copy = tk102u_copying_reference()
    loaded = graph.materials['illumina_load_out']
    plan = graph.sequencing[loaded.id]
    reference = Construct(loaded.state.strands['top'].segs, name='Selected TK102U indexed duplex')
    primer = sp.TRUSEQ['R1']
    barcode, = sp.feature_spans(reference, (primer,), {'Read 1': len('AGCTA') + len(PATTERN)})
    linear = graph.materials['illumina_linear_out']
    route = Workflow(MolecularState('Linear TK102U copy with the ligated molecular barcode',
                                    tuple(linear.state.rows())), track_graph=False)
    for key, title, caption in (
        ('illumina_pcr_out', 'Copy the tagged insert and append a sample index',
         'The inferred example retains the 15-base molecular barcode and adds the '
         'separate six-base sample index. Index 1 is a published oligo example.'),
        ('illumina_load_out', 'Recover the indexed duplex for MiSeq',
         'Bead cleanup retains the indexed DNA. The sample-index member and '
         'technical index acquisition remain open.'),
    ):
        output = graph.materials[key]
        route.react(title, output.state.rows(), name=title, note=caption)
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>NOIR sequencing</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table((
            sp.read_spec('Read 1', 'unassigned', plan.read_uses['Read 1'], 'extract_then_include'),
        ), 'For the selected single-end MiSeq library, a compatible TruSeq reference places '
           f'the constrained molecular barcode at positions {barcode.cycles}. '
           'The same read carries genomic sequence for consensus within each barcode family. '
           'The six-base sample index belongs to the separate indexing primer.'),
        '<p>5 ng TK102U run DRR027510 stores one variable-length read per spot '
        '(mean 138.98 bases). The nominal 150-base spot does not establish a fixed '
        'stored read length. <a href="https://www.ncbi.nlm.nih.gov/sra/DRR027510">Matched archive</a></p>',
        '<h2>From the barcoded linear copy to the retained MiSeq library</h2>',
        workflow_panel(route),
        '<details><summary>Illumina adapter and primer contacts</summary>',
        panel(tk102u_adapter().rows(), caption='INFERRED — TK102U adapter register from Table S3'),
        sp.diagram(reference, (primer,), caption='INFERRED — compatible TruSeq Read 1 contact'),
        panel(indexed_copy.rows(), caption=indexed_copy.statement), '</details>',
        '<details><summary>Full Illumina library preparation and archive scope</summary>',
        info(plan.limitation), workflow_panel(workflow_from_protocol_graph(graph, loaded.id)), '</details>',
        '<details><summary>Independent Ion Proton library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, ENDPOINT)), '</details></main>',
    ))


from checks import Source,have
from storage import sources_root
import illumina as il
TITLE='NOIR — platform-specific ligated molecular tags and linear copying'
SOURCE='PublishedPMC4535617 Methods2.3/2.4; published dsv010supp.pdf Methodspp1–2,TablesS2/S3/footnotes'
LIMIT='The representative Illumina adapter register is inferred from two printed orders. The conditional Ion TK102U contact uses the printed Table S2 T01 adapter as a reference. Private incomplete source graph. NOIRconsensussoftwareisnotDNAchemistry. SourceIonN12 andIllumina15-baseBDHVBDHVBDHVBDH moleculebarcodes aredifferentpreparations,notoneassumed12bpwindow. Moleculartags versus sampleindexes areseparatestructuredinventories. Doublestrand-labelreplacementexperimentbypassesthe10-cyclelinearroute. Fullcohesiveends/junctions/modifiedprimerpools andhistoricalplatformgeometryremainunassembled;no perfecteliminationofearlyPCRerrors.'
ENDPOINT='ion_load_out'
PATTERN='BDHVBDHVBDHVBDH'
@dataclass(frozen=True)
class BarcodeClass:
    platform:str
    pattern:str
    def __post_init__(self):
        if (self.platform,self.pattern) not in {('Ion','N'*12),('Illumina',PATTERN)}:raise ValueError('Keepexactsourceplatform-specificbarcodepattern')
    @property
    def semantic(self):return feature('noir.'+self.platform.lower()+'.molecule','umi','random' if self.platform=='Ion' else 'degenerate',note='Source-declaredmolecularbarcode;notallPCRdaughtererrorscorrectedbychemistry')
    def copied(self):return (self.platform,self.pattern,'newDNAcopy;tagidentityretained,consensuslatercomputed')

def ill_adapter():
    return Construct([Segment('sourceRead1adapter',il.TRUSEQ_READ1),Segment('sourcefixedAGCTA','AGCTA'),Segment('Illumina15baseconstrainedmolecularbarcode',PATTERN,placeholder=True,feature=BarcodeClass('Illumina',PATTERN).semantic),Segment('sourcecommonend','GTACATATTGTCGTTAGAACGCG')])

def tk102u_adapter():
    """Representative ILMadS00/ILMadA11 pairing from Table S3."""
    read_arm, spacer, barcode, distal = ill_adapter().segments
    lead, paired_arm = read_arm.top[:13], read_arm.top[13:]
    sc = Scene()
    sc.strand('sense', [Segment('sense 5′ leader', lead), Segment('paired Read 1 arm', paired_arm),
                        spacer, barcode, distal])
    sc.anneal('antisense', [
        Segment('antisense 5′ overhang', 'CCCA'),
        Segment('distal complement', revcomp(distal.top)),
        Segment('antisense barcode classes', 'DHVBDHVBDHVBDHV', placeholder=True),
        Segment('spacer complement', revcomp(spacer.top)),
        Segment('Read 1 complement', revcomp(paired_arm)),
    ], to='sense', pair=('Read 1 complement', 'paired Read 1 arm'))
    return sc


def illumina_index1():
    index = feature("noir.illumina.sample", "sample_index", "fixed",
                    note="Table S3 index 1 example; study sample assignment remains open.")
    return Construct((Segment("P7", il.P7), Segment("Table S3 index 1", "CGTGAT", feature=index),
                      Segment("Index PCR primer annealing region", il.TRUSEQ_READ2[:24])),
                     name="Table S3 ILMPCRidx1")


def tk102u_copying_reference():
    linear = Construct((
        Segment("Linear primer universal arm", il.TRUSEQ_READ2, inferred=True),
        Segment("TK102U linear primer target arm", "CCGCTTCTTGTCCTGCTTGC", inferred=True),
        Segment("TK102U copied human interval", "[human target DNA]", placeholder=True),
        *complement_segments(ill_adapter().segments),
    ), name="Conditional TK102U linear copy through the barcoded adapter")
    universal = Construct((Segment("ILMPCR1", il.NEBNEXT_UNIVERSAL_PRIMER[:-9]),),
                          name="Table S3 ILMPCR1")
    first = PrimerExtension(
        linear, universal, len(universal.top()) - (len(il.P5) - 4),
        "The universal PCR primer pairs to the copied ILMadS00 Read 1 arm.")
    indexed = PrimerExtension(
        first.product("Conditional first PCR copy"),
        illumina_index1(), 24,
        "Index 1 pairs to the copied region-primer arm. The six-base sample "
        "index is separate from the carried 15-base molecular barcode.")
    return first, indexed


def sample_inventory(platform):
    sc=Scene();sc.strand('index',[Segment('source5ntindividualindex' if platform=='Ion' else 'source6ntPCRsampleindex','N'*(5 if platform=='Ion' else 6),placeholder=True,feature=feature('noir.'+platform.lower()+'.sample','sample_index','unknown',note='Memberandwholeprimerplacementunassembled'))],label='Identifierinventoryonly,notaseparatefreeindexreagent');return sc

def prepare(g,o,prefix,dna,platform):
    digestion_source = 'Published PMC4535617 §2.3 and Supplementary Methods p. 1'
    restriction_enzymes = g.input(
        prefix + '_restriction_enzymes', 'Source set-specific restriction enzyme mixture',
        K.CATALYST, source=digestion_source)
    restriction_buffer = g.input(
        prefix + '_digest_condition', 'FastDigest buffer and set-specific digestion program',
        K.CONDITION, source=digestion_source)
    digested = g.product(prefix + '_digest_out', 'Restriction-cut DNA and uncut material',
                         K.MOLECULAR)
    g.react(prefix + '_digest', 'Create the target-specific restriction ends',
            S.DIGESTION, ((dna, R.TEMPLATE), (restriction_enzymes, R.CATALYST),
                          (restriction_buffer, R.CONDITION)), (digested,), source=digestion_source)
    adapter = g.input(prefix + '_adapter', 'Source mixed target-adapter stock',
                      K.ADAPTER, state=tk102u_adapter() if platform == 'Illumina' else None,
                      chemical_state=BarcodeClass(platform, PATTERN if platform == 'Illumina' else 'N' * 12))
    ligase = g.input(prefix + '_ligase', 'Source E. coli DNA ligase', K.CATALYST,
                     source=digestion_source)
    cofactor = g.input(prefix + '_ligation_cofactor', 'NAD ligation cofactor', K.CONDITION,
                       source=digestion_source)
    x = g.product(prefix + '_ligation_out', 'Adapter-bearing fragments and ligation companions',
                  K.MOLECULAR)
    g.react(prefix + '_ligation', 'Attach molecular-barcode adapters to the cut DNA ends',
            S.LIGATION, ((digested, R.TEMPLATE), (adapter, R.STRUCTURAL),
                         (ligase, R.CATALYST), (cofactor, R.CONDITION)), (x,),
            geometry=AdapterLigationGeometry.unavailable(
                'The reported cohesive ligation precedes copying. Complete native target '
                'ends, occupied adapter members and the sealed junctions remain open.'),
            source=digestion_source)
    x=o.clean(prefix+'_clean1',x,'Source1.2xAMPureligationcleanup1')
    x=o.clean(prefix+'_clean2',x,'Source1.2xAMPureligationcleanup2')
    return x

ION_A_PRIMER = 'CCATCTCATCCCTGCGTGTC'  # Published Supplementary Table S2, T_PCR_A.


def ion_tk102u_copying_reference():
    """Conditional TK102U copy using the published T01 sense-adapter body."""
    index = feature("noir.ion.sample", "sample_index", "fixed",
                    note="Table S2 T01 example. The selected sample member remains open.")
    sense = (
        Segment("T_PCR_A adapter region", ION_A_PRIMER, inferred=True),
        Segment("Adapter spacer", "TCCGACTCAG", inferred=True),
        Segment("T01 sample index", "ACAGT", inferred=True, feature=index),
        Segment("Ion molecular barcode", "N" * 12, placeholder=True, inferred=True,
                feature=BarcodeClass("Ion", "N" * 12).semantic),
        Segment("Adapter region proximal to target", "GTACATATTGTCGTTAGAACGCG", inferred=True),
    )
    linear = Construct((
        Segment("trP1PE_TK102U.201Up", "CCTCTCTATGGGCAGTCGGTGATCCTCAGCCCGCTTCTTGTCCTGCTTGC",
                inferred=True),
        Segment("TK102U target interval and junction", "[human target DNA; junction open]",
                placeholder=True, inferred=True),
        *complement_segments(sense),
    ), name="INFERRED — TK102U linear copy through the Table S2 T01 sense adapter")
    universal = Construct([Segment("T_PCR_A", ION_A_PRIMER)], name="Table S2 T_PCR_A")
    return PrimerExtension(
        linear, universal, len(universal),
        "Table S2 T_PCR_A pairs to the copied terminal arm of the representative TK102U "
        "linear strand. The T01 index is a source example. The native ligation junction, "
        "opposite PCR primer assignment and complete product remain open.",
    )



def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE);o=Operations(g)
    for platform in ('Ion','Illumina'):
        k=platform.lower();dna=g.input(k+'_dna','Independentplatform-specificsourcegDNA/cfDNApreparation;notinventedsplitofonephysicalsample',K.MOLECULAR,primary=True)
        x=prepare(g,o,k,dna,platform)
        extension_source = 'Published Supplementary Methods p. 1, linear amplification'
        primer = g.input(k + '_region_primer', 'Source region-specific linear primer pool',
                         K.OLIGO, source=extension_source)
        polymerase = g.input(k + '_linear_polymerase', 'Q5 Hot Start High-Fidelity polymerase',
                             K.CATALYST, source=extension_source)
        nucleotides = g.input(k + '_linear_dntps', 'Source nucleotide mixture', K.MOLECULAR,
                              source=extension_source)
        buffer = g.input(k + '_linear_buffer', 'Q5 Reaction Buffer', K.CONDITION,
                         source=extension_source)
        mixed = g.product(k + '_linear_mix_out', 'Linear amplification mix with purification beads',
                          K.MOLECULAR)
        g.react(k + '_linear_mix', 'Resuspend the purified DNA in the linear amplification mix',
                S.GENERIC, ((x, R.TEMPLATE), (primer, R.STRUCTURAL), (polymerase, R.CATALYST),
                            (nucleotides, R.NUCLEOTIDES), (buffer, R.CONDITION)),
                (mixed,), changes_molecule=False, source=extension_source)
        x = mixed
        x=o.clean(k+'_bead_remove',x,'SourceexplicitremovalofAMPurebeadsbeforethermalcycling;retainsolution,notnewselectiveDNAcleanup')
        if platform == "Illumina":
            first, indexed = tk102u_copying_reference()
        else:
            first = ion_tk102u_copying_reference()
        linear_state = Scene()
        linear_state.strand('TK102U linear product', first.template.segments,
                            label=first.template.name)
        template = g.product(k + '_linear_template', 'Adapter-tagged DNA in the same solution', K.MOLECULAR)
        carried_primer = g.product(k + '_linear_primer', primer.label, K.OLIGO)
        carried_polymerase = g.product(k + '_linear_catalyst', polymerase.label, K.CATALYST)
        carried_nucleotides = g.product(k + '_linear_nucleotides', nucleotides.label, K.MOLECULAR)
        carried_buffer = g.product(k + '_linear_conditions', buffer.label, K.CONDITION)
        g.react(k + '_linear_components', 'Identify the template and reagents in the retained solution',
                S.GENERIC, ((x, R.TEMPLATE),),
                (template, carried_primer, carried_polymerase, carried_nucleotides, carried_buffer),
                changes_molecule=False, source=extension_source)
        x = g.product(k + '_linear_out', 'Linear copies carrying the ligated molecular barcode',
                      K.MOLECULAR, state=linear_state, inferred=True)
        g.react(k + '_linear', 'Extend the region primer to copy the ligated barcode',
                S.EXTENSION, ((template, R.TEMPLATE), (carried_primer, R.STRUCTURAL),
                              (carried_polymerase, R.CATALYST), (carried_nucleotides, R.NUCLEOTIDES),
                              (carried_buffer, R.CONDITION)), (x,), source=extension_source)
        x=o.clean(k+'_linear_clean',x,'Source1.2xAMPurepurificationoflinearproducts',state=x.state)
        if platform == "Illumina":
            f = g.input(k + "_pcr_f", "Source universal ILMPCR1 primer", K.OLIGO, state=first.primer)
            r = g.input(k + "_pcr_r", "Source index 1 oligo example; assignment open",
                        K.OLIGO, state=indexed.primer)
        else:
            f = g.input(k + "_pcr_f", "Source T_PCR_A universal Ion primer", K.OLIGO,
                        state=first.primer,
                        source="Published Supplementary Table S2 and Supplementary Methods pp. 1–2")
            r = g.input(k + "_pcr_r", "Source Ion PCR primer, whole body unassigned",
                        K.OLIGO, chemical_state=sample_inventory(platform))
        pcr_source = "NOIR published Supplementary Methods pp. 1–2, standard final amplification."
        enzyme_label = ('Source 0.4 units Platinum Taq High Fidelity' if platform == 'Ion'
                        else 'Source Platinum Taq High Fidelity polymerase')
        platinum = g.input(k+'_platinum', enzyme_label, K.CATALYST, source=pcr_source)
        buffer_label = ('1× High Fidelity PCR Buffer with 2 mM MgSO₄'
                        if platform == 'Ion' else 'PCR buffer and magnesium supply; concentrations open')
        buffer = g.input(k+'_pcr_buffer', buffer_label, K.CONDITION, source=pcr_source)
        nts_label = 'Source 0.2 mM dNTP supply' if platform == 'Ion' else 'Source dNTP supply'
        nts = g.input(k+'_pcr_nts', nts_label, K.MOLECULAR, source=pcr_source)
        template_dna = x.state
        reaction = g.product(k+'_pcr_mix_out', 'Complete PCR mixture with residual purification beads',
                             K.MOLECULAR, state=template_dna)
        g.react(k+'_pcr_mix', 'Resuspend the post-linear cleanup material in the PCR reaction mix',
                S.GENERIC, ((x,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),
                            (platinum,R.CATALYST),(buffer,R.CONDITION),(nts,R.STRUCTURAL)),
                (reaction,), changes_molecule=False, source=pcr_source)
        template_label = ('INFERRED — TK102U linear copy through the printed Illumina adapter'
                          if platform == 'Illumina' else 'INFERRED — TK102U linear copy through the printed Ion adapter')
        prepared = g.product(k+'_pcr_bead_remove_kept', 'PCR solution after removing the AMPure beads',
                             K.MOLECULAR, state=template_dna, inferred=True)
        beads = g.product(k+'_pcr_bead_remove_removed', 'Removed AMPure beads', K.WASTE)
        g.react(k+'_pcr_bead_remove', 'Remove the AMPure beads before thermal cycling',
                S.CLEANUP, ((reaction,R.TEMPLATE),), (prepared,beads), source=pcr_source)
        g.discard(beads, 'The source takes the reaction solution into thermal cycling.')
        template = g.product(k+'_pcr_template', template_label,
                             K.MOLECULAR, state=template_dna, inferred=True,
                             source=pcr_source + (' Table S3 supplies the conditional TK102U reference.'
                                                  if platform == "Illumina" else
                                                  ' Table S2 supplies the conditional TK102U reference.'))
        forward = g.product(k + '_pcr_mixed_forward', f.label, K.OLIGO,
                            state=f.state, chemical_state=f.chemical_state)
        reverse = g.product(k+'_pcr_mixed_reverse', r.label, K.OLIGO, state=r.state,
                            chemical_state=r.chemical_state)
        enzyme = g.product(k+'_pcr_mixed_polymerase', 'Same Platinum Taq polymerase in solution', K.CATALYST)
        in_buffer = g.product(k+'_pcr_mixed_buffer', 'Same PCR buffer in solution', K.CONDITION)
        in_nts = g.product(k+'_pcr_mixed_nts', 'Same dNTP supply in solution', K.MOLECULAR)
        g.react(k+'_pcr_components', 'Show the components still present in one PCR solution',
                S.GENERIC, ((prepared,R.TEMPLATE),), (template,forward,reverse,enzyme,in_buffer,in_nts),
                changes_molecule=False, source=pcr_source)
        if platform == "Illumina":
            geometry = StrandPCRGeometry(
                template.state,
                (PCRStrandContact('TK102U linear product', forward.id,
                                  first.primer, first.anneal_nt),),
                'Table S3 supports the local universal-primer contact on the retained '
                'TK102U linear-copy class. The index-primer reference uses the daughter '
                'of this copy. Other members and the full output remain unresolved.',
            )
        else:
            geometry = StrandPCRGeometry(
                template.state,
                (PCRStrandContact('TK102U linear product', forward.id,
                                  first.primer, first.anneal_nt),),
                first.statement,
            )
        programme_label = ('2 min at 95 °C; 30 cycles of 15 s at 95 °C and 1 min at 60 °C '
                           'for TP53 or 63 °C for KRAS/CTNNB1'
                           if platform == 'Ion' else 'Study-specific Illumina cycling conditions open')
        programme = g.input(k+'_pcr_programme', programme_label, K.CONDITION, source=pcr_source)
        reference_duplex = None
        if platform == "Illumina":
            daughter = indexed.product("Conditional TK102U Index 1 PCR daughter")
            reference_duplex = Scene.duplex(
                [replace(part, top="X" * 24, bottom=None, inferred=True)
                 if part.is_role_token() else replace(part, inferred=True)
                 for part in daughter],
                label="INFERRED — conditional TK102U indexed duplex",
            )
        x = g.product(k+'_pcr_out', 'Amplified library mixture before product cleanup',
                      K.MOLECULAR, state=reference_duplex, inferred=platform == "Illumina")
        g.react(k+'_pcr', 'Amplify the bead-cleared library with Platinum Taq High Fidelity',
                S.PCR, ((template,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),
                        (enzyme,R.CATALYST),(in_buffer,R.CONDITION),(in_nts,R.STRUCTURAL),
                        (programme,R.CONDITION)), (x,),
                geometry=geometry, source=pcr_source)
        if platform == 'Ion':
            x = o.clean(k + '_purify', x,
                        'Recover PCR products by AMPure XP or MinElute gel extraction; '
                        'the selected sample route is unassigned')
        else:
            x = o.clean('illumina_purify_first', x,
                        'Recover the final Illumina PCR products with the first 1× AMPure XP cleanup',
                        state=x.state)
            x = o.clean('illumina_purify', x,
                        'Repeat the 1× AMPure XP cleanup and elute in 20 µL nuclease-free water',
                        state=x.state)
        if platform == 'Ion':
            bead_source = 'Published section 2.4 and Ion PI Template OT2 200 Kit v3 guide MAN0009133 Rev. B.0, chapters 3–4'
            amplified_beads = o.opaque('ion_emulsion', x,
                                      'Ion OneTouch emulsion PCR; bead-associated and untemplated classes remain unresolved')
            enrichment = g.input('ion_es', 'Ion OneTouch ES bead enrichment preparation',
                                 K.SELECTION, source=bead_source)
            templated = g.product('ion_enriched_suspension', 'Enriched template-positive Ion Sphere Particle suspension',
                                  K.LIBRARY)
            excluded = g.product('ion_enrichment_fractions', 'Particles and solution outside the enriched output',
                                 K.WASTE)
            g.react('ion_enrich', 'Enrich template-positive particles after emulsion PCR',
                    S.SELECTION, ((amplified_beads, R.TEMPLATE), (enrichment, R.SELECTION)),
                    (templated, excluded), source=bead_source)
            g.discard(excluded, 'The template-positive particle suspension feeds acquisition.')
            run_source = 'Published PMC4535617 section 2.4, Sequencing'
            instrument = g.input('ion_proton', 'Ion Proton sequencer', K.CONDITION,
                                 source=run_source)
            chemistry = g.input('ion_sequencing_kit', 'Ion PI Sequencing 200 Kit v2 or v3',
                                K.CONDITION, source=run_source)
            loaded = g.product('ion_load_out', 'Enriched particles submitted for Ion Proton sequencing',
                               K.LIBRARY)
            g.react('ion_submit', 'Submit the enriched particle suspension for Ion Proton sequencing',
                    S.GENERIC, ((templated, R.TEMPLATE), (instrument, R.CONDITION),
                                (chemistry, R.CONDITION)), (loaded,), changes_molecule=False,
                    source=run_source)
            g.sequence(loaded, SequencingPlan(acquisition='unspecified',
                limitation='Source Ion Proton acquisition. Actual cycle and variant allocations remain open.'))
        else:
            library = g.product('illumina_load_out', 'Purified human DNA library supplied to MiSeq',
                                K.LIBRARY, state=x.state, inferred=True)
            run_source = 'Published PMC4535617 section 2.4, Sequencing'
            instrument = g.input('illumina_miseq', 'Illumina MiSeq', K.CONDITION,
                                 source=run_source)
            g.react('illumina_load', 'Supply the recovered indexed library to MiSeq', S.GENERIC,
                    ((x, R.TEMPLATE), (instrument, R.CONDITION)), (library,),
                    changes_molecule=False, source=run_source)
            g.sequence(library, SequencingPlan(acquired_roles=('Read 1',),
                read_uses={'Read 1': 'Group the TK102U reads by molecular barcode and apply the '
                                      'reported erroneous-tag cutoff before molecule counting.'},
                limitation='Published MiSeq single-end acquisition. DDBJ DRA002833 links '
                           'DRR027510, DRR027511, DRR027512 and DRR027513 to the 5, 10, '
                           '20 and 40 ng Illumina inputs, respectively. DRR027510 stores '
                           'one variable read per spot, mean 138.98 bases and standard '
                           'deviation 17.37. The nominal spot description is 150 bases. Technical '
                           'index acquisition and exact primer placement remain open.'))
    dna=g.input('ds_dna','Independentsourceheteroduplexdouble-strand-labelvalidationexperiment;notallclinicalinput',K.MOLECULAR,primary=True)
    x=prepare(g,o,'ds',dna,'Ion')
    a=g.input('ds_t_pcr_a','SourceT_PCR_A',K.OLIGO,state=Construct([Segment('sourceprimer',ION_A_PRIMER)]))
    b=g.input('ds_region','SourceDSvalidationregion-specificprimerpool;wholebodiesunassembled',K.OLIGO)
    x=o.join('ds_replace',(x,a,b),'PlatinumTaqHighFidelitykit/PyrococcusGB-D72°C20or30minreplacement-synthesisexperiment;newstranddiffersfromnativemismatchedpartner')
    x=o.op('ds_pcr',x,'Source30cyclesPCRwithout10-cyclelinear-amplificationstep;nativeheteroduplexbasesnotcomputationallycorrected','PlatinumTaqHighFidelity')
    x=o.opaque('ds_finish',x,'Sourcevalidationlibraryphysicalworkup/loadingdetailsnotfullyassignedinselectedDSsection')
    g.sequence(x,SequencingPlan(acquisition='unspecified',limitation='Publishedheteroduplexvalidationsequenced/analyzedusingmoleculartags;completeworkup/rungeometryunassembled.'))
    g.declare_reviewed_scope(tuple(key for key in (*g.materials, *g.steps)
                                   if key not in {'ion_es', 'ion_enrich'}),SOURCE)
    g.declare_reviewed_scope(('ion_es', 'ion_enrich'), bead_source)
    g.add_source_item(SourceItem('unassembled','Remainingwholeoligos,endgeometry,platform/cleanupallocationandlinkedsourcekitrevisions',LIMIT));return g

def selftest():
    from checks import Check
    c=Check();g=protocol_graph();ion=BarcodeClass('Ion','N'*12);ill=BarcodeClass('Illumina',PATTERN)
    c('Platformmolecularbarcodewidthsremain12and15',(len(ion.pattern),len(ill.pattern)),(12,15))
    c.raises('CannotreinterpretIlluminaasfreeN12',lambda:BarcodeClass('Illumina','N'*12))
    c('Copiesretaintheoriginaltagidentity',ion.copied()[:2],('Ion','N'*12))
    c('Linear extension uses the template from the bead-free solution',
      (g.steps['ion_linear'].inputs[0].material,
       g.steps['ion_linear_components'].inputs[0].material),
      ('ion_linear_template', 'ion_bead_remove_kept'))
    c('PCRonlyafterpostlinearphysicalpurification',g.steps['ion_pcr_mix'].inputs[0].material,'ion_linear_clean_kept')
    c('DSreplacementdoesnotrunthroughlinear10cycles','ds_linear' in g.steps,False)
    c('IonandIlluminaoriginaltemplatesindependent',g.steps['ion_digest'].inputs[0].material!=g.steps['illumina_digest'].inputs[0].material,True)
    reference = Construct(g.materials['illumina_load_out'].state.strands['top'].segs)
    barcode, = sp.feature_spans(reference, (sp.TRUSEQ['R1'],), {'Read 1': len('AGCTA') + len(PATTERN)})
    c('Compatible Read 1 reaches the molecular barcode after the five fixed bases',
      (barcode.feature.id, barcode.cycle_start, barcode.cycle_end),
      (BarcodeClass('Illumina', PATTERN).semantic.id, 6, 20))
    src=Source(sources_root()/'noir-sequencing__10.1093+dnares+dsv010'/'dnares_dsv010_supp_supp_dsv010_dsv010supp.pdf.txt','PublishedSI TableS3ILMadS00andmolecularbarcodefootnote')
    if have(c,src,label='Sourceplatformbarcodetranscription'):
        t=src.path.read_text();c('WholeILMadS00sourcebodyretained',''.join(s.top for s in ill_adapter().segments) in t,True)
        c('Sourceexplicitlydeclares15basedegeneratemoleculartag','"'+PATTERN+'" sequence is molecular barcode.' in t,True)
        first = ion_tk102u_copying_reference()
        sense = complement_segments(first.template.segments[2:])
        c("Table S2 prints the full T01 sense-adapter body",
          "biotin-" + "".join(part.top for part in sense).upper() in t, True)
        c("Table S2 prints the selected Ion TK102U region primer",
          first.template.segments[0].top in t, True)
    c('Incompletegeometrynopromotion',g.publishable,False);c.report()
