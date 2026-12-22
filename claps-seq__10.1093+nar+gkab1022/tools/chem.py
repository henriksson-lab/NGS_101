"""Private CLAPS-seq: independent source-owned adapters and genomic preparation."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, revcomp, workflow_from_protocol_graph, workflow_panel)
from page import head, info
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import NEBNEXT_ARM_READ2, NEBNEXT_UNIVERSAL_PRIMER, P7, P7_RC, TRUSEQ_READ1, TRUSEQ_READ2
import seqprimers as sp
from protocol_graph import AnnotationSlot, DepositedReadLayout, DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceCoverage,SourceItem,SequencingPlan,Terminal,Disposition
from protocol_views import SequencingReadout, assemble_page, deposited_read_layouts
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, StrandPCRGeometry
TITLE='CLAPS-seq selected genomic OG preparation'
PAGE_FILE = 'claps-seq.html'
AUTHORITY='PublishedPMC8643665main77–129 and published SI TableS1 originalPDFp2/lines33–88; two originals. Independent local chemistry, no PADD/source-family constructor inheritance.'
AD1T=NEBNEXT_ARM_READ2+'A'
AD1B='NNNNNGACTGGTTCCAATTGAAAGTGCTCTTCCGATCT'
AD2T=revcomp(TRUSEQ_READ1)
AD2B=TRUSEQ_READ1+'N'*5
EXTENSION='T'+revcomp(NEBNEXT_ARM_READ2)+'T'
SOURCE_ORDERINGS={'ad1t':'Phos-'+AD1T+'SpC3','ad1b':AD1B[:-1]+'*'+AD1B[-1],'ad2t':'Phos-'+AD2T+'SpC3','ad2b':AD2B+'SpC3','extension':EXTENSION}
INDEX = feature('claps_sample_index', 'sample_index', 'unknown')
P5_ARM = NEBNEXT_UNIVERSAL_PRIMER[:-len(TRUSEQ_READ1)]
UNIVERSAL_PRIMER = Construct((
    Segment('P5 flow-cell arm', P5_ARM, inferred=True),
    Segment('Read 1 tract pairing with Ad2', TRUSEQ_READ1, inferred=True),
), name='NEBNext Universal PCR Primer (E7335)')
INDEX_PRIMER = Construct((
    Segment('P7 flow-cell arm', P7, inferred=True),
    Segment('i7 index window', 'N' * 6, 'cbc', placeholder=True, inferred=True, feature=INDEX),
    Segment('Read 2 tract matching the Extension Primer', TRUSEQ_READ2, inferred=True),
), name='NEBNext Index Primer (E7335)')
FINAL_LIBRARY = Construct((
    Segment('P5 from the NEBNext Universal PCR Primer', P5_ARM, inferred=True),
    Segment('Read 1 site copied from Ad2', TRUSEQ_READ1),
    Segment('Genomic interval starting one base 3′ of the labelled lesion', 'X' * 16,
            placeholder=True),
    Segment('Fragment dA from end preparation', 'A'),
    Segment('Ad1 ligation arm', AD1T),
    Segment('Index-primer base completing the Read 2 site', revcomp(TRUSEQ_READ2[:1]), inferred=True),
    Segment('i7 sample index', 'N' * 6, 'cbc', placeholder=True, inferred=True, feature=INDEX),
    Segment('P7 from the NEBNext Index Primer', P7_RC, inferred=True),
), name='INFERRED — E7335-indexed CLAPS-seq library')
SEQ_PRIMERS = (sp.TRUSEQ['R1'], sp.TRUSEQ['R2'], sp.TRUSEQ['I1'])


def ad1():
    s=Scene();s.strand('top',[Segment('ad1_stem',AD1T[:14]),Segment('ad1_tail',AD1T[14:])],mod5='P',mod3='SpC3')
    s.anneal('bottom',[Segment('ad1_random5','N'*5,placeholder=True),Segment('ad1_btail',AD1B[5:23]),Segment('ad1_bstem',AD1B[23:-1]),Segment('ad1_terminal_T','T')],to='top',pair=('ad1_bstem','ad1_stem'),unpaired=('ad1_random5','ad1_btail','ad1_terminal_T'),mod3='OH; terminal PS bond');return s
def ad1_geometry(substrate):
    scene = ad1()
    source_tail = substrate.strands["top"].segs[-1]
    scene.anneal("substrate", [
        Segment("source_insert", "[source fragment]", placeholder=True), source_tail,
    ], to="bottom", pair=(source_tail.name, "ad1_terminal_T"),
       unpaired=("source_insert",), mod3="OH")
    donor = scene.ligation_end(
        "bottom", "ad1_terminal_T", kind="cohesive", polarity="3-prime",
        owner="adapter", text="Source Ad1 3′ T; adjacent top donor carries 5′ phosphate")
    recipient = next(end for end in substrate.overhangs if end.strand == "top")
    return AdapterLigationGeometry.known(
        "cohesive", substrate, scene, contact_pairs=((donor, recipient),),
        statement="The source Ad1 terminal T pairs to the selected dA overhang, adjacent "
                  "to the Ad1 top-strand 5′ phosphate. The whole sealed duplex remains unassembled.")

def ad2():
    s=Scene();s.strand('top',[Segment('ad2_stem',AD2T)],mod5='P',mod3='SpC3')
    s.anneal('bottom',[Segment('ad2_bstem',TRUSEQ_READ1),Segment('ad2_random5','N'*5,placeholder=True)],to='top',pair=('ad2_bstem','ad2_stem'),unpaired=('ad2_random5',),mod3='SpC3');return s
def ad2_end(substrate):
    extension = substrate.strands['extension']
    preceding, terminal = extension.segs[:-1], extension.segs[-1]
    s = ad2()
    s.anneal('substrate', extension.segs, to='bottom',
             pair=(terminal.name, 'ad2_random5'),
             unpaired=tuple(part.name for part in preceding), mod3=extension.mod3)
    s.ligation_end('top','ad2_stem',kind='splinted',polarity='5-prime',owner='adapter',text='SourceAD2top5P/duplex stem; N5pool splint member unassigned')
    s.ligation_end('substrate', terminal.name, kind='splinted', polarity='3-prime',
                   owner='substrate', text='Conditional matching member of the Ad2 splint pool')
    return s

def ad1_product(substrate, adapter):
    """Check the selected AD1T junction and full extension-primer footprint."""
    s = Scene()
    s.strand('Ad1-tagged template', [
        *substrate.strands['top'].segs,
        *adapter.strands['top'].segs,
    ], label='INFERRED selected Ad1-tagged template', mod3=adapter.strands['top'].mod3)
    s.junction('Ad1-tagged template', substrate.strands['top'].segs[-1].name,
               adapter.strands['top'].segs[0].name)
    return s


def ad2_product(substrate, adapter):
    """Represent the selected adapter-linked extension strand at the PCR boundary."""
    extension = substrate.strands['extension']
    donor = adapter.strands['top']
    s = Scene()
    s.strand('Ad2-tagged extension strand', [*extension.segs, *donor.segs],
             label='INFERRED Ad2-tagged DNA extension product', mod3=donor.mod3)
    splint = adapter.strands['bottom']
    s.anneal('Ad2 splint', splint.segs, to='Ad2-tagged extension strand',
             pair=(splint.segs[0].name, donor.segs[0].name), mod3=splint.mod3,
             label='INFERRED compatible splint may remain annealed at the ligation junction')
    s.junction('Ad2-tagged extension strand', extension.segs[-1].name, donor.segs[0].name)
    return s


def extension_reference():
    """Selected lesion-stalled duplex and the strand released from it."""
    template = Segment('Genomic interval copied before the lesion', 'X' * 19,
                       placeholder=True, note='Illustrative span with unassigned sequence and length')
    splint_target = Segment('Last five genomic positions before the lesion', 'N' * 5,
                            placeholder=True, note='Unassigned sequence at the potential Ad2 contact')
    lesion = Segment('Biotin-labelled 8-oxoguanine', 'G',
                     note='Modified guanine on the bead-associated template')
    primer_site = Segment('Ad1 ligation arm and adjacent dA', 'A' + AD1T, inferred=True)
    primer = Segment('Extension Primer', EXTENSION, inferred=True)
    copied = complement_segments([splint_target, template], ' complement')
    duplex = Scene()
    duplex.strand('template', [lesion, splint_target, template, primer_site], mod3='SpC3',
                  label='INFERRED — selected labelled genomic template')
    duplex.anneal('extension', [primer, *copied], to='template',
                 pair=(primer.name, primer_site.name), mod3='OH',
                 label='INFERRED — selected complement ends before the lesion')
    released = Scene()
    released.strand('extension', [primer, *copied], mod3='OH',
                    label='INFERRED — complementary strand released by NaOH')
    return duplex, released


def first_pcr_copy_reference(ligated):
    """Derive a complete conditional copy of the selected ligated strand."""
    original = ligated.strands['Ad2-tagged extension strand']
    parts = original.segs
    adapter = parts[-1]
    copied = complement_segments(parts[:-1], ' complement')
    contact = Segment('Universal primer 3′ contact', NEBNEXT_UNIVERSAL_PRIMER[-len(adapter.top):],
                      inferred=True, note='E7335 reference terminal phosphorothioate bond')
    tail = Segment('Universal primer 5′ tail', NEBNEXT_UNIVERSAL_PRIMER[:-len(AD2T)],
                   inferred=True)
    scene = Scene()
    scene.strand('Ligated strand', parts, mod3=original.mod3)
    scene.anneal('Conditional first copy', (tail, contact, *copied), to='Ligated strand',
                 pair=(contact.name, adapter.name), unpaired=(tail.name,))
    return scene


def index_primer_contact(first_copy, *, dual_index=False):
    copied = first_copy.strands['Conditional first copy'].segs
    terminal = copied[-1]
    reference = Scene()
    reference.strand('Selected first copy', copied)
    primer = Segment('Indexed primer terminal footprint', TRUSEQ_READ2[-len(terminal):],
                     inferred=True, note='Vendor reference terminal phosphorothioate bond')
    family = 'E7600 i7' if dual_index else 'E7335 indexed primer'
    upstream = [Segment('Remaining i7 landing-arm base', TRUSEQ_READ2[:-len(terminal)],
                        inferred=True)] if dual_index else []
    reference.anneal(f'Local {family}', (*upstream, primer), to='Selected first copy',
                     pair=(primer.name, terminal.name),
                     unpaired=tuple(segment.name for segment in upstream))
    return reference


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance');x=g.input(
        'dna', 'Extracted genomic DNA from the endogenous HeLa-S3 sample class',
        K.MOLECULAR, primary=True)
    def inp(k,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(g.input(k,label,kind,**kw),role)
    def cond(k,label):return inp(k,label,K.CONDITION,R.CONDITION)
    def op(k,label,kind,ins=(),geometry=None,product='Source mixture with residual/unconverted substrates and copresent reagents until workup', *, state=None):
        nonlocal x
        y=g.product(k+'_product',product,K.MOLECULAR,state=state);kw={}
        if geometry is not None:kw['geometry']=geometry
        if kind==S.GENERIC:kw['changes_molecule']=False
        outputs=(y,)
        if kind==S.AFFINITY_CAPTURE:
            r=g.product(k+'_unretained','Unretained physical affinity-capture fraction; recovery/fate unassigned',K.MOLECULAR);outputs=(y,r)
        g.react(k,label,kind,((x,R.TEMPLATE),)+tuple(ins),outputs,**kw);x=y
        if kind==S.AFFINITY_CAPTURE:g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'Only bead-bound fraction follows source washes.'))
    def clean(k,label,*,state=None,condition=None):
        nonlocal x
        y=g.product(k+'_kept','Source physically retained fraction; recovery/carryover unassigned',K.MOLECULAR,state=state);w=g.product(k+'_waste','Source separated workup fractions',K.WASTE);g.react(k,label,S.CLEANUP,((x,R.TEMPLATE),cond(k+'_condition',condition or label)),(y,w));g.discard(w,'Physicalworkup,notperfectspecificity.');x=y
    # Source prepares full50ul annealed stocks; selected reaction doses/remainders explicit.
    prepared={}
    for n,scene,dose in [(1,ad1(),'100pmol perug selectedDNA'),(2,ad2(),'40pmol')]:
        top_scene=Scene();top_scene.strand('oligo',[Segment('source_whole',AD1T if n==1 else AD2T)],mod5='P',mod3='SpC3')
        bottom_scene=Scene();bottom_scene.strand('oligo',([Segment('random5','N'*5,placeholder=True),Segment('source_fixed',AD1B[5:])]if n==1 else[Segment('source_fixed',TRUSEQ_READ1),Segment('random5','N'*5,placeholder=True)]),mod3='OH;terminalPS'if n==1 else'SpC3')
        top=g.input('ad'+str(n)+'t','Source100uMtopoligo '+SOURCE_ORDERINGS['ad'+str(n)+'t'],K.OLIGO,state=top_scene,chemical_state={'source_ordering':SOURCE_ORDERINGS['ad'+str(n)+'t']})
        bottom=g.input('ad'+str(n)+'b','Source100uMbottomoligo '+SOURCE_ORDERINGS['ad'+str(n)+'b'],K.OLIGO,state=bottom_scene,chemical_state={'source_ordering':SOURCE_ORDERINGS['ad'+str(n)+'b'],'terminal_PS':n==1})
        stock=g.product('ad'+str(n)+'_stock','Source50ul preparedadapterstock,100uMeacholigo',K.ADAPTER,state=scene);g.react('anneal_ad'+str(n),'Anneal the two adapter strands',S.HYBRIDIZATION,((top,R.TEMPLATE),(bottom,R.STRUCTURAL),cond('ad'+str(n)+'_buffer','Boil 2 min, slow cool to 25 °C in 5 mM Tris pH 8, 100 mM NaCl, 0.05 mM EDTA')),(stock,))
        a=g.product('ad'+str(n)+'_aliquot','Source'+dose+'selectedpreparedadapter',K.ADAPTER,state=scene);r=g.product('ad'+str(n)+'_remainder','Untransferredpreparedadapterstock; actualvolume/fateunassigned',K.MOLECULAR);g.react('ad'+str(n)+'_split','Take the reaction dose from the adapter stock',S.SPLIT,((stock,R.TEMPLATE),),(a,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'Untransferred adapter stock.'));prepared[n]=a
    op('label','Oxidize 8-oxoguanine and attach amine-PEG11-biotin',S.CHEMICAL_CONVERSION,(inp('biotin_probe','SourceAminePEG11biotin molecular tag',K.MOLECULAR,R.STRUCTURAL),cond('label_buffer','20 mM amine-PEG11-biotin and 5 mM K2IrBr6 in 100 mM phosphate pH 8, on ice 5 min')),product='SourcebiotinylatedOG classes,unreactedOG/otherDNA/background; no perfectselectivity or complete conversion')
    clean('g50','Remove reagents on a G-50 spin column',condition='MicroSpin G-50 prewashed with ice-cold water; column separation stops the reaction')
    clean('ethanol_label','Recover the labelled DNA by ethanol precipitation',condition='Ethanol precipitation; resuspend in TE')
    op('shear','Shear the labelled DNA',S.FRAGMENTATION,(cond('sonicator','Q800 sonicator, average about 600 bp'),))
    used=g.product('dna_used','Source up to5ug purified-fragment input selected for endprep; intervening purification workup/fractions unassembled',K.MOLECULAR);rest=g.product('dna_remainder','UntransferredlabelledDNAstock; mass/fateunassigned',K.MOLECULAR);g.react('dna_split','Take the end-preparation input from the labelled DNA (up to 5 µg)',S.SPLIT,((x,R.TEMPLATE),),(used,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Stockremainder.'));x=used
    fragment = Construct([Segment('Genomic fragment', 'X' * 24, placeholder=True,
                                    note='Unknown sequence and variable length')])
    blunt = Scene.duplex(fragment.segments, label='Reference blunt repaired duplex')
    end_prepared = dA_tailed_scene(EndPreparedDuplex(
        fragment, five_prime_phosphate=None,
    ), label='Selected dA-tailed duplex before Ad1 ligation')
    endprep_source = ('Published CLAPS-seq end preparation; NEB E6040 §§1.1–1.4, '
                      'catalog-matched kit-family reference')
    op('endprep', 'End-repair the source fragments', S.END_REPAIR,
       (inp('endprep_mix', 'NEBNext E6040 end-repair enzyme mix'),), state=blunt)
    clean('endprep_recovery', 'INFERRED — recover the end-repaired DNA by bead cleanup', state=blunt)
    op('add_da', 'Add 3′ dA to the repaired duplex',
       S.TAILING, (inp('tailing_enzyme', 'Reference Klenow fragment (3′→5′ exo−)'),
                   cond('tailing_buffer', 'Reference dA-tailing reaction buffer')),
       state=end_prepared)
    clean('post_tailing_recovery', 'INFERRED — recover the tailed DNA by bead cleanup',
          state=end_prepared)
    g.declare_reviewed_scope(
        ('endprep_recovery', 'endprep_recovery_condition', 'tailing_enzyme', 'tailing_buffer',
         'add_da', 'post_tailing_recovery', 'post_tailing_recovery_condition'),
        endprep_source)
    op('ligate1','Ligate Ad1 to the dA-tailed fragments',S.LIGATION,((prepared[1],R.STRUCTURAL),inp('quickligase','NEBNext T4 Quick Ligase'),cond('ligate1_conditions','100 pmol Ad1 per µg DNA, 4 °C overnight')),ad1_geometry(x.state), state=ad1_product(x.state, prepared[1].state))
    ad1_source = 'Published CLAPS-seq Methods, Fragmentation, end-repair and first adaptor ligation, line 111'
    beads = g.input('ad1_clean_condition', '0.7× DNA FragSelect XP', K.SELECTION, source=ad1_source)
    elution = g.input('ad1_elution', '15 µL 0.1× TE after removal of cleanup fractions',
                      K.CONDITION, source=ad1_source)
    recovered = g.product('ad1_clean_kept', 'Recovered Ad1-bearing DNA in 0.1× TE',
                          K.MOLECULAR, state=x.state)
    separated = g.product('ad1_clean_waste', 'Outside the Ad1 eluate', K.WASTE)
    g.react('ad1_clean', 'Recover ligated Ad1-bearing DNA before streptavidin capture', S.CLEANUP,
            ((x, R.TEMPLATE), (beads, R.SELECTION), (elution, R.CONDITION)),
            (recovered, separated), source=ad1_source)
    g.discard(separated, 'Outside the recovered eluate; molecular partition remains unassigned.')
    x = recovered
    g.declare_reviewed_scope((beads.id, elution.id, 'ad1_clean', 'ad1_split',
                              'shear', 'sonicator', 'dna_split', 'endprep_mix', 'endprep',
                              'quickligase', 'ligate1_conditions', 'ligate1'), ad1_source)
    g.declare_reviewed_scope(('ad1t', 'ad1b', 'ad1_buffer', 'anneal_ad1',
                              'ad2t', 'ad2b', 'ad2_buffer', 'anneal_ad2'),
                             'Published CLAPS-seq Supplementary Table S1, pp. 1–2 and annealing legend')
    g.declare_reviewed_scope(('ad2_split',),
                             'Published CLAPS-seq Methods, Second adaptor ligation, line 121')
    op('capture','Capture the biotinylated DNA on streptavidin beads',S.AFFINITY_CAPTURE,(inp('c1','SourceMyOneStreptavidinC1',K.SELECTION,R.SELECTION),inp('salmon','Source10ugsalmonspermDNAphysicalblockingstock',K.MOLECULAR,R.STRUCTURAL),cond('capture_buffer','5 µL C1 beads with 10 µg salmon sperm DNA in 0.5 M NaCl, 5 mM MgCl2, 10 mM Tris pH 8, 1 mM EDTA, 0.1% Tween 20, 0.1% CA630; 4 °C 1 h')),state=x.state)
    capture_washes=('1× B&W buffer','1× B&W buffer','Wash Buffer II','Wash Buffer II',
                    'Wash Buffer III','Wash Buffer III','1× TE','0.1× TE')
    for number, buffer in enumerate(capture_washes, start=1):
        clean(f'capture_wash_{number}',f'Wash the captured DNA beads with {buffer} (wash {number})',
              state=x.state)
    resuspended=g.product('capture_resuspended','Washed captured DNA beads resuspended in 0.1× TE',
                          K.MOLECULAR,state=x.state)
    g.react('resuspend_capture','Resuspend the washed beads before adding extension primer',S.GENERIC,
            ((x,R.TEMPLATE),cond('capture_resuspension','6 µL 0.1× TE')),(resuspended,),
            changes_molecule=False)
    x=resuspended
    primer_scene=Scene();primer_scene.strand('primer',[Segment('source_whole',EXTENSION)])
    p=g.input('extension_primer','Source30pmol '+EXTENSION,K.OLIGO,state=primer_scene,chemical_state={'source_ordering':EXTENSION})
    primer_bound = deepcopy(x.state)
    priming_tail = primer_bound.strands['Ad1-tagged template'].segs[1]
    primer_bound.anneal('Extension Primer', [
        Segment('5′ T and landing body', EXTENSION[:-1], inferred=True),
        Segment('3′ terminal T', EXTENSION[-1], inferred=True),
    ], to='Ad1-tagged template', pair=('3′ terminal T', priming_tail.name))
    op('primer_anneal','Anneal Extension Primer to bead-bound biotinylated DNA',
       S.HYBRIDIZATION,((p,R.STRUCTURAL),),state=primer_bound)
    template = g.product('extension_template', 'Bead-bound DNA with the primer annealed',
                         K.MOLECULAR, state=x.state)
    retained_primer = g.product('retained_extension_primer',
                                'Extension Primer already present in the tube',
                                K.OLIGO, state=p.state)
    g.react('extension_components', 'Identify the annealed template and retained primer',
            S.GENERIC, ((x, R.TEMPLATE),), (template, retained_primer),
            changes_molecule=False)
    x = template
    extension_stock=g.input('extension_reaction_stock','Source prepared KAPAHiFi extension reaction reagents; nucleotide formulation and original supply mode unassembled, no separate fresh dose inferred',K.MOLECULAR);extension_cat=g.product('extension_catalyst','Catalyst component of same source extension preparation',K.CATALYST);extension_nt=g.product('extension_nucleotides','Molecular nucleotide substrate component of same source extension preparation; amounts/convention unassigned',K.MOLECULAR);g.react('extension_reagent_components','Represent source extension preparation components, not separate invented additions',S.GENERIC,((extension_stock,R.TEMPLATE),),(extension_cat,extension_nt),changes_molecule=False)
    extended_view, released_view = extension_reference()
    op('extend','INFERRED — extend the bead-bound primer; selected stall shown',S.EXTENSION,
       ((retained_primer,R.STRUCTURAL),(extension_cat,R.CATALYST),(extension_nt,R.NUCLEOTIDES),
        cond('extension_program','KAPA HiFi programme: 98 °C for 21 s, then 68 °C for 2 min')),
       product='Bead-bound DNA preparation with stalled, read-through and unextended classes',
       state=extended_view)
    op('exoi','Digest excess Extension Primer with exonuclease I',S.DIGESTION,
       (inp('exoi_enzyme','Exonuclease I'),cond('exoi_conditions','1.5 µL ExoI, 37 °C 10 min')),state=extended_view)
    op('sds_stop','Stop the reaction with SDS',S.QUENCHING,
       (cond('sds','Equal volume of 1% SDS'),),state=extended_view)
    for number, buffer in enumerate(capture_washes[:6], start=1):
        clean(f'extension_wash_{number}',f'Wash the extension reaction beads with {buffer} (wash {number})',
              state=x.state)
    comp=g.product('complement_release','Sourcecollectedreleasedcomplementaryextensionstrands; carryoverunassigned',K.MOLECULAR,state=released_view);bound=g.product('bound_biotin_dna','Biotinylatedtemplate/beadresidualfraction; laterfateunassigned',K.MOLECULAR);g.react('release_split','Release the complementary strands from the bead-bound template',S.STRAND_SEPARATION,((x,R.TEMPLATE),cond('naoh_buffer','Fresh 0.1 M NaOH, 0.1% CA630, room temperature 2 min')),(comp,bound));g.mark_terminal(Terminal(bound.id,Disposition.UNRESOLVED,'Unreleased template/resin not sequenced by assertion.'));x=comp
    op('neutralize','Neutralize the released DNA',S.QUENCHING,
       (cond('acetate','0.5 M acetic acid'),),state=released_view)
    clean('release_ethanol', 'Recover neutralized complementary DNA by ethanol precipitation', state=x.state)
    op('ligate2','Ligate Ad2 to the stopped 3′ end',S.LIGATION,((prepared[2],R.STRUCTURAL),inp('sticky_ligase','Instant Sticky-end Ligase Master Mix (M0370L)'),cond('ligate2_conditions','40 pmol Ad2, 4 °C overnight')),AdapterLigationGeometry.known(
        'splinted', x.state, ad2_end(x.state),
        statement='The recovered complementary DNA is the ligation substrate. The Ad2 N5 family '
                  'shows a conditional splinted contact, with selected member and target bases unassigned.'),
       state=ad2_product(x.state, prepared[2].state))
    clean('ad2_clean','Purify the ligation products on beads',state=x.state,condition='0.8× DNA FragSelect XP beads')
    qc_source = 'Published CLAPS-seq Methods, second adaptor ligation, PMC8643665 line 121'
    qc = g.product('ligation_qc', 'Reported 2% of ligated DNA allocated for library quality assessment',
                   K.QC, state=x.state)
    prod = g.product('production', 'Remaining ligation product retained for production PCR',
                     K.MOLECULAR, state=x.state)
    g.react('qc_split', 'Separate the analytical aliquot from the production ligation stock',
            S.SPLIT, ((x, R.TEMPLATE),), (qc, prod), changes_molecule=False, source=qc_source)
    analyzed = g.product('ligation_qc_assayed', 'Ligation quality-check material outside production',
                         K.QC, state=qc.state)
    g.react('assess_ligation_quality', 'Check the quality of the reserved ligation aliquot',
            S.GENERIC, ((qc, R.TEMPLATE),), (analyzed,),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(analyzed.id, Disposition.QC, 'The assay chemistry and acceptance threshold remain open.'))
    g.declare_reviewed_scope(('qc_split', 'assess_ligation_quality'), qc_source)
    first_copy = first_pcr_copy_reference(prod.state)
    copy = first_copy.strands['Conditional first copy']
    amplified_state = Scene.duplex(list(FINAL_LIBRARY), label=FINAL_LIBRARY.name)
    pcr_source = 'Published CLAPS-seq Methods, PMC8643665 line 121'
    primer_stock = g.input('pcr_oligo_kit', 'NEBNext Multiplex Oligos for Illumina (E7335L drawn; E7600S alternative)',
                           K.MOLECULAR, source=pcr_source)
    shared_contact = UNIVERSAL_PRIMER
    forward = g.product('pcr_forward', 'NEBNext Universal PCR Primer, pairs with Ad2',
                        K.OLIGO, state=shared_contact, inferred=True,
                        source='NEB E7335 v8.0 p. 5; the E7600 i5 primer shares the 3′ contact (v6.0 p. 11).')
    reverse = g.product('pcr_reverse', 'NEBNext Index Primer, pairs with the copied Extension Primer',
                        K.OLIGO, state=INDEX_PRIMER, inferred=True,
                        source='NEB E7335 v8.0 p. 5; i7 member unassigned.')
    g.react('pcr_oligo_components', 'Identify the two oligo roles in the selected kit',
            S.GENERIC, ((primer_stock, R.TEMPLATE),), (forward, reverse),
            changes_molecule=False, source=pcr_source)
    g.declare_reviewed_scope((primer_stock.id, 'pcr_oligo_components'), pcr_source)
    mix_source = ('Published CLAPS-seq Methods, PMC8643665 line 121 and NEB M0544S '
                  'Ultra II Q5 Master Mix Product Information')
    pcr_mix = g.input('pcr_m0544s', 'NEBNext Ultra II Q5 Master Mix, M0544S',
                      K.MOLECULAR, source=mix_source)
    q5 = g.product('pcr_polymerase', 'Q5 polymerase component of M0544S', K.CATALYST)
    dntps = g.product('pcr_dntps', 'dNTPs in the same M0544S stock', K.MOLECULAR)
    buffer = g.product('pcr_buffer', 'Magnesium and buffer in the same M0544S stock', K.CONDITION)
    g.react('pcr_m0544s_components', 'Identify the co-present components of the PCR master mix',
            S.GENERIC, ((pcr_mix, R.TEMPLATE),), (q5, dntps, buffer),
            changes_molecule=False, source=mix_source)
    g.declare_reviewed_scope((pcr_mix.id, 'pcr_m0544s_components'), mix_source)
    x = prod
    op(
        'pcr', 'Amplify the ligated production fraction with NEBNext multiplex oligos',
        S.PCR, (
            (forward, R.STRUCTURAL),
            (reverse, R.STRUCTURAL),
            (q5, R.CATALYST), (dntps, R.NUCLEOTIDES), (buffer, R.CONDITION),
        ),
        StrandPCRGeometry(
            prod.state,
            (PCRStrandContact('Ad2-tagged extension strand', forward.id,
                              shared_contact, len(AD2T)),),
            'INFERRED — the NEBNext Universal PCR Primer pairs with the retained Ad2 top '
            'strand. The Index Primer pairs with the copied Extension Primer on the first copy '
            '(shown in the PCR detail views). The i7 member used per sample is not reported.',
        ),
        product='Amplified indexed production library',
        state=amplified_state,
    )
    g.declare_reviewed_scope(
        ('sticky_ligase', 'ligate2_conditions', 'ligate2', 'ad2_clean_condition', 'ad2_clean', 'pcr'),
        pcr_source)
    g.annotate(DetailView(
        'pcr', 'INFERRED — first copy creates an E7335 index-primer site',
        'A complete extension from the conditional universal contact copies the source '
        'Extension Primer region at the opposite end. The selected E7335 family can '
        'pair there in a subsequent cycle. Actual first-copy extent and kit choice remain open.',
        first_copy,
    ))
    g.annotate(DetailView(
        'pcr', 'INFERRED — 33-base indexed-primer footprint on the first copy',
        'The vendor reference shown is the shared terminal footprint. The remainder of '
        'the primer and the selected index are outside this local contact.',
        index_primer_contact(first_copy),
    ))
    g.annotate(DetailView(
        'pcr', 'INFERRED — E7600 i7 on the copy of the Extension Primer',
        'NEB E7600 v6.0 pp. 11–12 shows a common i5 arm with the same Ad2T contact '
        'as the E7335 reference. If that first extension completes, the i7 primer '
        'can pair along the copied Extension Primer. One base of its 34-base arm '
        'extends beyond that footprint. The historical primer pair remains open.',
        index_primer_contact(first_copy, dual_index=True),
    ))
    qualification = g.input('pool_eligibility', 'Published qualified-library criterion; threshold and assay open',
                            K.CONDITION, source=qc_source)
    qualified = g.product('qualified_library_stock', 'Amplified production library eligible for the reported pool',
                          K.LIBRARY, state=x.state)
    g.react('qualify_library_stock', 'Identify the amplified library stock eligible for pooling', S.GENERIC,
            ((x, R.TEMPLATE), (qualification, R.CONDITION)), (qualified,),
            changes_molecule=False, source=qc_source)
    g.declare_reviewed_scope((qualification.id, 'qualify_library_stock'), qc_source)
    x = qualified
    load_aliquot = g.product('loading_aliquot', 'Selected qualified aliquot; volume unassigned',
                             K.LIBRARY, state=x.state)
    load_rem = g.product('loading_remainder', 'Untransferred qualified library stock',
                          K.LIBRARY, state=x.state)
    g.react('loading_split', 'Transfer an aliquot of the qualified library to the pool',
            S.SPLIT, ((x, R.TEMPLATE),), (load_aliquot, load_rem), changes_molecule=False,
            source=qc_source)
    g.mark_terminal(Terminal(load_rem.id, Disposition.UNRESOLVED,
                             'The source does not assign the fate of the remainder.'))
    others=g.input('other_qualified_aliquots','Source other qualified sequencing-library aliquots at pool boundary; their stock preparations, identities and volumes unassembled',K.LIBRARY, source=qc_source)
    lib = g.product('library', 'Pool of qualified sequencing-library aliquots',
                    K.LIBRARY, state=load_aliquot.state)
    g.react('pool', 'Pool qualified library aliquots', S.POOL,
            ((load_aliquot, R.TEMPLATE), (others, R.TEMPLATE)), (lib,),
            changes_molecule=False, source=qc_source)
    g.declare_reviewed_scope(('loading_split', others.id, 'pool'), qc_source +
                             '. Qualified libraries were pooled; stock count and volumes remain open.')
    acquisition_source = ('Published CLAPS-seq Methods, PMC8643665 line 121; '
                          'matched HeLa GSE181312 RunInfo')
    instrument = g.input('novaseq_acquisition', 'NovaSeq 6000 acquisition for the represented HeLa runs',
                         K.CONDITION, source=acquisition_source)
    submitted = g.product('acquired_library', 'Pooled HeLa library at NovaSeq acquisition',
                          K.LIBRARY, state=lib.state)
    g.react('submit_pool', 'Send the qualified HeLa pool to paired-end acquisition',
            S.GENERIC, ((lib, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((instrument.id, 'submit_pool', submitted.id), acquisition_source)
    g.sequence(submitted, SequencingPlan(
        library=FINAL_LIBRARY,
        primers=SEQ_PRIMERS,
        acquired_roles=('Read 1', 'Read 2'),
        unassigned_roles=('Index 1 (i7)',),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        deposited_reads=tuple(
            DepositedReadLayout(run, (('Read 1', 150), ('Read 2', 150)),
                                f'https://www.ebi.ac.uk/ena/browser/view/{run}')
            for run in ('SRR15324464', 'SRR15324465', 'SRR15324466')
        ),
        limitation='The Methods specify paired-end acquisition on Illumina HiSeq X or NovaSeq. '
                   'The three endogenous HeLa-S3 archives identify NovaSeq 6000. '
                   'The 150-base mate lengths come from those archives. The programmed '
                   'index cycles and i7 members are not reported.',
    ))
    g.declare_reviewed_scope(
        ('extension_primer','primer_anneal','extension_components','extension_program','extend','exoi_enzyme','exoi_conditions','exoi',
         'sds','sds_stop','naoh_buffer','release_split','acetate','neutralize',
         'release_ethanol_condition','release_ethanol'),
        'Published CLAPS-seq Figure 1A, Affinity purification and primer extension Methods '
        '(PMC8643665 JATS lines 113–117), and Supplementary Table S1.')
    g.declare_reviewed_scope(
        ('dna', 'biotin_probe', 'label_buffer', 'label', 'g50_condition', 'g50',
         'ethanol_label_condition', 'ethanol_label'),
        'Published CLAPS-seq Methods, PMC8643665 lines 79, 97 and 105–107. '
        'The endogenous HeLa-S3 sample follows the described genomic labeling and G50 workup.')
    g.declare_reviewed_scope(
        ('extension_reaction_stock', 'extension_reagent_components'),
        'Published CLAPS-seq Methods, PMC8643665 line 117, report KAPA HiFi extension. '
        'The catalyst and nucleotide roles are local bookkeeping; formulation and supply mode remain open.')
    capture_source = ('Published CLAPS-seq Methods, Affinity purification and primer extension, '
                      'PMC8643665 lines 115–117.')
    wash_steps = tuple(
        step
        for stage, count in (('capture', len(capture_washes)), ('extension', 6))
        for number in range(1, count + 1)
        for step in (f'{stage}_wash_{number}', f'{stage}_wash_{number}_condition')
    )
    g.declare_reviewed_scope(
        ('c1', 'salmon', 'capture_buffer', 'capture', *wash_steps,
         'capture_resuspension', 'resuspend_capture'),
        capture_source,
    )
    g.add_source_item(SourceItem(
        'native_library_geometry', 'Native genomic CLAPS extension and final library geometry',
        'The Methods name KAPA HiFi for genomic extension. The catalogue number printed for the '
        'separate OGT assay has no established applicability to the genomic branch. '
        'The selected Ad2 degenerate member, historical E7335L or E7600S kit and index, '
        'and native PCR and sequencing contacts remain open.'))
    g.cover_source_item(SourceCoverage(
        'native_library_geometry', 'modelled', 'pcr',
        'Reviewed 2026-12-21: PMC8643665 Methods lines 117–121, Supplementary Table S1 and the '
        'NEB E7335 v8.0 and E7600 v6.0 manuals on disk. Ad2T is the reverse complement of the '
        'TruSeq Read 1 sequence and the Extension Primer equals the 3′ 33 bases of the TruSeq '
        'Read 2 primer, so the standard NEBNext Universal and Index primers and the standard '
        'Illumina sequencing primers apply (2026-12-20 standard vendor chemistry rule). E7335 is '
        'drawn as the representative kit; E7600 differs only in the outer index arms and is '
        'kept as a PCR detail view. The Ad2 N5 splint is a degenerate pool by design and is '
        'not incorporated into the sequenced strand. KAPA HiFi is the extension enzyme named in '
        'the genomic Methods. The i7 member and index cycles are not reported.'))
    return g


def render_page():
    graph = protocol_graph().require_publishable()
    plan = graph.sequencing['acquired_library']
    states = graph.materials
    precursor = states['extension_template']
    route = Workflow(MolecularState('Bead-associated DNA with its annealed extension primer',
                                   tuple(precursor.state.rows())), track_graph=False)
    for action, product, explanation in (
        ('Copy the retained strand to the labelled lesion', 'extend_product',
         'One inferred extension ends immediately before the marked guanine.'),
        ('Release the selected copy from its template', 'complement_release',
         'The labelled genomic template stays in the bead-associated fraction.'),
        ('Join Ad2 to the stopped copy', 'ligate2_product',
         'A matching member of the five-base splint pool can hold the ends together at the join.'),
        ('Add P5, P7 and the i7 index by PCR', 'pcr_product',
         'The universal primer pairs with Ad2 and the index primer with the copied Extension Primer.'),
    ):
        state = states[product]
        route.react(action, state.state.rows(), name=action, note=explanation)
    return assemble_page(graph, (
        head('CLAPS-seq'),
        '<div class="wrap" data-protocol-complete="true"><h1>CLAPS-seq</h1>',
        info('CLAPS-seq labels 8-oxoguanine in genomic DNA with biotin, captures the labelled '
             'fragments, and extends a primer from Ad1 until it stops at the lesion. The released '
             'copy receives Ad2 at its stopped 3′ end, so Read 1 starts next to the lesion. '
             '<a href="#sequencing-readout">Sequencing readout</a>.'),
        '<h2>From the selected stopped extension to the CLAPS-seq library</h2>',
        workflow_panel(route),
        info('INFERRED — one extension stops before a labelled lesion; stalling extent and '
             'read-through are not quantified here. The PCR draws the standard NEBNext E7335 '
             'Universal and Index primers named by the Methods; the E7600S dual-index '
             'alternative and the i7 member are not assigned to a sample.'),
        '<details><summary>Full retained preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'acquired_library')),
        '</details>',
        '<details><summary>Analytical ligation-quality check</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'ligation_qc_assayed', stop_steps={'qc_split'}), reference=True),
        '</details>',
        '<details><summary>Index-primer contacts on the first PCR copy</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        SequencingReadout(
            'acquired_library',
            note='Read 1 starts at the Ad2 junction, one base 3′ of the labelled lesion; the '
                 'analysis tests for a reference guanine one nucleotide upstream of the '
                 'alignment start. Read 2 reads from the Ad1 side and provides the opposite mate. '
                 'The three matched HeLa-S3 NovaSeq 6000 runs store 150-base mates; index '
                 'cycles are not reported.',
            caption='INFERRED — E7335-indexed CLAPS-seq library and read directions'),
        '<details><summary>Mate assignments and deposited lengths</summary>',
        info(plan.limitation),
        deposited_read_layouts(plan),
        '</details>',
        '<p class="research-notes"><a href="01_claps-seq.html">Research notes and source checklist</a></p>',
        '</div>',
    ))

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();c('Chemicaltagprecedes600bpshear',g.steps['shear'].inputs[0].material,'ethanol_label_kept')
    c('Sourceblockedtopdoesnotaddnucleotide',sum(len(s.top)for s in ad1().strands['top'].segs),len(AD1T))
    c('ExtensioninitialTretained',EXTENSION,'TGACTGGAGTTCAGACGTGTGCTCTTCCGATCT')
    c('Extensionconsumesretainedprimer',any(p.material=='retained_extension_primer'and p.role==R.STRUCTURAL for p in g.steps['extend'].inputs),True)
    c('Extensionnucleotidesfromsamepreparedstock',g.producer_of('extension_nucleotides').id=='extension_reagent_components'and any(p.material=='extension_nucleotides'and p.role==R.NUCLEOTIDES for p in g.steps['extend'].inputs),True)
    c('Sequencedrouteisreleasedcomplement',g.steps['neutralize'].inputs[0].material,'complement_release')
    released = g.materials['release_ethanol_kept'].state.strands['extension'].segs
    ligation = g.steps['ligate2'].geometry.scenes[1]
    ligated = g.materials['ligate2_product'].state
    product = ligated.strands['Ad2-tagged extension strand'].segs
    c('Ad2 contact and seal retain the released strand without adding a copied interval',
      (ligation.strands['substrate'].segs, product[:-1]), (released, released))
    c('The selected Ad2 splint retains the full source stem and five-base window',
      (ligated.strands['Ad2 splint'].partner, ''.join(s.top for s in ligated.strands['Ad2 splint'].segs)),
      ('Ad2-tagged extension strand', AD2B))
    c('Boundtemplateunresolved',g.terminals['bound_biotin_dna'].disposition,Disposition.UNRESOLVED)
    c('QCnotproductionPCR',g.steps['pcr'].inputs[0].material,'production')
    c('Library PCR receives catalyst, nucleotides and buffer from the same M0544S stock',
      tuple((g.producer_of(port.material).id, port.role) for port in g.steps['pcr'].inputs[-3:]),
      (('pcr_m0544s_components', R.CATALYST), ('pcr_m0544s_components', R.NUCLEOTIDES),
       ('pcr_m0544s_components', R.CONDITION)))
    c('Poolloadingretainsstockremainder',g.terminals['loading_remainder'].disposition,Disposition.UNRESOLVED)
    c('Actualpoolcombinesselectedandotheraliquots',g.steps['pool'].kind==S.POOL and {p.material for p in g.steps['pool'].inputs}=={'loading_aliquot','other_qualified_aliquots'},True)
    c('The amplified duplex remains on the selected sequencing route',
      g.materials['acquired_library'].state is g.materials['pcr_product'].state, True)
    c('Adapterstockremaindersretained',sum(k in g.terminals for k in ['ad1_remainder','ad2_remainder']),2)
    path=sources_root()/Path(__file__).resolve().parents[1].name/'nar_gkab1022_supp_gkab1022_supplemental_file.pdf.txt'
    if have(c,Source(path,'https://doi.org/10.1093/nar/gkab1022')):
        text=path.read_text()
        for name,seq in SOURCE_ORDERINGS.items():c('Originalwholemodifiedordering '+name,seq in text.splitlines(),True)
    c('Publishable graph',g.publication_problems(),[])
    c('Read 1 starts in the genomic interval after Ad2',sp.locate(FINAL_LIBRARY,sp.TRUSEQ['R1']).reads[:2],'XX')
    c('Page carries the completion marker','data-protocol-complete="true"' in render_page(),True)
    c.report()
if __name__=='__main__':selftest()
