"""Published ID-seq two-stage reporter barcoding; incomplete source-local model."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
import illumina as il
from chemdraw import Construct,MolecularState,Scene,Segment,Workflow,complement_segments,feature,revcomp,panel,workflow_from_protocol_graph,workflow_panel
from protocol_graph import DepositedReadLayout, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SourceCoverage,SequencingPlan,DetailView,AnnotationSlot
from protocol_views import render_annotations
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from page import head,info
import seqprimers as sp
PAGE_FILE='chem.html'
TITLE='ID-seq — source producer and two-stage reporter barcoding (partial)'
SOURCE='Published DOI10.1038/s41467-018-04761-0, PMC6008431 Methods sample barcoding; published SI Note1/Fig1 and SupplementaryData3'
PRODUCER_SOURCE = 'Cited van Buggenum et al. (2016), 10.1038/srep22675, Fig. 5 and Methods Production of TCO-PEG12-dsDNA'
LIMIT='Private partial model. The inferred producer duplex and azide tails use the cited 2016 chemistry and the 2018 workbook FLD0001 component example. The two downstream PCR diagrams combine workbook examples to check strand assembly. The PKIS tables assign the illustrated antibody and well barcodes. Plate assignment, modified released ends, and complete native sequencing geometry remain open.'
WORKBOOK='s41467-018-04761-0_supp_41467_2018_4761_MOESM6_ESM.xlsx.txt'
FORWARD=il.P5[:19]
ANCHOR='ATCAGTCAACAGATAAGCG'
PRODUCTION_REVERSE='TCGCTTATCTGTTGACTGAT'
WELL_BARCODE='AGAGTCGCGT'
WELL_HANDLE='GATCGGAAGAGCACACGTC'
PLATE_PRIMER_INDEX='ATCAGT'

def production_template():
    return Construct([Segment('source P5 prefix',il.P5[:25]),Segment('Read1 region',il.TRUSEQ_READ1),
        Segment('FLD0001 diversity spacer','A'),Segment('reporter UMI','N'*15,placeholder=True,feature=feature('idseq.umi','umi','random')),
        Segment('FLD0001 antibody barcode','GTATCGTCGT',feature=feature('idseq.antibody','feature_barcode','fixed')),
        Segment('template anchor',ANCHOR)],'Source production template FLD0001; not released dsDNA')

def well_primer():
    return Construct([Segment('second reverse handle',revcomp(WELL_HANDLE)),
        Segment('FLD0151 well barcode reverse strand',revcomp(WELL_BARCODE),feature=feature('idseq.well','sample_index','fixed')),
        Segment('production reverse segment',PRODUCTION_REVERSE)],'Source well reverse primer FLD0151')

def well_primer_family():
    return Construct([Segment('second reverse handle',revcomp(WELL_HANDLE)),
        Segment('well barcode, member varies',
                'N'*len(WELL_BARCODE),placeholder=True,feature=feature('idseq.well','sample_index','fixed')),
        Segment('production reverse segment',PRODUCTION_REVERSE)],'Data 3 well reverse-primer family')

def plate_primer_family():
    return Construct([Segment('P7',il.P7),
        Segment('plate index, member varies','N'*len(PLATE_PRIMER_INDEX),placeholder=True,
                feature=feature('idseq.plate','sample_index','fixed')),
        Segment('source truncated Read2 region',il.TRUSEQ_READ2[:-1])],'Data 3 plate adapter family')

def plate_primer():
    return Construct([Segment('P7',il.P7),Segment('source plate25 index in primer orientation',PLATE_PRIMER_INDEX,'idx',feature=feature('idseq.plate','sample_index','fixed')),
        Segment('source truncated Read2 region',il.TRUSEQ_READ2[:-1])],'Source plate reverse primer25')

def cleanup(g,key,x,label,title=None):
    title=title or label
    sel=g.input(key+'_selection',label,K.SELECTION)
    kept=g.product(key+'_kept','Retained material after: '+title,K.MOLECULAR,state=x.state)
    waste=g.product(key+'_waste','Physically removed '+key+' fractions',K.WASTE)
    g.react(key,title,S.CLEANUP,((x,R.TEMPLATE),(sel,R.SELECTION)),(kept,waste));g.discard(waste,'Removed only at this source-described separation')
    return kept

def producer_amplicon():
    parts = list(production_template())
    if not PRODUCTION_REVERSE[1:] == revcomp(parts[-1].top):
        raise ValueError('Production reverse primer no longer matches the reference anchor')
    parts.append(Segment('complement of the reverse primer 5′ base', revcomp(PRODUCTION_REVERSE[:1]),
                         inferred=True))
    return Construct(parts, 'Reference FLD0001 blunt production PCR amplicon')


def reference_barcoding():
    """Derive compatible PCR products from representative workbook components."""
    forward = PCRPrimer('common forward primer', FORWARD, len(FORWARD))
    template = producer_amplicon()
    well = well_primer()
    well_contact = PCRGeometry.exact(
        template, forward, PCRPrimer('FLD0151 reverse primer', well.top(), len(PRODUCTION_REVERSE)),
        statement='Conditional on the released reporter retaining the FLD0001 production duplex binding sites.')
    if well_contact.reverse_hit.end != len(template.top()):
        raise ValueError('the FLD0151 primer must bind the reference duplex through its anchor end')
    well_tail = list(well)[:-1]
    well_product = Construct([*template, *complement_segments(well_tail)],
                             'Conditional FLD0001/FLD0151 well product')
    plate = plate_primer()
    plate_contact = PCRGeometry.exact(
        well_product, forward, PCRPrimer('plate25 reverse primer', plate.top(), len(WELL_HANDLE)),
        statement='Conditional on PCR1 retaining the FLD0151-derived second reverse handle.')
    if plate_contact.reverse_hit.end != len(well_product.top()):
        raise ValueError('the plate primer must bind through the well-derived adapter end')
    plate_prefix = plate.top()[:-len(WELL_HANDLE)]
    adapter_extension = plate_prefix[len(il.P7) + len(PLATE_PRIMER_INDEX):]
    plate_parts = [*list(plate)[:2], Segment('plate Read 2 extension', adapter_extension)]
    plate_product = Construct([*well_product, *complement_segments(plate_parts)],
                              'Conditional workbook-component plate product')
    return well_contact, well_product, plate_contact, plate_product


def reference_duplex(construct):
    return Scene.duplex([replace(segment, inferred=True) for segment in construct],
                        label=construct.name)


RELEASED_END = 'linker remnant after DTT (inferred)'


def released_reporter(example):
    """Released reporter; the FLD0001 example keeps both inferred 3′ linker ends."""
    if not example:
        scene = Scene.duplex([Segment('reporter DNA interior', 'X' * 16, placeholder=True)],
                             label='Released reporter duplex; family members unassigned')
        return scene
    state = azide_reporter(mod3=RELEASED_END,
                           label='INFERRED — FLD0001 reporter released by DTT')
    state.note('top', 'Each 3′ azido-dA carries the triazole–PEG12–TCO linker. A conjugated end '
                      'keeps the tetrazine–PEG4 arm cut at its disulfide; an unconjugated end may '
                      'carry the diphenyltetrazine quench adduct.')
    return state


def azide_reporter(mod3='azide-dA', label=None):
    top = [replace(part, inferred=True) for part in producer_amplicon()]
    bottom = complement_segments(top, ' complement')
    tail = Segment('terminal azido-dA', 'A', inferred=True)
    state = Scene()
    state.strand('top', [*top, tail], label=label or 'Selected reporter strand', mod3=mod3)
    state.anneal('bottom', [*bottom, tail], to='top',
                 pair=(bottom[0].name, top[-1].name), label='Complementary reporter strand',
                 mod3=mod3)
    return state


def produce_reporter(g, templates):
    forward = g.input('production_forward', '2018 workbook production forward primer', K.OLIGO,
                      state=Construct([Segment('forward primer', FORWARD)]))
    reverse = g.input('production_reverse', '2018 workbook production reverse primer', K.OLIGO,
                      state=Construct([Segment('reverse primer', PRODUCTION_REVERSE)]))
    pfu = g.input('producer_pfu', 'Pfu proofreading polymerase from cited production method', K.CATALYST)
    reference = producer_amplicon()
    blunt = g.product('producer_blunt', 'Blunt production PCR duplex', K.MOLECULAR, state=reference)
    contacts = PCRGeometry.exact(
        reference, PCRPrimer('production forward', FORWARD, len(FORWARD)),
        PCRPrimer('production reverse', PRODUCTION_REVERSE, len(PRODUCTION_REVERSE)),
        statement='Sites shown on the derived FLD0001 exponential-cycle duplex. The reverse primer’s first T is unpaired on the ordered template.')
    g.react('producer_pcr', 'INFERRED — Pfu production PCR, reference FLD0001 duplex', S.PCR,
            ((templates, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (pfu, R.CATALYST)), (blunt,), geometry=StrandPCRGeometry(
                templates.state,
                (PCRStrandContact('FLD0001 ordered template example', reverse.id,
                                  reverse.state, len(PRODUCTION_REVERSE) - 1),),
                'The printed reverse primer binds over its 19-base terminal tract to the '
                'ordered FLD0001 example. The forward contact requires its complementary copy.'))
    g.annotate(DetailView(blunt.id, 'INFERRED — contacts on the derived FLD0001 duplex',
                          contacts.statement, state=contacts.rows()))
    recovered = cleanup(g, 'producer_pcr_clean', blunt, 'Cited production PCR column purification')
    azide = g.input('producer_azido_datp', 'Azide-dATP from the cited production method', K.MOLECULAR)
    klenow = g.input('producer_klenow', 'Klenow fragment lacking 3′→5′ exonuclease activity', K.CATALYST)
    tailed = g.product('producer_azide_dna', 'Reporter with terminal azido-dA addition',
                       K.MOLECULAR, state=azide_reporter())
    g.react('produce_dna', 'INFERRED — add one 3′ azido-dA at each eligible end', S.TAILING,
            ((recovered, R.TEMPLATE), (azide, R.STRUCTURAL), (klenow, R.CATALYST)), (tailed,))
    return cleanup(g, 'producer_tailing_clean', tailed, 'Cited cleanup of azide-labeled DNA')


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    # Actual source physical producer interfaces; full modified-dsDNA/read assembly remains a required source item below.
    template_view = Scene()
    template_view.strand('FLD0001 ordered template example', production_template().segments,
                         label='Published FLD0001 production template example')
    templates=g.input('production_templates','Actual source production-oligo family; study member unassigned',
                      K.OLIGO,primary=True,state=template_view,
                      chemical_state={'identity':'Source UMI15 and antibodyBarcode10; selected family members unassigned'})
    manufactured = produce_reporter(g, templates)
    def reaction(key,x,label,kind,extras=()):
        y=g.product(key+'_product','Actual '+label+' preparation; complete chemical structures/side products unassembled',K.MOLECULAR)
        g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(extras),(y,),changes_molecule=kind is not S.GENERIC);return y
    def mol(key,label):return(g.input(key,label,K.MOLECULAR),R.STRUCTURAL)
    def cond(key,label):return(g.input(key,label,K.CONDITION),R.CONDITION)
    dna_tco=reaction('dna_functionalize',manufactured,'Click DBCO-PEG12-TCO onto the azido-dA ends',S.CHEMICAL_CONVERSION,(mol('dbco_tco','Actual DBCO-PEG12-TCO molecular reagent'),cond('dna_environment','Actual source functionalization environment; exact formulation unassembled')))
    antibodies=g.input('antibody_family','Actual antibody family for source reporter conjugates',K.MOLECULAR)
    antibody_tz=reaction('antibody_functionalize',antibodies,'Functionalize antibodies with the cleavable tetrazine linker',S.CHEMICAL_CONVERSION,(mol('tetrazine_linker','Actual NHS-s-s-PEG4-tetrazine disulfide-linker reagent'),cond('bbs','50 mM BBS pH 8.4, 150 mM NaCl; antibody:NHS-s-s-PEG4-tetrazine 1:10')))
    conjugated=g.product('conjugated','Actual antibody–dsDNA conjugate family plus reaction material; protein-DNA complex, not pure oligo',K.MOLECULAR)
    g.react('conjugate','Join tetrazine antibodies to TCO-DNA',S.CHEMICAL_CONVERSION,((dna_tco,R.TEMPLATE),(antibody_tz,R.STRUCTURAL),cond('conjugation_buffer','BBS pH 8.4, Ab:DNA 4:1, 4 h at room temperature')),(conjugated,))
    quenched=reaction('conjugate_quench',conjugated,'Quench unreacted TCO with diphenyltetrazine',S.QUENCHING,(mol('quench_reagent','Actual excess3,6-diphenyltetrazine'),cond('quench_condition','Source quenching operation, no extra reagent dose')))
    # Source reports pooling the conjugate family before this affinity purification; count/individual members unassigned.
    pooled=reaction('conjugate_pool',quenched,'Source family-array conjugate pooling before affinity purification; full member allocation unassembled',S.GENERIC)
    affinity=cleanup(g,'conjugate_affinity',pooled,'Protein A/G beads overnight in BBS, then PBS washes',
                   'Capture pooled conjugates on protein A/G beads')
    citrate = g.input('conjugate_citrate', '0.1 M citrate elution buffer, pH 2.3', K.CONDITION)
    eluate = g.product('conjugate_eluate', 'Acidic antibody–DNA conjugate eluate', K.MOLECULAR)
    spent_beads = g.product('conjugate_spent_beads', 'Beads excluded after citrate elution', K.WASTE)
    g.react('conjugate_elute', 'Elute the conjugates from beads with citrate', S.EXTRACTION,
            ((affinity, R.TEMPLATE), (citrate, R.CONDITION)), (eluate, spent_beads),
            changes_molecule=False)
    g.discard(spent_beads, 'The eluate is carried forward separately from the affinity beads.')
    neutralized = reaction(
        'conjugate_neutralize', eluate, 'Immediately neutralize the eluate with Tris-HCl',
        S.QUENCHING, (cond('neutralization_tris', 'Tris-HCl neutralization buffer, pH 8.8'),)
    )
    purified = cleanup(g, 'zeba_1', neutralized, 'First Zeba desalting into PBS pH 7.4')
    purified=cleanup(g,'zeba_2',purified,'Second Zeba desalting into PBS pH 7.4')
    conj_qc=g.product('conjugate_qc','Actual source conjugate-DNA agarose analytical check; aliquot amount unassigned',K.QC)
    conjugate_stock=g.product('conjugate_stock','Actual conjugate stock after analytical allocation',K.MOLECULAR)
    g.react('conjugate_qc_allocate','Actual analytical check apart from staining stock',S.SPLIT,((purified,R.TEMPLATE),),(conj_qc,conjugate_stock));g.mark_terminal(Terminal(conj_qc.id,Disposition.QC,'Source actual gel check, not a purity calculation'))
    cells=g.input('cells','Actual keratinocyte well collection; individual wells/count/genotype assignments unassembled',K.BIOLOGICAL)
    fixed=reaction('fix',cells,'Fix cells with paraformaldehyde',S.CHEMICAL_CONVERSION,(mol('pfa','Actual paraformaldehyde molecular contribution'),cond('fix_condition','4% PFA in PBS, 15 min at room temperature, then PBS washes')))
    blocked=reaction('cell_block',fixed,'Permeabilize and block the cells',S.BINDING,(mol('cell_block_mix','Actual0.5xprotein-freeblockingbuffer/PBS/0.1%Triton/200ngmlsssalmonDNA carrier'),))
    stained=g.product('stained','Actual well-array antibody–DNA staining material; bound/unbound fractions unassigned',K.MOLECULAR)
    g.react('stain','Stain cells with the antibody–DNA conjugates',S.BINDING,((conjugate_stock,R.TEMPLATE),(blocked,R.ANALYTE)),(stained,))
    washed=cleanup(g,'stain_wash',stained,'PBS washes: 3 short, 3 × 15 min, 3 short',
                 'Wash away unbound conjugates')
    first=g.product('first_well','Actual one washed well contribution before release',K.MOLECULAR);other=g.product('other_wells','Actual remaining washed well collection; count/identities unassigned',K.MOLECULAR)
    g.react('well_array','Actual distinct well contributions BEFORE release and PCR; not copies of a completed product',S.SPLIT,((washed,R.TEMPLATE),),(first,other))
    releases={}
    for key,well in (('a',first),('b',other)):
        released = g.product(
            key+'_released', 'Released reporter DNA stock per well',
            K.MOLECULAR, state=released_reporter(example=key == 'a'))
        residual=g.product(key+'_cell_residual','Actual residual cell/protein material after collected reporter release',K.MOLECULAR)
        g.react(key+'_release','Release reporters by reducing the linker disulfide',S.CHEMICAL_CONVERSION,((well,R.TEMPLATE),mol(key+'_dtt','Actual source DTT molecular reductant'),cond(key+'_release_condition','10 mM DTT in BBS pH 8.4, 20–50 µL per well, 90 min at room temperature, mixing every 30 min')),(released,residual));g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'Residual physical cell/protein fraction; source disposal unassigned'))
        selected = g.product(key+'_pcr_input', 'Source 8–15 µL release-stock aliquot entering PCR1',
                             K.MOLECULAR, state=released.state)
        stock = g.product(key+'_release_stock', 'Untransferred released-DNA stock',
                          K.MOLECULAR, state=released.state)
        g.react(key+'_release_allocate','Take an aliquot of released DNA into the well PCR',S.SPLIT,((released,R.TEMPLATE),),(selected,stock));g.mark_terminal(Terminal(stock.id,Disposition.UNRESOLVED,'Source untransferred release stock'));releases[key]=selected
    fw=g.input('forward','Common 19-nt P5-end forward primer',K.OLIGO,state=Construct([Segment('forward',FORWARD)]))
    enzyme=g.input('pfu','Pfu polymerase, 1 µL per well PCR',K.CATALYST)
    nts=g.input('pcr1_nts','dNTPs, 0.2 mM',K.MOLECULAR)
    buffer_stock=g.input('pcr1_buffer_stock','Actual PCR1 PFU buffer allocations; same-stock salts/Tris/Triton/BSA components',K.MOLECULAR)
    buffer=g.product('pcr1_buffer','1× Pfu buffer',K.CONDITION)
    bsa=g.product('pcr1_bsa','BSA, 0.1 mg/mL, supplied in the Pfu buffer',K.MOLECULAR)
    g.react('pcr1_buffer_inventory','Components of the same actual PFU-buffer allocations; no physical separation',S.GENERIC,((buffer_stock,R.TEMPLATE),),(buffer,bsa),changes_molecule=False)
    pcr_source = "Published ID-seq Methods, Sample barcoding and sequencing library preparation"
    program = g.input('native_pcr_program', '95 °C for 3 min, then 10 cycles of 95 °C for 30 s, 60 or 54 °C for 30 s '
                      'and 72 °C for 30 s. Finish at 72 °C for 5 min and hold at 12 °C. '
                      'Annealing temperature assignment remains open.',
                      K.CONDITION, source=pcr_source)
    g.declare_reviewed_scope((program.id,), pcr_source)
    branches=[]
    well_contact, well_example, plate_contact, plate_example = reference_barcoding()
    for key in ('a','b'):
        x=releases[key]
        well_stock = well_primer() if key == 'a' else None
        well_source = SOURCE + '; GEO GSM2671839 PKIS well-barcode index (well 151)'
        rv = g.input(
            key+'_well_primer',
            'PKIS well 151 reference primer (FLD0151)' if well_stock else
            'Well-specific reverse primer with member unassigned',
            K.OLIGO, state=well_stock or well_primer_family(),
            source=well_source if well_stock else pcr_source + '; Supplementary Data 3 well_barcode sheet',
        )
        spike=g.input(key+'_spike','Source spike-in DNA barcodes; identities not assigned',K.MOLECULAR)
        y=g.product(key+'_barcoded','Well-barcoded reporters and source spike-ins in '+key,
                    K.MOLECULAR,state=reference_duplex(well_example) if key=='a' else None)
        label = '25 µL PCR1 per independent well class, using the source repeat program'
        if key == 'a':
            label = 'INFERRED — well PCR adds the inline well barcode'
        geometry = (
            StrandPCRGeometry(
                x.state,
                (PCRStrandContact('bottom', fw.id, fw.state, len(fw.state)),
                 PCRStrandContact('top', rv.id, well_stock, len(PRODUCTION_REVERSE))),
                "Both primers contact the conditional FLD0001 duplex interior. The PKIS "
                "barcode tables assign Actin and well 151 to the two identifiers shown. "
                "Native occupancy and residual linker ends remain open.",
            ) if key == 'a' else PCRGeometry.unavailable(
                x.state, reason='The other released reporters and their primer members remain unassigned.')
        )
        g.react(key+'_well_pcr',label,S.PCR,
            ((x,R.TEMPLATE),(spike,R.SPIKE_IN),(fw,R.STRUCTURAL),(rv,R.STRUCTURAL),(enzyme,R.CATALYST),(nts,R.STRUCTURAL),(buffer,R.CONDITION),(bsa,R.STRUCTURAL),(program,R.CONDITION)),(y,),
            source=pcr_source,
            geometry=geometry)
        branches.append(y)
    g.annotate(DetailView('a_pcr_input', 'INFERRED — conditional FLD0151 contact on the reporter',
                          well_contact.statement, state=well_contact.rows()))
    pool=g.product('pool','Pooled well products; one conditional component shown',K.MOLECULAR,state=branches[0].state)
    g.react('plate_pool','Pool well-specific PCR products per plate',S.POOL,tuple((x,R.TEMPLATE) for x in branches),(pool,))
    clean=cleanup(g,'first_column',pool,'Qiagen PCR purification column, 30 µL water elution',
                'Purify the pooled well products')
    exo=g.input('exoi','First Exonuclease I addition',K.CATALYST)
    digest_buffer=g.input('exo_buffer','1× PFU buffer, 30 min at 37 °C',K.CONDITION)
    dig=g.product('digested','Pooled DNA with primer digestion products still present',K.MOLECULAR,state=clean.state)
    g.react('primer_digest','Digest residual primers with Exonuclease I',S.DIGESTION,
            ((clean,R.TEMPLATE),(exo,R.CATALYST),(digest_buffer,R.CONDITION)),(dig,))
    heat=g.input('heat','80 °C for 20 min',K.CONDITION)
    inactive=g.product('inactive','Heat-inactivated reaction; digestion products not physically discarded',K.MOLECULAR,state=dig.state)
    g.react('exo_inactivation','Heat-inactivate Exonuclease I',S.THERMAL_TREATMENT,((dig,R.TEMPLATE),(heat,R.CONDITION)),(inactive,))
    allocated=g.product('plate_pcr_input','Actual15–17µlpostExoIstock allocation into PCR2',K.MOLECULAR,state=inactive.state)
    remainder=g.product('plate_pcr_stock','UntransferredpostExoIstock; initialcolumn30µl elution plus lateradditions, actualvolumeunassigned',K.MOLECULAR,state=inactive.state)
    g.react('plate_pcr_allocate','Take part of the digested pool into the plate PCR',S.SPLIT,((inactive,R.TEMPLATE),),(allocated,remainder));g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'Actual untransferred plate stock'))
    rv=g.input('plate_reverse','Plate index reverse primer; Data 3 family member unassigned',K.OLIGO,
               state=plate_primer_family(),source=pcr_source + '; Supplementary Data 3 plate_barcode_adapter sheet')
    pol2=g.input('pcr2_pfu','Pfu polymerase, 1 µL',K.CATALYST)
    nt2=g.input('pcr2_nts','dNTPs, 0.2 mM',K.MOLECULAR)
    buffer2_stock=g.input('pcr2_buffer_stock','Actual PCR2 PFU buffer allocation',K.MOLECULAR)
    buf2=g.product('pcr2_buffer','1× Pfu buffer',K.CONDITION)
    bsa2=g.product('pcr2_bsa','BSA supplied in the Pfu buffer',K.MOLECULAR)
    g.react('pcr2_buffer_inventory','Components of the same actual PCR2 buffer allocation; no physical separation',S.GENERIC,((buffer2_stock,R.TEMPLATE),),(buf2,bsa2),changes_molecule=False)
    pkis_plate_example = Construct([
        replace(part, top='N' * len(part.top), placeholder=True,
                note='Selected PKIS plate-index sequence unassigned')
        if part.feature and part.feature.id == 'idseq.plate' else part
        for part in plate_example
    ], 'Conditional PKIS library with unassigned plate index')
    indexed=g.product('indexed','Plate-index PCR reaction with a conditional PKIS example',
                      K.MOLECULAR, state=reference_duplex(pkis_plate_example))
    g.react('plate_pcr','INFERRED — plate PCR adds the plate index and P7 end',S.PCR,((allocated,R.TEMPLATE),(fw,R.STRUCTURAL),(rv,R.STRUCTURAL),(pol2,R.CATALYST),(nt2,R.STRUCTURAL),(buf2,R.CONDITION),(bsa2,R.STRUCTURAL),(program,R.CONDITION)),(indexed,),
        source=pcr_source,
        geometry=StrandPCRGeometry(
            allocated.state,
            (PCRStrandContact('bottom', fw.id, fw.state, len(fw.state)),),
            'The common forward primer matches the retained first-PCR interval in the conditional '
            'workbook example carried through the column and Exonuclease I workup. The actual '
            'plate-index member and full pool occupancy remain open.'))
    g.annotate(DetailView(allocated.id, 'INFERRED — conditional plate25 contact on the PCR1 product',
                          plate_contact.statement, state=plate_contact.rows()))
    second=cleanup(g,'second_column',indexed,'Qiagen PCR purification column',
                 'Purify the plate PCR product')
    finaldig=g.product('final_digest','Second ExonucleaseI reaction including digestion products',K.MOLECULAR,state=second.state)
    final_exo=g.input('final_exoi','Fresh 1 µL Exonuclease I addition',K.CATALYST)
    g.react('final_primer_digest','Digest residual primers again with Exonuclease I',S.DIGESTION,
            ((second,R.TEMPLATE),(final_exo,R.CATALYST)),(finaldig,))
    selected=cleanup(g,'pkis_size_selection',finaldig,'Zymo size-selection columns for fragments > 150 bp (PKIS branch)',
                   'Size-select the PKIS library')
    out = cleanup(g, 'minelute', selected,
                  'Qiagen MinElute purification, 10 µL elution buffer',
                  'Recover the final library on a MinElute column')
    qa = g.product('final_qa', 'Analytical aliquot from the final MinElute library',
                   K.QC, state=out.state, source=SOURCE)
    stock=g.product('final_stock','Actual library stock after analytical allocation; one conditional component shown',K.LIBRARY,state=out.state)
    g.react('qa_allocate', 'Set aside an aliquot for sizing',
            S.SPLIT, ((out,R.TEMPLATE),), (qa,stock))
    instrument = g.input('final_bioanalyzer', '2100 Bioanalyzer (Agilent)', K.CONDITION,
                         source=SOURCE)
    qc_result = g.product('final_size_result', 'Analytical fragment size; expected library near 185 bp',
                          K.QC, source=SOURCE)
    g.react('measure_final_size', 'Confirm the fragment size on the independent analytical aliquot',
            S.GENERIC, ((qa,R.TEMPLATE),(instrument,R.CONDITION)), (qc_result,),
            changes_molecule=False, source=SOURCE)
    g.mark_terminal(Terminal(qc_result.id, Disposition.QC, 'Analytical material outside the sequencing stock.'))
    g.declare_reviewed_scope((instrument.id, 'measure_final_size'), SOURCE)
    loading=g.product('loading','Actual NextSeq500 loading contribution; runendnumber/cyclesunassigned',K.LIBRARY,state=stock.state)
    rest=g.product('library_stock','Untransferredpreparedlibrary stock; amount/fateunassigned',K.LIBRARY,state=stock.state)
    g.react('loading_allocate','Take the library for sequencing',S.SPLIT,((stock,R.TEMPLATE),),(loading,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Prepared library remainder'))
    sequencer = g.input('nextseq_500', 'Illumina NextSeq 500', K.CONDITION, source=SOURCE)
    loaded = g.product('loaded_pkis_library', 'PKIS library allocated to the reported run',
                       K.LIBRARY, state=loading.state)
    g.react('load_pkis_library', 'Load the PKIS library on the NextSeq 500',
            S.GENERIC, ((loading,R.TEMPLATE),(sequencer,R.CONDITION)), (loaded,),
            changes_molecule=False, source=SOURCE)
    g.declare_reviewed_scope((sequencer.id, 'load_pkis_library', loaded.id), SOURCE)
    library = Construct(loaded.state.strands['top'].segs, 'PKIS reporter library')
    g.sequence(loaded, SequencingPlan(
        library=library, primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['I1']),
        acquired_roles=('Read 1', 'Index 1 (i7)'),
        read_uses={'Read 1': 'extract', 'Index 1 (i7)': 'demultiplex'},
        deposited_reads=(DepositedReadLayout(
            'SRR5705259', (('Forward application read', 64), ('Second deposited record, role unassigned', 14)),
            'https://www.ncbi.nlm.nih.gov/sra/SRR5705259',
        ),),
        limitation='The PKIS screen used NextSeq 500. ENA labels experiment SRX2929085 '
                   'single-end and its submission schema identifies a 64-base forward '
                   'application read. NCBI statistics for SRR5705259 distinguish the '
                   '64-base read and a separate 14-base record. The latter record cannot '
                   'be assigned to a biological mate or to the plate index from these lengths. '
                   'Supplementary Note 2 reports bcl2fastq demultiplexing on the index '
                   'added in PCR2, so an i7 index read was acquired; its cycle count is not '
                   'reported. The TruSeq Read 1 and Index 1 primer contacts are inferred '
                   'from the Data 3 adapter sequences and standard Illumina chemistry.',
    ))
    g.declare_reviewed_scope(REVIEWED_TARGETS,SOURCE)
    g.declare_reviewed_scope((
        'production_forward', 'production_reverse', 'producer_pfu', 'producer_pcr',
        'producer_pcr_clean_selection', 'producer_pcr_clean', 'producer_azido_datp',
        'producer_klenow', 'produce_dna', 'producer_tailing_clean_selection',
        'producer_tailing_clean',
    ), PRODUCER_SOURCE + '; ID-seq 2018 Supplementary Data 3 production template and primers.')
    g.add_source_item(SourceItem(
        'native_released_reporter', 'Native producer modifications and DTT-released ends',
        'van Buggenum et al. 2016 (PMC4780193) Results and Methods, Production of '
        'TCO-PEG12-dsDNA, conjugation and DTT release; ID-seq 2018 Methods conjugation.'))
    g.cover_source_item(SourceCoverage(
        'native_released_reporter', 'modelled', 'a_released',
        'Pfu blunt PCR, one Klenow-added 3′ azido-dA per end, SPAAC to DBCO-PEG12-TCO, '
        'iEDDA to NHS-s-s-PEG4-tetrazine antibodies and DTT disulfide cleavage are drawn '
        'as inferred 3′ linker remnants on the FLD0001 example. Per-end occupancy '
        '(one or two conjugated ends, quench adduct) is not resolved; PCR contacts '
        'lie in the unmodified interior.'))
    g.add_source_item(SourceItem(
        'native_well_plate_and_run', 'Study-specific well, plate and run-primer assignment',
        'ID-seq 2018 Methods sample barcoding and data analysis, Supplementary Note 1/2 and '
        'Figure 1, Supplementary Data 3 plate_barcode_adapter sheet, GEO GSM2671839 PKIS '
        'barcode tables and SRA SRX2929085.'))
    g.cover_source_item(SourceCoverage(
        'native_well_plate_and_run', 'modelled', 'loaded_pkis_library',
        'Well 151 and Actin identifiers come from the PKIS tables. The plate index is drawn '
        'as an unassigned six-base member of the printed Data 3 TruSeq-style adapter family. '
        'The i7 index read and TruSeq Read 1 use standard Illumina primers (2026-12-20 '
        'vendor-chemistry rule); index cycle count and the 14-base archive record remain open.'))
    return g

REVIEWED_TARGETS=tuple("""production_templates dbco_tco dna_environment dna_functionalize dna_functionalize_product antibody_family tetrazine_linker bbs antibody_functionalize antibody_functionalize_product conjugation_buffer conjugate conjugated quench_reagent quench_condition conjugate_quench conjugate_quench_product conjugate_pool conjugate_pool_product conjugate_affinity_selection conjugate_affinity conjugate_affinity_kept conjugate_affinity_waste conjugate_citrate neutralization_tris conjugate_neutralize conjugate_elute conjugate_eluate zeba_1_selection zeba_1 zeba_1_kept zeba_1_waste zeba_2_selection zeba_2 zeba_2_kept zeba_2_waste conjugate_qc_allocate conjugate_qc conjugate_stock cells pfa fix_condition fix fix_product cell_block_mix cell_block cell_block_product stain stained stain_wash_selection stain_wash stain_wash_kept stain_wash_waste well_array first_well other_wells
a_dtt a_release_condition a_release a_released a_cell_residual a_release_allocate a_pcr_input a_release_stock b_dtt b_release_condition b_release b_released b_cell_residual b_release_allocate b_pcr_input b_release_stock
forward pfu pcr1_nts pcr1_buffer_stock pcr1_buffer_inventory pcr1_buffer pcr1_bsa a_well_primer a_spike a_well_pcr a_barcoded b_well_primer b_spike b_well_pcr b_barcoded plate_pool pool first_column_selection first_column first_column_kept first_column_waste exoi exo_buffer primer_digest digested heat exo_inactivation inactive plate_pcr_allocate plate_pcr_input plate_pcr_stock plate_reverse pcr2_pfu pcr2_nts pcr2_buffer_stock pcr2_buffer_inventory pcr2_buffer pcr2_bsa plate_pcr indexed second_column_selection second_column second_column_kept second_column_waste final_exoi final_primer_digest final_digest pkis_size_selection_selection pkis_size_selection pkis_size_selection_kept pkis_size_selection_waste minelute_selection minelute minelute_kept minelute_waste qa_allocate final_qa final_stock loading_allocate loading library_stock""".split())

def production_binding_reference():
    # Source template's19ntanchor pairs19of20production-reverse bases; no manufactured-end identity is asserted.
    template=production_template();sc=Scene();sc.strand('template',list(template),label='Printed FLD0001 template reference, not manufactured modified dsDNA')
    sc.anneal('production reverse',[Segment('source reverse5prime extra T',PRODUCTION_REVERSE[:1]),Segment('source reverse3prime anchor',PRODUCTION_REVERSE[1:])],to='template',pair=('source reverse3prime anchor','template anchor'),unpaired=('source reverse5prime extra T',))
    return sc

def render_page():
    from chemdraw import protocol_graph_panels
    from protocol_views import SequencingReadout, SourceRead, assemble_page, deposited_read_layouts
    g=protocol_graph()
    plan = g.sequencing['loaded_pkis_library']
    readout = SequencingReadout(
        'loaded_pkis_library',
        caption='INFERRED — PKIS reporter library with Read 1 and Index 1 contacts',
        note='This is the PKIS screen preparation. The PKIS tables assign the drawn reporter '
             'to Actin and the inline barcode to well 151. The plate index is an unassigned '
             'member of the printed six-base adapter family. Both primer contacts are inferred '
             'from the Data 3 adapter sequences and standard Illumina chemistry.',
        reads=(SourceRead('Read 1', '64 bases stored in the archive',
                          'Spacer, 15-base reporter UMI, 10-base antibody barcode, shared anchor and '
                          '10-base inline well barcode. The parser finds the anchor, then counts '
                          'distinct UMIs per antibody and well.', 'extract'),
               SourceRead('Index 1 (i7)', 'not reported',
                          'Six-base plate index added in the second PCR; bcl2fastq separates '
                          'plates before the anchor-based parsing.', 'demultiplex')),
    )
    def inventory(x):
        sc=Scene();sc.strand('oligo',x.segments,label=x.name);return sc.rows()
    return assemble_page(g, (head(TITLE),
        '<main class="wrap" data-protocol-complete="true"><h1>ID-seq</h1>'
        '<p>Antibodies carry cleavable double-stranded DNA reporters with a UMI and an '
        'antibody barcode. After staining, DTT releases the reporters from each well. A first '
        'PCR adds an inline well barcode, and a second PCR on the pooled plate adds the '
        'plate index and the P7 end for single-read sequencing.</p>'
        '<p><a href="https://doi.org/10.1038/s41467-018-04761-0">van Buggenum et al. (2018)</a> · '
        '<a href="01_id_seq.html">Research note</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('INFERRED regions: the producer duplex, released linker ends, both PCR products '
             'and the primer contacts are reconstructed from the FLD0001, FLD0151 and plate 25 '
             'Data 3 examples and the cited 2016 conjugation chemistry.'),
        '<h2>From the antibody reporter to the indexed library</h2>',
        protocol_graph_panels(g, cls='long', collapse_precursors=True,
                              first_view=(('a_barcoded', 'a_released'),
                                          ('loaded_pkis_library', 'a_barcoded'))),
        readout,
        '<details><summary>Archive read records and inline field positions</summary>',
        info(plan.limitation), deposited_read_layouts(plan),
        info('The published parser finds the shared anchor, then extracts the 15-base UMI '
             'and 10-base antibody barcode before it and the 10-base well code after it. '
             'With this example’s single-base spacer, the inferred Read 1 cycles are '
             '2–16, 17–26 and 47–56. Other spacer lengths shift those positions.'),
        '</details>',
        '<details><summary>Primer contacts on the example reporter and PCR products</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<details><summary>Source component examples</summary>',
        info(LIMIT),
        panel(production_binding_reference().rows(), caption='Published production-template reference contact'),
        panel(inventory(production_template()), caption='Published FLD0001 production-template component'),
        panel(inventory(well_primer()), caption='Published FLD0151 well primer in source-field orientation'),
        '</details></main>'), collapse_detail_views=True)

def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Publishable graph',g.publishable,True)
    c('Completion marker present','data-protocol-complete="true"' in render_page(),True)
    c('Well barcoding uses actualrelease-stock allocation',g.steps['a_well_pcr'].inputs[0].material,'a_pcr_input')
    c('Perplate pooling follows both independent wellPCRs',[i.material for i in g.steps['plate_pool'].inputs],['a_barcoded','b_barcoded'])
    c('Digest debris remains through heat inactivation',g.steps['exo_inactivation'].inputs[0].material,'digested')
    p=sources_root()/Path(__file__).resolve().parents[1].name/WORKBOOK
    if p.exists():
        source=''.join(p.read_text().split())
        for x in (production_template(),well_primer(),plate_primer()):c('Published Data3 transcription '+x.name,x.top() in source,True)
        c('Published forward transcription',FORWARD in source,True)
    else:c.skip('Published Data3 transcriptions','External original unavailable')
    production_binding_reference()
    c('Released reporter keeps both inferred 3′ linker ends',
      [g.materials['a_released'].state.strands[k].mod3 for k in ('top','bottom')],[RELEASED_END]*2)
    c('Index 1 lands on the plate adapter beside the plate index',
      sp.locate(g.sequencing['loaded_pkis_library'].library, sp.TRUSEQ['I1']).reads_from.rstrip("'"),
      'source plate25 index in primer orientation')
    c('The PKIS example checks both primer contacts on the selected release aliquot',
      [(contact.primer_id, contact.anneal_nt) for contact in g.steps['a_well_pcr'].geometry.contacts],
      [('forward', len(FORWARD)), ('a_well_primer', len(PRODUCTION_REVERSE))])
    c('The displayed PKIS library carries an unassigned plate index',
      [part.top for part in g.materials['loaded_pkis_library'].state.strands['top'].segs
       if part.feature and part.feature.id == 'idseq.plate'],
      ['N' * len(PLATE_PRIMER_INDEX)])
    c('Actual plate index remains unassigned',[x.top for x in g.materials['plate_reverse'].state if x.feature],['N'*len(PLATE_PRIMER_INDEX)])
    c('ReleaseDNA is physically produced',g.producer_of('a_released').id,'a_release')
    c('Collected DNA and residual cells stay distinct',g.terminals['a_cell_residual'].disposition,Disposition.UNRESOLVED)
    candidate = reference_barcoding()[-1]
    c('Conditional read traverses the UMI, antibody and well fields with a one-base spacer',
      [(span.feature.id, span.cycle_start, span.cycle_end)
       for span in sp.feature_spans(candidate, (sp.TRUSEQ['R1'],), {'Read 1':64})],
      [('idseq.umi', 2, 16), ('idseq.antibody', 17, 26), ('idseq.well', 47, 56)])
    c.report(exit_on_fail=True)
