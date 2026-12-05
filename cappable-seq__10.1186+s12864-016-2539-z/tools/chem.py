"""Protocol-owned source-qualified partial chemistry. No public schematic endpoint."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Scene, Segment
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SequencingPlan, Terminal, Disposition
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry

def scene(name, text):
    sc = Scene(); sc.strand(name, [Segment(name, text, placeholder=True)]); return sc

def op(g, key, x, label, kind=S.MAGIC, *, reagent='Source mixture; internal chemistry unassembled', product=None, structural=(), state=None, source=None):
    catalyst = kind in {S.DIGESTION, S.END_REPAIR, S.EXTENSION, S.TAILING, S.REVERSE_TRANSCRIPTION, S.PCR, S.LIGATION, S.DEPHOSPHORYLATION, S.PHOSPHORYLATION}
    stock = g.input(key + '_reagent', reagent, K.CATALYST if catalyst else K.CONDITION)
    inputs = [(x, R.TEMPLATE), (stock, R.CATALYST if catalyst else R.CONDITION)]
    inputs.extend((a, R.STRUCTURAL) for a in structural)
    kwargs = {'source': source} if source else {}
    if kind == S.MAGIC:
        kwargs['reason'] = 'Source operation established; exact molecular transition/kit internals unassembled. No accepted absence claim.'
    if kind == S.PCR:
        kwargs['geometry'] = PCRGeometry.unavailable(x.state, reason='The conditional first-strand preparation is the PCR input. Historical primer contacts and whole amplicon geometry remain open.')
        if len(structural) < 2:
            for arm in ('f', 'r'):
                inputs.append((g.input(key + '_' + arm, 'Source PCR primer; exact identity/landing unassembled', K.OLIGO, state=scene(key + '_' + arm, '[source primer]')), R.STRUCTURAL))
    if kind == S.REVERSE_TRANSCRIPTION and not structural:
        inputs.append((g.input(key + '_primer', 'Source RT primer; geometry unassembled', K.OLIGO, state=scene(key + '_primer', '[source RT primer]')), R.STRUCTURAL))
    if kind == S.LIGATION:
        kwargs['geometry'] = AdapterLigationGeometry('unavailable', 'unavailable', (scene(key + '_ends', '[source ligation; complete substrate/end geometry unassembled]'),), 'This incomplete model does not claim publication absence.')
        if not structural:
            inputs.append((g.input(key + '_adapter', 'Source ligating adapter; full geometry unassembled', K.ADAPTER, state=scene(key + '_adapter', '[source adapter]')), R.STRUCTURAL))
    y = g.product(key + '_product', product or label + '; physical companions retained until separation', K.MOLECULAR,
                  state=state, source=source, inferred=bool(source))
    g.react(key, label, kind, inputs, (y,), **kwargs); return y

def clean(g, key, x, label):
    condition = g.input(key + '_condition', label, K.CONDITION)
    kept = g.product(key + '_kept', 'Source physically recovered fraction; carryover/yield unquantified', K.MOLECULAR)
    waste = g.product(key + '_waste', 'Actual separated cleanup fractions; no perfect classification assumed', K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (kept, waste))
    g.discard(waste, 'Actual physical separation rather than computational removal.'); return kept

def qc(g, key, x, label):
    kept = g.product(key + '_kept', 'Source retained preparation', K.MOLECULAR)
    assay = g.product(key + '_aliquot', 'Separate analytical aliquot; no return to library assumed', K.QC)
    g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (kept, assay))
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Source analytical aliquot.')); return kept

def aliquot(g,key,x,label):
    take=g.product(key+'_used',label,K.MOLECULAR);rest=g.product(key+'_rest','Physical unused remainder; no downstream assignment',K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(take,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Retained outside selected path; not computationally discarded.'));return take

def finish(g, x):
    lib=g.product('library','Source physical sequencing preparation; complete molecular endpoints unassembled',K.LIBRARY)
    g.react('interface','Sequencing interface',S.GENERIC,((x,R.TEMPLATE),),(lib,),changes_molecule=False)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1',),
        read_lengths={'Read 1': 100},
        read_uses={'Read 1': 'Transcript 5′ end identified from the most 5′ mappable coordinate'},
        limitation='Published E. coli MG1655 MiSeq v3 single-end acquisition. '
                   'Historical primer sites and index acquisition remain unassigned.',
    ))
    g.add_source_item(SourceItem('pending','Complete oligos, endpoints and linked chemistry originals remain unreviewed','Positive selected preparation only; not an absence audit.'));return g

SOURCE='Published PMC4782308 Methods150–190 and Supplementary Note A opening; selected E.coli route only.'
def rna_end(name, modification):
    view = Scene()
    view.strand(name, [Segment("RNA body", "[RNA]", placeholder=True)],
                mod5=modification)
    return view


def cap_rna(g, rna):
    donor = g.input("cap_donor", "3′-desthiobiotin-TEG-GTP", K.MOLECULAR)
    catalyst = g.input("cap_enzyme", "Vaccinia capping enzyme", K.CATALYST)
    buffer = g.input("cap_buffer", "VCE buffer with S-adenosyl methionine", K.CONDITION)
    capped = g.product(
        "cap_product", "Tagged RNA classes plus unreacted RNA and reagent companions",
        K.MOLECULAR, state=rna_end("Representative labeled RNA", "desthiobiotin cap"),
    )
    g.react("cap", "Label reactive 5′ di- and triphosphorylated RNA",
            S.CHEMICAL_CONVERSION, ((rna, R.TEMPLATE), (donor, R.STRUCTURAL),
                                    (catalyst, R.CATALYST), (buffer, R.CONDITION)),
            (capped,))
    return capped


def remove_cap(g, rna):
    enzyme = g.input("rpph_reagent", "RppH", K.CATALYST)
    buffer = g.input("rpph_buffer", "ThermoPol buffer", K.CONDITION)
    decapped = g.product(
        "rpph_product", "RNA reaction mixture with representative decapped class",
        K.MOLECULAR, state=rna_end("Representative decapped RNA", "monophosphate"),
    )
    g.react("rpph", "Remove the introduced tag-bearing cap", S.DIGESTION,
            ((rna, R.TEMPLATE), (enzyme, R.CATALYST), (buffer, R.CONDITION)),
            (decapped,))
    edta = g.input("rpph_edta", "EDTA", K.CONDITION)
    quenched = g.product("rpph_quenched", "Quenched RNA reaction mixture", K.MOLECULAR,
                        state=decapped.state)
    g.react("rpph_stop", "Stop RppH reaction with EDTA and heat", S.QUENCHING,
            ((decapped, R.TEMPLATE), (edta, R.CONDITION)), (quenched,))
    return quenched


def capture(g,key,x):
    stock = g.input(key + '_stock', 'Hydrophilic streptavidin magnetic beads', K.MOLECULAR)
    washed = clean(g, key + '_prep_b', stock, 'Wash bead stock twice with low-salt buffer B')
    washed = clean(g, key + '_prep_a', washed, 'Wash bead stock twice with high-salt buffer A')
    buffer_a = g.input(key + '_resuspension', 'Buffer A', K.CONDITION)
    beads = g.product(key + '_beads', 'Prepared bead suspension, 30 µL aliquot', K.SELECTION)
    g.react(key + '_prepare', 'Resuspend beads in buffer A at their original concentration',
            S.GENERIC, ((washed, R.TEMPLATE), (buffer_a, R.CONDITION)), (beads,),
            changes_molecule=False)
    kept = g.product(key + '_bound', 'Desthiobiotin-cap-associated RNA on beads', K.MOLECULAR)
    unbound = g.product(key + '_unbound', 'Physical nonretained fraction', K.WASTE)
    g.react(key, 'Capture RNA on streptavidin beads for 20 min at room temperature',
            S.AFFINITY_CAPTURE, ((x, R.TEMPLATE), (beads, R.SELECTION)), (kept, unbound))
    g.discard(unbound, 'Separated capture supernatant.')
    kept = clean(g, key + '_wash_a', kept, 'Wash captured beads twice with buffer A')
    kept = clean(g, key + '_wash', kept, 'Wash captured beads twice with buffer B')
    competitor = g.input(key + '_biotin', 'Free biotin competitor, 1 mM', K.MOLECULAR)
    buffer_b = g.input(key + '_elution_buffer', '30 µL buffer B', K.CONDITION)
    eluate = g.product(key + '_elute_kept', 'Recovered RNA eluate', K.MOLECULAR)
    residue = g.product(key + '_elute_waste', 'Bead residue separated from eluate', K.WASTE)
    g.react(key + '_elute', 'Competitively elute RNA for 20 min at room temperature', S.EXTRACTION,
            ((kept, R.TEMPLATE), (competitor, R.STRUCTURAL), (buffer_b, R.CONDITION)),
            (eluate, residue))
    g.discard(residue, 'Excluded from the recovered RNA preparation.')
    return eluate

def protocol_graph_for(enriched=True):
    g=ProtocolGraph('Cappable-seq enriched'if enriched else'Cappable-seq independent unenriched control',authority=SOURCE,representation='published_instance')
    x=g.input('rna','3ug E.coli totalRNA after FastRNABlue/DNaseI/Megaclear; includes diverse5primeendclasses',K.MOLECULAR,primary=True)
    x=qc(g,'rin',x,'Separate Bioanalyzer integrity assay; sourceRIN9')
    x=cap_rna(g,x)
    x=clean(g,'cap_clean',x,'Zymo RNA CleanConcentrator5 >=200nt,4washes;100ul lowTE eluate')
    x=op(g,'fragment',x,'100ulRNA+2.5ul10xPNKbuffer;94C5min',S.THERMAL_TREATMENT,reagent='Source thermal fragmentation buffer; not nuclease stock',product='Fragmented RNA with tagged original5primeends and newlygeneratedRNAends plus companions; fullenddistributionunassembled')
    x=clean(g,'fragment_clean',x,'180ul AMPure+420ulEtOH;2x80percentwash;100ul eluate')
    x=aliquot(g,'pnk_input',x,'75ul of100ul fragmented RNA for PNK;25ul remainder')
    x=op(g,'pnk',x,'75ulRNA+8.2ul10xbuffer+4ul ATP-free T4PNK;15min; temperatureunassigned',S.DEPHOSPHORYLATION,reagent='ATP-free T4PNK prepared by dialysis; no ATP-driven5primekinase assigned',product='Source3prime-phosphatase-treatedRNA mixture; unreacted/carryover retained')
    if enriched:
        x=aliquot(g,'capture_input',x,'50ul of PNK mixture to firstcapture; remainder unassigned')
        x=capture(g,'capture1',x)
        x=clean(g,'capture1_clean',x,'AMPure1.8x plus ethanol1.5x resultingmix;2x80percentwash;60ul eluate')
        x=aliquot(g,'capture2_input',x,'30ul of60ul firstcapture eluate tosecondcapture;30ul remainder')
        x=capture(g,'capture2',x)
        x=clean(g,'capture2_clean',x,'AMPure recovery;30ul lowTE eluate')
    else:
        x=op(g,'control_workup',x,'Independent control omits streptavidin capture; intermediate physical allocation/workup not reconstructed',reagent='Published control sameconditions except streptavidincapture omitted; no invented enriched-route aliquots',product='Unenriched physical control RNA for source downstream RppH; workup volumes unassembled')
    x=remove_cap(g,x)
    x=clean(g,'rpph_clean',x,'AMPure recovery to20ul')
    kit_reference = ('NEB E7300/E7330 manual, version 3.0 (November 2015), pp. 5–7. '
                     'Conditional reference for the named kit family; exact study revision unassigned.')
    ra3 = g.input('kit_adapter_3', 'NEBNext 3′ SR adapter class', K.ADAPTER)
    x = op(g, 'kit_ligate_3', x, 'INFERRED — attach the 3′ adapter', S.LIGATION,
           reagent='3′ adapter ligation mix in the historical kit reference',
           structural=(ra3,), source=kit_reference,
           state=scene('3′ adapted RNA', '[RNA with 3′ adapter; exact junction unassigned]'))
    rt_primer = g.input('kit_rt_primer', 'NEBNext small-RNA RT primer class', K.OLIGO)
    x = op(g, 'kit_prime', x, 'INFERRED — hybridize the RT primer', S.HYBRIDIZATION,
           reagent='Kit reference annealing conditions', structural=(rt_primer,),
           state=x.state, source=kit_reference)
    ra5 = g.input('kit_adapter_5', 'NEBNext 5′ SR adapter class', K.ADAPTER)
    x = op(g, 'kit_ligate_5', x, 'INFERRED — attach the 5′ adapter', S.LIGATION,
           reagent='5′ adapter ligation mix in the historical kit reference',
           structural=(ra5,), source=kit_reference,
           state=scene('dual-adapted RNA', '[RNA with 5′ and 3′ adapter regions]'))
    x = op(g, 'kit_rt', x, 'INFERRED — copy adapter-bearing RNA into first-strand cDNA',
           S.REVERSE_TRANSCRIPTION, reagent='Reverse transcriptase in the historical kit reference',
           structural=(rt_primer,), source=kit_reference,
           state=scene('first-strand cDNA', '[single-stranded cDNA with adapter-derived regions]'))
    forward = g.input('pcr_forward', 'Kit universal PCR primer class', K.OLIGO)
    reverse = g.input('pcr_reverse', 'Kit index PCR primer class; study member unassigned', K.OLIGO)
    x = op(g, 'pcr', x, 'Amplify the Cappable-seq library for 15 cycles', S.PCR,
           reagent='Source kit PCR mix; exact formulation unassigned', structural=(forward, reverse))
    return finish(g, x)
def protocol_graph():return protocol_graph_for()
def selftest():
    from checks import Check
    c=Check();a=protocol_graph();b=protocol_graph_for(False)
    c('PNK actual75ul aliquot',a.steps['pnk'].inputs[0].material,'pnk_input_used')
    c('First capture actual50ul aliquot',a.steps['capture1'].inputs[0].material,'capture_input_used')
    c('Second capture actual halfeluate',a.steps['capture2'].inputs[0].material,'capture2_input_used')
    c('Capturewashes precede elution',a.steps['capture1_elute'].inputs[0].material,'capture1_wash_kept')
    c('RppH followssecondelution recovery',a.steps['rpph'].inputs[0].material,'capture2_clean_kept')
    c('Control avoids capture',any(k.startswith('capture')for k in b.steps),False)
    c('Control avoids enrichedaliquotinheritance','capture_input'in b.steps,False)
    c('UnusedRNA notidealizedaway',a.terminals['pnk_input_rest'].disposition,Disposition.UNRESOLVED)
    c('Unbound fraction physicallydiscarded',a.terminals['capture1_unbound'].disposition,Disposition.DISCARD)
    c('Kit gaps prevent public endpoint',bool(a.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
