"""Source-owned Nano-tRNAseq padding/RNA002 preparation with source-qualified public views."""
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'lib'))
from chemdraw import Row, Scene, Segment, complement_segments, revcomp, MolecularState, Workflow, workflow_panel
from protocol_model import role
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, Terminal, Disposition, SequencingPlan, SourceItem, SourceCoverage)

AUTHORITY = ('Published PMC10791586 Methods202/206, Results87 and actualFig1bPDFp3; '
             'published MOESM3 TableS25 original sheet25 B4:B9. Two originals, no newer kit inheritance.')
RAW = {
    'rna5': 'rCrCrUrArArGrArGrCrArArGrArArGrArArGrCrCrUrGrGrN',
    'rna3': '/5Phos/rGrGrCrUrUrCrUrUrCrUrUrGrCrUrCrUrUrArGrGrArArArArArArArArArAAAA',
    'rta_a': '/5Phos/GGCTTCTTCTTGCTCTTAGGTAGTAGGTTC',
    'rta_b': 'GAGGCGAGCGGTCAATTTTCCTAAGAGCAAGAAGAAGCCTTTTTTTTTT',
}
COMPARATORS = {
    'rna_only_3': '/5Phos/rGrGrCrUrUrCrUrUrCrUrUrGrCrUrCrUrUrArGrGrArArArArArArArArArA',
    'rt_test': '/5Phos/ACTTGCCTGTCGCTCTATCTTCTTTTTTTTTTTTTTTTTTTTVN',
}


def residues(raw):
    """Keep r-prefix sugar identity; an rA followed by AAAA means one RNA plus three DNA."""
    text = raw.removeprefix('/5Phos/')
    tokens = re.findall(r'r[ACGUN]|[ACGTNV]', text)
    if ''.join(tokens) != text:
        raise ValueError('Unrepresented source oligo notation')
    return tuple(('RNA', t[1]) if t.startswith('r') else ('DNA', t) for t in tokens)


def bases(which):
    return ''.join(base.replace('U', 'T') for sugar, base in residues(RAW[which]))


def sugar_count(which, sugar):
    return sum(s == sugar for s, base in residues(RAW[which]))


def descriptor(which):
    return {'source_modified_ordering': RAW[which], 'residues': residues(RAW[which]),
            'five_prime': 'P' if RAW[which].startswith('/5Phos/') else 'unassigned',
            'scope': 'Source oligo chemistry only; exact occupied joining product is unassembled.'}


def oligo_scene(which):
    sc = Scene()
    parts = []
    for i, (sugar, base) in enumerate(residues(RAW[which])):
        if parts and parts[-1][0] == sugar:
            parts[-1][1] += base.replace('U', 'T')
        else:
            parts.append([sugar, base.replace('U', 'T')])
    sc.strand('oligo', [Segment(sugar + ' block ' + str(i), seq,
                              note='Source ' + sugar + ' sugar; T displays source U when RNA; RNA5 terminal N is source RNA discriminator-binding class, not UMI.')
                        for i, (sugar, seq) in enumerate(parts)],
              mod5='P' if RAW[which].startswith('/5Phos/') else '')
    return sc


def padding_scene():
    """Compute the published adapter duplex; no complete tRNA or sealed product supplied."""
    a, b = bases('rna5'), bases('rna3')
    # Source Figure1b shows the 5' ends of the adapters paired. Determine that core.
    candidates = [n for n in range(1, min(len(a), len(b)) + 1)
                  if a[:n] == revcomp(b[:n])]
    if not candidates:
        raise ValueError('Published padding oligos lack their proposed paired core')
    n = max(candidates)
    sc = Scene()
    sc.strand('RNA5', [Segment('paired RNA5 core', a[:n], note='RNA sugar'),
                        Segment('NCCA binding arm', a[n:],
                                note='Source mature-tRNA/discriminator binding class; not a UMI')])
    # The RNA:DNA boundary comes from the full modified ordering, not the drawing.
    rna_count = sum(sugar == 'RNA' for sugar, base in residues(RAW['rna3']))
    sc.anneal('RNA3', [Segment('paired RNA3 core', b[:n], note='RNA sugar'),
                        Segment('RNA A tail', b[n:rna_count], note='RNA sugar'),
                        Segment('DNA A tail', b[rna_count:], note='DNA sugar')], mod5='P',
              to='RNA5', pair=('paired RNA3 core', 'paired RNA5 core'))
    sc.ligation_end('RNA3', 'paired RNA3 core', kind='splinted', polarity='5-prime',
                    text='Source 5P RNA donor; complete tRNA acceptor geometry unassembled')
    return sc


def rta_scene():
    a, b = bases('rta_a'), bases('rta_b')
    # Locate the longest exact antiparallel core once, retaining both complete strands.
    candidates = [(n, j) for n in range(1, len(a) + 1)
                  for j in range(len(b) - n + 1) if a[:n] == revcomp(b[j:j+n])]
    n, j = max(candidates)
    sc = Scene()
    sc.strand('RTA A', [Segment('RTA A core', a[:n]), Segment('RTA A tail', a[n:])], mod5='P')
    # Fig1b shows the divergent RTA arms. They are not an additional paired stem.
    sc.anneal('RTA B', [Segment('RTA B 5 arm', b[:j], note='Unpaired Y arm in source Fig1b'),
                        Segment('RTA B core', b[j:j+n]), Segment('RTA B T tail', b[j+n:])],
              to='RTA A', pair=('RTA B core', 'RTA A core'), unpaired=('RTA B 5 arm',))
    sc.ligation_end('RTA A', 'RTA A core', kind='splinted', polarity='5-prime',
                    text='Known source RTA-A 5P donor; RNA polyA register unassembled')
    return sc


def rta_core_scene():
    """A cropped paired-stem view; plain-text duplexes cannot show divergent Y arms."""
    full = rta_scene()
    a = next(s.top for s in full.strands['RTA A'].segs if s.name == 'RTA A core')
    b = next(s.top for s in full.strands['RTA B'].segs if s.name == 'RTA B core')
    sc = Scene()
    sc.strand('A stem fragment', [Segment('A paired stem', a, note='Cropped fragment, tail omitted')])
    sc.anneal('B stem fragment', [Segment('B paired stem', b, note='Internal fragment, both tails omitted')],
              to='A stem fragment', pair=('B paired stem', 'A paired stem'))
    return sc


def native_rta_contact(*, copied=False, motor=False, paired=True, retained=None, motor_stock=None):
    """Show the nick-adjacent RTA register for one productive padded tRNA."""
    rta = rta_scene()
    rta_a = rta.strands["RTA A"].segs
    rta_b = rta.strands["RTA B"].segs
    paired_length = len(rta_b[-1].top)
    padding = bases("rna3")
    sugar_boundary = sugar_count("rna3", "RNA")
    pairing_start = len(padding) - paired_length
    upstream = [
        Segment("5′ RNA padding", bases("rna5"), inferred=True,
                note="Terminal N is a binding discriminator"),
        role("native mature tRNA with NCCA end", inferred=True),
        Segment("RNA3 upstream padding", padding[:pairing_start], inferred=True,
                note="RNA sugar"),
    ]
    tail = [
        Segment("paired RNA adenosines", padding[pairing_start:sugar_boundary],
                inferred=True, note="RNA sugar"),
        Segment("paired terminal DNA adenosines", padding[sugar_boundary:],
                inferred=True, note="DNA sugar"),
    ]
    sc = Scene()
    covalent_strand = ([*upstream, *tail, *rta_a] if retained is None
                       else list(retained.strands["padded RNA"].segs))
    if motor:
        stock = motor_stock if motor_stock is not None else rmx_stock_scene()
        motor_parts = stock.strands["RNA002 RMX"].segs
        covalent_strand.extend(motor_parts)
    sc.strand("padded RNA", covalent_strand, mod3="" if motor else "OH",
              label="inferred covalent continuation from padded tRNA into RTA A")
    complement = complement_segments(upstream) if copied else []
    if paired:
        sc.anneal("RTA B", [*rta_b, *complement], to="padded RNA",
                  pair=("RTA B core", "RTA A core"),
                  unpaired=("RTA B 5 arm", *(part.name for part in complement if part.is_role_token())),
                  label="RTA B with illustrative complete protective cDNA" if copied else
                        "RTA B 3′ end positioned to prime RT")
    else:
        cdna_parts = ([*rta_b, *complement] if retained is None
                      else retained.strands["RTA B"].segs)
        sc.strand("RTA B", cdna_parts,
                  label="Protective cDNA lineage; pairing and recovery unassigned")
    sc.junction("padded RNA", tail[-1].name, rta_a[0].name, "inferred nick seal")
    if copied:
        sc.junction("RTA B", "RTA B T tail", complement[0].name,
                    "inferred start of protective copy")
        sc.note("RTA B", "A full-length path is illustrative. Actual cDNA can truncate, "
                         "particularly at modified bases.")
    else:
        sc.arrow("RTA B", "Extend toward the tRNA 5′ end")
    if motor:
        sc.junction("padded RNA", rta_a[-1].name, motor_parts[0].name,
                    "INFERRED — RTA A 3′ end to RMX donor 5′ end")
        sc.strand("RMX opposing arm", stock.strands["RMX opposing arm"].segs,
                  label="Separate arm from Figure 1b")
        sc.note("padded RNA", "RMX pairing and motor structure remain open.")
    elif copied:
        sc.ligation_end("padded RNA", rta_a[-1].name, kind="single-strand", polarity="3-prime",
                        owner="substrate", text="INFERRED — RTA A 3′-OH acceptor in Figure 1b")
    return sc


def protocol_graph():
    g = ProtocolGraph('Nano-tRNAseq selected commercial total yeast tRNA branch',
                      authority=AUTHORITY, representation='published_instance')
    x = g.input('trna', 'Source commercial S.cerevisiae total tRNA AM7119; native heterogeneous molecules',
                K.MOLECULAR, primary=True)

    def inp(key, label, kind=K.CONDITION, role=R.CONDITION):
        return g.input(key, label, kind), role

    def op(key, label, ports=(), product='Source mixture; occupied molecules, yields and off-products unassembled',
           kind=S.MAGIC, state=None, **kw):
        nonlocal x
        y = g.product(key + '_product', product, K.MOLECULAR, state=state)
        if kind == S.MAGIC:
            kw.setdefault('reason', 'Positive source operation; whole molecules and joining/product geometry unassembled.')
        if kind == S.GENERIC:
            kw['changes_molecule'] = False
        g.react(key, label, kind, ((x, R.TEMPLATE),) + tuple(ports), (y,), **kw)
        x = y

    def clean(key, label, *, recovered_state=None):
        nonlocal x
        kept = g.product(key + '_kept', 'Actual retained production fraction', K.MOLECULAR, state=recovered_state)
        waste = g.product(key + '_waste', 'Actual discarded workup/wash fractions', K.WASTE)
        g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), inp(key + '_conditions', label)), (kept, waste))
        g.discard(waste, 'Source physical workup; no perfect specificity or yield claimed')
        x = kept

    def oligo(key):
        return g.input(key, 'Source TableS25 ' + key, K.OLIGO,
                       state=oligo_scene(key), chemical_state=descriptor(key))

    op('deacylate', 'Source 10ul tRNA water /95ul100mMTris9;37C30min',
       (inp('deacylation_buffer', 'Actual100mMTris9/37C30min'),),
       kind=S.CHEMICAL_CONVERSION, product='Deacylated native tRNA class plus possible remaining charged/off-products; no selected genome sequence')
    deacylated = Scene()
    deacylated.strand("native tRNA", (role("Native mature tRNA and NCCA terminus"),),
                       mod3="OH", label="Selected deacylated tRNA")
    clean('deacylation_cleanup', 'Source ZymoR1016 retain>=17nt;1.3xethanol after RNAprepBuffer',
          recovered_state=deacylated)
    profile_input = g.product('deacylation_qc_used', 'Deacylated tRNA aliquot for TapeStation', K.QC)
    retained = g.product('deacylation_qc_rest', 'Deacylated tRNA retained for padding', K.MOLECULAR,
                         state=x.state)
    g.react('deacylation_qc', 'Reserve a separate RNA HS ScreenTape aliquot', S.SPLIT,
            ((x, R.TEMPLATE),), (profile_input, retained), changes_molecule=False)
    profile = g.product('deacylation_qc_assayed', 'Assayed deacylated tRNA aliquot', K.QC)
    station = inp('deacylation_tapestation', 'Agilent 4200 TapeStation RNA HS ScreenTape')
    g.react('measure_deacylation_profile', 'Confirm the recovered tRNA size profile',
            S.GENERIC, ((profile_input, R.TEMPLATE), station), (profile,), changes_molecule=False)
    g.mark_terminal(Terminal(profile.id, Disposition.QC,
                             'The assayed material is separate from RNA retained for padding.'))
    x = retained
    p5, p3 = oligo('rna5'), oligo('rna3')
    pad = g.product('padding_stock', 'Actual preannealed RNA padding stock; unbound species unassigned',
                    K.ADAPTER, state=padding_scene(), chemical_state={'oligos': [descriptor('rna5'), descriptor('rna3')]})
    g.react('padding_anneal', 'Source1:1/50ngul;Tris7.5/NaCl/RNasin;75C15s→25C at.1C/s', S.HYBRIDIZATION,
            ((p5, R.TEMPLATE), (p3, R.STRUCTURAL),
             inp('padding_conditions', '10mMTris7.5/50mMNaCl; prepared stock allocation unassigned'),
             inp('padding_anneal_rnasin','Actual1ul RNasin protein contribution to padding annealing',K.MOLECULAR,R.STRUCTURAL)), (pad,))
    pad_used = g.product('padding_used', 'Actual padding contribution, tRNA:padding1.2:1 using source90nt average', K.ADAPTER, state=pad.state, chemical_state={'oligos':[descriptor('rna5'),descriptor('rna3')]})
    pad_rest = g.product('padding_rest', 'Unused prepared padding stock', K.ADAPTER, state=pad.state, chemical_state={'oligos':[descriptor('rna5'),descriptor('rna3')]})
    g.react('padding_allocation', 'Take actual padding contribution; stock total/remainder unassigned', S.SPLIT,
            ((pad, R.TEMPLATE),), (pad_used, pad_rest))
    g.mark_terminal(Terminal(pad_rest.id, Disposition.UNRESOLVED, 'Unused adapter stock; fate unassigned'))
    padded = Scene()
    padded_parts = [
        Segment("5′ RNA padding", bases("rna5"), inferred=True,
                note="Representative terminal N is unresolved"),
        role("native mature tRNA with NCCA end", inferred=True),
        Segment("3′ RNA:DNA padding", bases("rna3"), inferred=True,
                note="RNA proximal segment and terminal DNA adenosines"),
    ]
    padded.strand("padded RNA", padded_parts,
                  label="Inferred productive padding class; local seals remain unresolved")
    op('padding_ligate', 'Source50ul/20percentPEG8000/1xRnl2buffer/4ul6mgmlRnl2/1ulRNasin;RT2h',
       ((pad_used, R.STRUCTURAL), inp('rnl2', 'Actual4ul6mgml in-houseT4RNAligase2', K.CATALYST, R.CATALYST),
        inp('rnl2_conditions', 'Actual20percent PEG8000/1xRnl2buffer; stock packaging unassigned'),
        inp('padding_ligation_rnasin','Actual fresh1ul RNasin protein contribution to padding ligation',K.MOLECULAR,R.STRUCTURAL)),
       kind=S.LIGATION, state=padded,
       product='Source dual-end padded native tRNA class plus free/partly ligated/off-products; whole junctions unassembled',
       geometry=AdapterLigationGeometry.known('splinted', x.state, pad_used.state,
                  statement='Known adapter duplex and RNA3 5P donor. RNA5 5end and whole occupied tRNA ends/junctions not established by this local view.'))
    clean('padding_cleanup', 'Source2xRNACleanXP/RT15min/70percentEtOH; water elution10min',
          recovered_state=x.state)
    qc_sample = g.product('padded_qc_used', 'Padded tRNA aliquot for Qubit RNA HS', K.QC, state=x.state)
    prep_stock = g.product('padded_qc_rest', 'Padded tRNA retained for adapter ligation',
                           K.MOLECULAR, state=x.state)
    g.react('padded_qc', 'Withdraw an aliquot for concentration measurement', S.SPLIT,
            ((x, R.TEMPLATE),), (qc_sample, prep_stock), changes_molecule=False)
    qubit = inp('padded_qubit_assay', 'RNA HS Qubit fluorometric quantification')
    concentration = g.product('padded_concentration', 'Measured padded tRNA concentration', K.CONDITION)
    used_qc = g.product('padded_qc_completed', 'Assayed padded tRNA aliquot', K.QC)
    g.react('measure_padded_concentration', 'Measure padded tRNA concentration', S.GENERIC,
            ((qc_sample, R.TEMPLATE), qubit), (used_qc, concentration), changes_molecule=False)
    g.mark_terminal(Terminal(used_qc.id, Disposition.QC, 'Allocated to the RNA HS assay.'))
    ligation_input = g.product('padded_input_used', '200 ng padded tRNA for RTA ligation',
                               K.MOLECULAR, state=x.state)
    leftover = g.product('padded_input_rest', 'Untransferred padded tRNA', K.MOLECULAR, state=x.state)
    g.react('padded_input', 'Allocate 200 ng from the retained stock using the measured concentration',
            S.SAMPLING, ((prep_stock, R.TEMPLATE), (concentration, R.CONDITION)),
            (ligation_input, leftover), changes_molecule=False)
    g.mark_terminal(Terminal(leftover.id, Disposition.UNRESOLVED, 'The untransferred stock fate is unassigned.'))
    x = ligation_input
    a, b = oligo('rta_a'), oligo('rta_b')
    rta = g.product('rta_stock', 'Source preannealed RTA A/B; free components unassigned', K.ADAPTER, state=rta_scene())
    g.react('rta_anneal', 'RTA A/B annealed as padding recipe; no RNA004 substitution', S.HYBRIDIZATION,
            ((a, R.TEMPLATE), (b, R.STRUCTURAL), inp('rta_conditions', 'Source same annealing conditions; amounts unassigned')), (rta,))
    ru = g.product('rta_used', 'Actual8.6pmol RTA to source~4.3pmol/200ng RNA', K.ADAPTER, state=rta.state, chemical_state={'oligos':[descriptor('rta_a'),descriptor('rta_b')]})
    rr = g.product('rta_rest', 'Unused preannealed RTA stock', K.ADAPTER, state=rta.state, chemical_state={'oligos':[descriptor('rta_a'),descriptor('rta_b')]})
    g.react('rta_allocation', 'ActualRNA:RTA1:2 contribution; unused prepared stock separate', S.SPLIT,
            ((rta, R.TEMPLATE),), (ru, rr))
    g.mark_terminal(Terminal(rr.id, Disposition.UNRESOLVED, 'Unused RTA stock; amount/fate unassigned'))
    op('rta_ligate', 'INFERRED nick seal — ligate RTA in 15 µl (room temperature 30 min)',
       ((ru, R.STRUCTURAL), inp('rta_ligase', 'Actual fresh1.5ulT4DNA ligase M0202M', K.CATALYST, R.CATALYST),
        inp('rta_buffer', 'Actual1x QuickLigation buffer'),
        inp('rta_ligation_rnasin','Actual fresh0.5ul RNasin protein contribution to RTA ligation',K.MOLECULAR,R.STRUCTURAL)),
       product='RTA joined to padded native RNA plus copresent/unjoined species',
       kind=S.LIGATION, state=native_rta_contact(),
       geometry=AdapterLigationGeometry.known('splinted', x.state, ru.state,
                  statement='The source RTA A/B 5′ phosphate and 10-base T arm permit the nick-adjacent register at the 3′ padding tail. Fig. 1b shows ligation followed by protective RT.'))
    master = g.input('rt_master', 'ONE actual25ulMaxima master:13water+2dNTP+8buffer+2enzyme', K.MOLECULAR)
    enzyme = g.product('rt_enzyme', 'Actual2ulMaximaHMinus from same25ulmaster', K.CATALYST)
    nts = g.product('rt_nts', 'Actual2ul10mMdNTP from same25ulmaster', K.MOLECULAR)
    conditions = g.product('rt_conditions', 'Actual13ulwater/8ul5xMaximabuffer from same25ulmaster', K.CONDITION)
    g.react('rt_components', 'Component inventory of one actual prepared RTmaster; no fresh duplicate additions', S.GENERIC,
            ((master, R.TEMPLATE),), (enzyme, nts, conditions), changes_molecule=False)
    op('protective_rt', 'INFERRED productive copy — add the RT master directly to the RTA ligation reaction',
       ((enzyme, R.CATALYST), (nts, R.STRUCTURAL), (conditions, R.CONDITION)),
       product='Native RNA with protective cDNA/RT-truncated/uncopied/off-product classes',
       kind=S.REVERSE_TRANSCRIPTION, state=native_rta_contact(copied=True))
    op('rt_inactivation', 'Inactivate the RT and cool the native RNA and protective cDNA together',
       (inp('rt_stop_program', 'Reported 85 °C hold followed by cooling to 4 °C'),),
       product='Native tRNA and protective cDNA after RT inactivation and cooling; hybrid occupancy unassigned',
       kind=S.THERMAL_TREATMENT, state=native_rta_contact(copied=True, paired=False))
    clean('rt_cleanup', 'Source2xRNACleanXP as prior ligation cleanup; elution unassigned',
          recovered_state=x.state)
    rmx_source = 'Published Nano-tRNAseq Fig. 1b and Methods, tRNA library preparation'
    rmx = g.input('rmx', '6 µL historical RNA002 RMX motor-adapter stock',
                  K.ADAPTER, state=rmx_stock_scene(), inferred=True, source=rmx_source)
    op('rmx_ligate', 'INFERRED local junction — 40 µl with 1× Quick buffer, 3 µl T4 DNA ligase and 6 µl RMX; 30 min at room temperature',
       ((rmx, R.STRUCTURAL), inp('rmx_ligase', 'Actual fresh3ulT4DNA ligase M0202M; distinct post-cleanup addition', K.CATALYST, R.CATALYST),
        inp('rmx_buffer', 'Actual QuickLigation buffer')),
       kind=S.LIGATION, product='Source motor-adapted nativeRNA/cDNA-containing library mixture; whole RMX geometry unassembled',
       geometry=rmx_ligation_geometry(x.state, rmx.state), source=rmx_source,
       state=native_rta_contact(copied=True, motor=True, paired=False, retained=x.state,
                                motor_stock=rmx.state))
    clean('rmx_cleanup', 'Source2xRNACleanXP/RT10min;two150ulWSB washes/elute20ulELB10min',
          recovered_state=x.state)
    loading_source = 'Published Nano-tRNAseq Methods, PMC10791586 line 206'
    op('loading_mix', 'Prepare the recovered RNA library for loading',
       (inp('loading_water', '17.5 µL nuclease-free water'),
        inp('loading_supplies', '37.5 µL vortexed RRB')),
       kind=S.GENERIC, state=x.state, source=loading_source)
    op('hold_loading_mix', 'Hold the prepared loading mixture on ice',
       (inp('loading_ice', 'Ice hold until loading'),),
       kind=S.THERMAL_TREATMENT, state=x.state, source=loading_source)
    flow_cell = g.input('flow_cell', 'MinION FLO-MIN106 flow cell', K.CONDITION)
    checked = g.product('flow_cell_checked', 'Flow cell after the pore-availability check', K.CONDITION)
    g.react('check_flow_cell', 'Check the flow cell in MinKNOW', S.GENERIC,
            ((flow_cell, R.CONDITION),), (checked,), changes_molecule=False)
    flush = g.input('flush_mix', 'RNA002 reference priming mix: Flush Buffer with Flush Tether',
                    K.MOLECULAR)
    first_flush = g.product('first_flush', 'First aliquot of the reference priming mix', K.CONDITION)
    second_flush = g.product('second_flush', 'Second aliquot of the reference priming mix', K.CONDITION)
    g.react('allocate_flush', 'INFERRED — allocate two portions of the same priming mix',
            S.SPLIT, ((flush, R.TEMPLATE),), (first_flush, second_flush), changes_molecule=False)
    first_prime = g.product('flow_cell_first_prime', 'Flow cell after the first priming-port addition',
                            K.CONDITION)
    g.react('first_prime_flow_cell', 'INFERRED — make the first RNA002 priming-port addition',
            S.GENERIC, ((checked, R.CONDITION), (first_flush, R.CONDITION)), (first_prime,),
            changes_molecule=False)
    primed = g.product('flow_cell_primed', 'Primed flow cell ready for SpotON loading', K.CONDITION)
    g.react('prime_flow_cell', 'INFERRED — complete priming through the priming port',
            S.GENERIC, ((first_prime, R.CONDITION), (second_flush, R.CONDITION)), (primed,),
            changes_molecule=False)
    lib = g.product('native_library', 'Native RNA library loaded on the flow cell',
                    K.LIBRARY, state=x.state)
    g.react('load', 'Load the prepared native RNA library through the SpotON sample port', S.GENERIC,
            ((x, R.TEMPLATE), (primed, R.CONDITION)), (lib,), changes_molecule=False)
    g.sequence(lib, SequencingPlan(acquired_roles=('Nanopore strand',), limitation="The native yeast RNA enters an ONT MinION FLO-MIN106 flow cell with SQK-RNA002 chemistry. Protective cDNA accompanies the RNA. The study does not assign an exact kit revision or measured loading volume; full RMX geometry remains open."))
    g.add_source_item(SourceItem('selected_branch', 'Methods202/206 commercialtotalyeasttRNA/nativeRNA002 route; Fig1b and TableS25.',
                               'Yeast culture/extraction, synthetic-tRNA factory, alternative A/B/RNA-only strategies and LCMS gel/nucleoside digestion are separate branches, not missing source information.'))
    g.add_source_item(SourceItem('computational_settings', 'Main250:1sadapter/2sstrand; ExtendedData4caption300:2sadapter/1sstrand.',
                               'Conflicting published descriptions retained in note; per-run configuration unresolved. Not physical size selection or a proven actual error.'))
    return _publication_coverage(g)


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check()
    p = sources_root() / HERE.parent.name / 's41587-023-01743-6_supp_41587_2023_1743_MOESM3_ESM.xlsx.txt'
    if have(c, Source(p, 'https://doi.org/10.1038/s41587-023-01743-6')):
        table = p.read_text().split('## sheet Table S25\n')[1].split('## sheet ')[0]
        for key, raw in {**RAW, **COMPARATORS}.items():
            c('Whole modified TableS25 ordering ' + key, raw in table, True)
    # Independent source wording distinguishes sugars that raw A-letter counting conflates.
    main = p.parent / 's41587-023-01743-6_PMC10791586.xml.txt'
    if have(c, Source(main, 'https://doi.org/10.1038/s41587-023-01743-6')):
        c('Source says three terminal DNA residues', 'three DNA bases' in main.read_text(), True)
        c('Typed sugar count agrees with source prose', sum(s == 'DNA' for s, b in residues(RAW['rna3'])), 3)
    padding_scene()
    rta_scene()
    rta_core_scene()
    g = protocol_graph()
    c('RNA production proceeds from selected200ng stock', g.steps['rta_ligate'].inputs[0].material, 'padded_input_used')
    c('RT retains entire RTA reaction', g.steps['protective_rt'].inputs[0].material, 'rta_ligate_product')
    c('RT enzyme supplied by the same prepared master', g.producer_of('rt_enzyme').id, 'rt_components')
    c('Motor ligation follows RT cleanup', g.steps['rmx_ligate'].inputs[0].material, 'rt_cleanup_kept')
    c('QC not sequenced', g.terminals['padded_qc_completed'].disposition, Disposition.QC)
    c('Unused RTA not silently discarded', g.terminals['rta_rest'].disposition, Disposition.UNRESOLVED)
    native = g.materials['native_library'].state
    c('Loading retains the cleaned motor-adapter assembly',
      native is g.materials['rmx_cleanup_kept'].state, True)
    c('Native tRNA bases remain unresolved in the loading state',
      native.strands['padded RNA'].segs[1].is_role_token(), True)
    c('Selected source-qualified publication gate',g.publication_problems(),[])
    c('Whole RNA5 has24RNA residues including source terminalN',sugar_count('rna5','RNA'),24)
    c('RNA5 terminal rN retains RNA sugar',sugar_count('rna5','DNA'),0)
    c('Used and remaining padding preserve same source stock state',g.materials['padding_used'].state is not None and g.materials['padding_rest'].chemical_state==g.materials['padding_used'].chemical_state,True)
    c('Analytical allocations are typed QC',g.materials['padded_qc_used'].kind,K.QC)
    c('Distinct source RNasin additions consumed by their own stages',all(key in {i.material for i in g.steps[step].inputs} and g.materials[key].kind==K.MOLECULAR for key,step in [('padding_anneal_rnasin','padding_anneal'),('padding_ligation_rnasin','padding_ligate'),('rta_ligation_rnasin','rta_ligate')]),True)
    c.report()


PAGE_FILE='nano-trnaseq.html'
SOURCE_TARGETS=(
 ('PublishedmainMethods202: selectedcommercialtotalyeasttRNA/deacylation/Zymo>=17nt and analyticalTapeStation. No upstreamculture/syntheticRNAfactory imported.',
  ('trna','deacylation_buffer','deacylate','deacylation_cleanup_conditions','deacylation_cleanup','deacylation_qc',
   'deacylation_tapestation','measure_deacylation_profile')),
 ('Publishedmain206/Fig1b and actualTableS25B4/B6: source5RNA/3RNA-DNApadding, anneal/allocation/Rnl2/cleanup/Qubit/200nginput. Whole occupied tRNA products unassembled.',
  ('rna5','rna3','padding_anneal_rnasin','padding_ligation_rnasin','padding_conditions','padding_anneal','padding_allocation','rnl2','rnl2_conditions','padding_ligate','padding_cleanup_conditions','padding_cleanup','padded_qc','padded_qubit_assay','measure_padded_concentration','padded_concentration','padded_input')),
 ('Samepublishedmain206/TableS25B7:B8: actualRTAoligos/stock/allocation,15ulRTAreaction thenONE25ulRTmaster addedwithoutcleanup, subsequentRNAClean. Exact source oligos provide an inferred nick-adjacent poly(A)/T register and RTA B priming path.',
  ('rta_a','rta_b','rta_ligation_rnasin','rta_conditions','rta_anneal','rta_allocation','rta_ligase','rta_buffer','rta_ligate','rt_master','rt_components','protective_rt','rt_stop_program','rt_inactivation','rt_cleanup_conditions','rt_cleanup')),
 ('Samepublishedmain206: historicalRNA002 RMX/actual fresh3ulligase/cleanup20ulELB/water+RRB/loading. RMXwholebody/mods and readlanding unassembled; not a newer kitrecipe.',
  ('rmx','rmx_ligase','rmx_buffer','rmx_ligate','rmx_cleanup_conditions','rmx_cleanup',
   'loading_water','loading_supplies','loading_mix','loading_ice','hold_loading_mix','flow_cell','check_flow_cell')),
 ('ONT SQK-RNA002 DRS_9080_v2_revR (14 Aug 2019), Priming and loading the SpotON flow cell. '
  'Reference for the delegated loading procedure. The paper does not identify a revision or a measured loading volume.',
  ('flush_mix','allocate_flush','first_prime_flow_cell','prime_flow_cell','load')),
)

def _publication_coverage(g):
    g.cover_source_item(SourceCoverage('selected_branch','modelled','native_library'))
    g.cover_source_item(SourceCoverage('computational_settings','modelled','native_library'))
    for source,targets in SOURCE_TARGETS:
        for target in targets:
            item='reviewed_'+target
            g.add_source_item(SourceItem(item,'Selected source scope: '+target,source))
            g.cover_source_item(SourceCoverage(item,'modelled',target))
    return g.require_publishable()


def tRNA_class(kind):
    sc=Scene()
    native=[role('native tRNA; sequence unknown',inferred=True),
            Segment('mature tRNA NCCA end','NCCA',inferred=True,
                    note='Source mature-tRNA recognition class, not a selected occupied yeast molecule or UMI')]
    if kind in {'input','deacylated'}:
        sc.strand('rna',native,label=('INFERRED input tRNA'if kind=='input'else'INFERRED deacylated tRNA'))
        return sc.rows()
    # Figure1b identifies the intended dual-end padded RNA order. It does not
    # establish a unique occupied ligation product, tRNA sequence or conversion.
    parts=[Segment('source RNA5 padding',bases('rna5'),inferred=True,note='24 RNA residues; terminal N is a binding discriminator, not UMI')]
    parts+=native
    for sugar in ('RNA','DNA'):
        seq=''.join(base.replace('U','T')for block,base in residues(RAW['rna3'])if block==sugar)
        parts.append(Segment('source RNA3 '+sugar+' block',seq,inferred=True,note=sugar+' sugar; from complete modified source ordering'))
    sc.strand('rna',parts,label='INFERRED padded tRNA')
    if kind == "rta":
        return native_rta_contact().rows()
    if kind in {"rt", "motor"}:
        return native_rta_contact(copied=True, motor=kind == "motor", paired=False).rows()
    return sc.rows()


def rmx_stock_scene():
    scene = Scene()
    scene.strand("RNA002 RMX", [
        Segment("RMX stock", "[RMX donor strand; full order unresolved]", placeholder=True, inferred=True),
    ], mod5="P", label="INFERRED — ligation-active RMX donor")
    scene.mark("RNA002 RMX", "RMX stock", "INFERRED — 5′ phosphoryl donor")
    scene.note("RNA002 RMX", "Figure 1b locates this incoming strand at the RTA A junction. "
                             "T4 DNA ligase chemistry implies the donor phosphate; the native "
                             "terminal oligo order and paired structure remain unassigned.")
    scene.strand("RMX opposing arm", [
        role("opposing RMX arm; sequence and end modifications unassigned", inferred=True),
    ], label="Separate arm from Figure 1b")
    return scene


def rmx_ligation_geometry(prepared, stock):
    return AdapterLigationGeometry.unavailable(
        "The Methods add RMX to the recovered native tRNA and protective cDNA preparation. "
        "Figure 1b places the inferred junction between the retained distal RTA A end and "
        "the incoming RMX donor. The marked 3′ hydroxyl and 5′ phosphoryl termini give "
        "the local ligation direction. The protective cDNA remains a separate lineage, "
        "and the paired RMX strand, annealing register and motor assembly remain open.", prepared, stock)


def molecular_walkthroughs():
    reagents=Workflow(MolecularState('Separate source padding oligos',
                                   (Row(chunks=[('RNA5 and mixed RNA3:DNA stocks shown above', None, False)]),)),track_graph=False)
    reagents.react('1R · Anneal RNA5 and mixed RNA3:DNA padding oligos',padding_scene().rows(),
        note='1:1 molar ratio, final 50 ng/µl, 10 mM Tris pH7.5 / 50 mM NaCl and RNasin. Heat 75°C 15 s, then cool to 25°C at 0.1°C/s. RNA3 has a source 5′ phosphate and three terminal DNA A residues. The calculated paired core preserves whole orders and sugar blocks; it is a reagent duplex, not a complete tRNA ligation product.')
    rta=Workflow(MolecularState('Separate source RTA A/B DNA oligos',
                              (Row(chunks=[('RTA A and RTA B stocks shown above', None, False)]),)),track_graph=False)
    rta.react('1T · Anneal the source RTA A/B pair independently',rta_scene().rows(),
        note='The paper orders the source RTA-equivalent DNA oligos from IDT and anneals them under the padding annealing conditions. RTA A is 5′ phosphorylated. The divergent arms are not forced into an extra duplex; unused prepared stock remains distinct from the aliquot added to tRNA.')
    sample=Workflow(MolecularState('INFERRED — commercial native total yeast tRNA, selected branch',tuple(tRNA_class('input'))),track_graph=False)
    sample.react('2 · Deacylate and recover tRNA',tRNA_class('deacylated'),
        note='Commercial S. cerevisiae total tRNA AM7119 in 10 µl water plus 95 µl 100 mM Tris pH9, 37°C 30 min. Recover with the source ≥17-nt Zymo cleanup, increasing ethanol to 1.3× after RNA Prep Buffer; use a separate TapeStation allocation. The product class is shown after deacylation; no actual heterogeneous tRNA sequence or occupied aminoacyl state is invented.')
    sample.react('3 · INFERRED — ligate both padding ends with T4 RNA ligase2',tRNA_class('padded'),
        note='Use prepared padding at tRNA:padding 1.2:1, with source assumed average tRNA length 90 nt for allocation. In 50 µl: 20% PEG8000, 1× Rnl2 buffer, 4 µl in-house 6 mg/ml T4 RNA ligase2 and 1 µl RNasin; room temperature 2 h. Figure1b supports the intended dual-end padding order. Exact occupied NCCA/splint register, sealed junctions, incomplete ligation and product yields remain unassembled.')
    sample.react('4 · Clean up padded RNA, quantify and select 200 ng',tRNA_class('padded'),
        note='2× RNAClean XP, 15 min at room temperature, fresh 70% ethanol wash and water elution for 10 min. RNA-HS Qubit consumes an analytical aliquot. Only 200 ng of padded tRNA enters the next reaction; unused sample and adapter stocks are not implicitly consumed.')
    sample.react('5 · INFERRED — ligate preannealed RTA to the padding tail',tRNA_class('rta'),
        note='Approximately 4.3 pmol / 200 ng padded tRNA plus 8.6 pmol RTA (RNA:RTA 1:2). In 15 µl: 1× Quick Ligation buffer, fresh 1.5 µl T4 DNA ligase and 0.5 µl RNasin; room temperature 30 min. The source 3′ padding poly(A) segment supports RTA annealing. The nick-adjacent 10-base pairing and seal are inferred for the productive complex.')
    sample.react('6 · Protective RT is added directly to the ligation reaction',tRNA_class('rt'),
        note='Add the entire 25 µl master (13 µl water, 2 µl 10 mM dNTPs, 8 µl 5× Maxima buffer and 2 µl Maxima H Minus RT) directly to the 15 µl ligation reaction. Incubate 60°C 1 h, 85°C 5 min, then 4°C; clean with 2× RNAClean XP. Native RNA persists. cDNA may truncate at modified bases and is protective support, not an assertion of complete copying or an RNA-to-DNA readout switch.')
    sample.ligate_adapter('7 · INFERRED — add historical RNA002 RMX sequencing adapters',
        rmx_ligation_geometry(native_rta_contact(copied=True, paired=False), rmx_stock_scene()), tRNA_class('motor'),
        note='After RT cleanup, perform a separate 40 µl ligation with fresh 3 µl T4 DNA ligase, 6 µl RMX and 1× Quick Ligation buffer; room temperature 30 min. This is distinct from the earlier 1.5 µl ligase addition. Figure 1b places the selected seal at the distal RTA A 3′ end. RMX strand pairing and motor assembly remain open.')
    sample.react('8 · Recover and load the native-RNA library',tRNA_class('motor'),
        note='2× RNAClean XP, 10 min; two 150 µl WSB washes; elute in 20 µl ELB for 10 min. Add 17.5 µl water and 37.5 µl vortexed RRB; keep on ice. Check FLO-MIN106 in MinKNOW. In the historical SQK-RNA002 reference, Flush Buffer plus Flush Tether goes through the priming port (800 µl, then 200 µl); the prepared library goes through the separate SpotON sample port (75 µl reference). The study cites the standard procedure without reporting its exact revision or measured loading volume. There is no source PCR in this selected route; protective cDNA is not the native RNA that passes through the pore.')
    return reagents,rta,sample


def render_page():
    from page import head,caveat,table
    from chemdraw import panel, workflow_from_protocol_graph
    from protocol_views import assemble_page,WorkflowSection
    g=protocol_graph()
    reagent_workflow, rta_workflow, sample_workflow = molecular_walkthroughs()
    return assemble_page(g,[head('Nano-tRNAseq — padded native tRNA sequencing'),
      '<main class="wrap" data-protocol-complete="true"><h1>Nano-tRNAseq</h1><p>RNA splint adapters pad native tRNAs before RNA002 motor-adapter preparation. Reverse transcription adds protective cDNA; the RNA remains the nanopore sequencing substrate.</p><p><a href="https://doi.org/10.1038/s41587-023-01743-6">Defining published article</a> · <a href="01_nano-trnaseq.html">Research note and source scope</a></p>',
      caveat('<strong>Selected published preparation.</strong> This page follows the commercial total yeast tRNA branch in Methods202/206 and the original TableS25 oligos. The RTA landing and protective-copy panels show an inferred productive molecule class. The exact tRNA sequence, ligation yield, copy extent and historical RNA002 RMX/motor complex remain open.'),
      '<h2>Preparation</h2><ol><li>Deacylate commercial total yeast tRNA and recover RNA with the source ≥17-nt cleanup; allocate a separate TapeStation assay.</li><li>Anneal the RNA5 and mixed RNA3:DNA splint adapters, allocate prepared stock and ligate with T4 RNA ligase2. Clean up, quantify an analytical aliquot and select 200 ng padded RNA.</li><li>Ligate the preannealed RTA duplex in 15 µl. Add the entire 25 µl Maxima RT master directly to that reaction, then clean up.</li><li>Add historical RNA002 RMX with a fresh 3 µl T4 DNA ligase contribution, recover in 20 µl ELB and add water/RRB. Prime the checked flow cell separately, then transfer the prepared library through SpotON.</li></ol>',
      '<h2>Step by step</h2><p>INFERRED — reagent duplexes use the published oligos. Product-class drawings follow Figure 1b. The inferred RTA register presents the RTA B 3′ end for protective copying. Native tRNA sequence, actual RT extent and RMX/motor geometry remain open. T represents U only in displayed RNA sequence blocks; the complete modified orders below retain source sugar notation.</p>',
      '<h3>Padding oligos before annealing</h3>',
      panel(oligo_scene('rna5').rows(), caption='Separate source RNA5 stock'),
      panel(oligo_scene('rna3').rows(), caption='Separate source mixed RNA3:DNA stock'),
      workflow_panel(reagent_workflow, caption='Prepare the padding reagent'),
      '<h3>RTA oligos before annealing</h3>',
      panel(oligo_scene('rta_a').rows(), caption='Separate source RTA A stock'),
      panel(oligo_scene('rta_b').rows(), caption='Separate source RTA B stock'),
      workflow_panel(rta_workflow, caption='Prepare RTA separately'),
      workflow_panel(sample_workflow,
                     caption='Selected native yeast tRNA preparation: padding, protective RT and nanopore loading'),
      '<h2>Separate analytical aliquots</h2>',
      workflow_panel(workflow_from_protocol_graph(
          g, 'deacylation_qc_assayed', stop_steps={'deacylation_qc'})),
      workflow_panel(workflow_from_protocol_graph(
          g, 'padded_qc_completed', stop_steps={'padded_qc'})),
      '<h2>Published complete oligo orders</h2>',table(('Component','Modified source order, 5′ to 3′'),tuple(RAW.items())),
      '<p>r prefixes denote RNA sugars; bare bases denote DNA. /5Phos/ is a source 5′ phosphate. The RNA5 terminal N is a discriminator-binding class, not a barcode. Order notation is retained rather than replaced with a DNA-only sequence.</p>',
      '<h2>Known molecular parts</h2>',table(('Part','Source-supported role and limit'),(('RNA5','24 RNA residues, including the terminal source N discriminator-binding class. It is not a UMI.'),('RNA3:DNA','30 RNA residues followed by three DNA A residues. Source written rA followed by AAAA includes one RNA A plus three DNA A, not four DNA residues.'),('RTA A/B','Known whole DNA oligos and paired stem with divergent arms. A nick-adjacent register places its T tail opposite the final ten source adenosines.'),('RMX','Historical motor-adapter inventory. Figure 1b shows the local attachment to the RTA A arm; the RMX strands and motor assembly remain unresolved.'))),
      panel(padding_scene().rows(),caption='Published padding reagent duplex; source sugar blocks retained, complete tRNA acceptor not drawn'),
      panel(rta_scene().rows(),caption='Published RTA reagent duplex with divergent Y arms; source-known local pairing only'),
      '<h2>Read setup</h2><p>Native RNA on MinION FLO-MIN106 using historical SQK-RNA002. There is no source PCR step in this branch. Protective cDNA is a companion, not the RNA read substrate. Exact motor/landing geometry and modified-base calling behavior remain unassembled; no fixed Illumina cycle layout applies.</p>',
      '<h2>Source limits and differing descriptions</h2><p>Methods250 describes custom read classification as 1 second adapter and 2 seconds strand. Extended Data Fig4 caption300 instead describes 2 seconds adapter and 1 second strand. Both published descriptions are retained; per-run configuration remains unresolved. These are computational read-classification thresholds, not physical size-selection operations.</p><p>The TableS25 terminal rN is an RNA discriminator-binding base class, not a UMI. Whole raw orderings are preserved in the research note. Synthetic tRNA manufacture, yeast culture, alternative adapter strategies and LC–MS assays are separate source branches. No absence claim or whole-kit equivalence is made.</p>',
      '<details><summary>Full workflow, stock fractions and unresolved chemistry</summary>',WorkflowSection('Published selected preparation'),'</details></main>'])


if __name__ == '__main__':
    selftest()
