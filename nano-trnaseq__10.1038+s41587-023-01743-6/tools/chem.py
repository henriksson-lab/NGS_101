"""Source-owned Nano-tRNAseq padding/RNA002 preparation with source-qualified public views."""
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'lib'))
from chemdraw import Scene, Segment, complement_segments, revcomp
from protocol_model import role
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, Terminal, Disposition, SequencingPlan, SourceItem, SourceCoverage)

AUTHORITY = ('Published PMC10791586 Methods202/206, Results87 and actualFig1bPDFp3; '
             'published MOESM3 Table S25, B4:B9; EP4345167A1 Figure 2C '
             'supports the inferred local RMX contact.')
AUTHOR_SUBMISSION = 'https://github.com/novoalab/Nano-tRNAseq/blob/38b68e30fb66c108fb8602b0bb1bb55f95711c62/'
YEAST_TRNA_STOCK = 'https://documents.thermofisher.com/TFS-Assets/LSG/manuals/sp_7119.pdf'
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
    sc.strand('RTA A', [Segment('RTA A core', a[:n]),
                        Segment('RTA A tail', a[n:], note='3′ overhang needed to ligate the sequencing '
                                'adapter (Smith et al. 2019; inferred RMX contact)')], mod5='P')
    # Fig1b shows the divergent RTA arms. They are not an additional paired stem.
    sc.anneal('RTA B', [Segment('RTA B 5 arm', b[:j], note='Unpaired Y arm in source Fig1b; its GAGGCGAGCGGTCAA '
                                'matches the tether site of ONT patent adapters (probable tether site, inferred)'),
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


# The RMX donor strand continues the covalent strand from the RTA A 3' end. Its bases are not
# published, so the continuation is a label on the 3' end rather than drawn bases.
RMX_THREE_PRIME = "→ [RMX donor strand joined to the RTA A 3′ end; order unassigned]"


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
    sc.strand("padded RNA", covalent_strand, mod3=RMX_THREE_PRIME if motor else "OH",
              label="inferred covalent continuation from padded tRNA into RTA A",
              sequencing_template=motor)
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
        opposing_arm = stock.strands["RMX opposing arm"].segs
        sc.anneal("RMX opposing arm", opposing_arm, to="padded RNA",
                  pair=("RMX contact", "RTA A tail"),
                  unpaired=("RMX body",),
                  label="Inferred RMX opposing contact")
        sc.note("RMX opposing arm", "The ten bases model the local match to RTA A. "
                                   "The complete RMX strand orders and motor assembly remain open.")
    elif copied:
        sc.ligation_end("padded RNA", rta_a[-1].name, kind="single-strand", polarity="3-prime",
                        owner="substrate", text="INFERRED — RTA A 3′-OH acceptor in Figure 1b")
    return sc


def protocol_graph():
    g = ProtocolGraph('Nano-tRNAseq selected commercial total yeast tRNA branch',
                      authority=AUTHORITY, representation='published_instance')
    x = g.input('trna', 'Commercial total yeast tRNA, AM7119',
                K.MOLECULAR, primary=True,
                source='Published Methods, tRNA deacylation; Ambion 4382145B: ' + YEAST_TRNA_STOCK)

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

    def clean(key, label, *, recovered_state=None, condition=None):
        nonlocal x
        kept = g.product(key + '_kept', 'Actual retained production fraction', K.MOLECULAR, state=recovered_state)
        waste = g.product(key + '_waste', 'Actual discarded workup/wash fractions', K.WASTE)
        g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), inp(key + '_conditions', condition or label)), (kept, waste))
        g.discard(waste, 'Source physical workup; no perfect specificity or yield claimed')
        x = kept

    def oligo(key):
        return g.input(key, 'Source TableS25 ' + key, K.OLIGO,
                       state=oligo_scene(key), chemical_state=descriptor(key))

    op('deacylate', 'Deacylation exposes the mature tRNA 3′ hydroxyl',
       (inp('deacylation_buffer', 'Tris–HCl pH 9 and incubation at 37 °C'),),
       kind=S.CHEMICAL_CONVERSION, product='Deacylated tRNA and any remaining charged molecules')
    deacylated = Scene()
    deacylated.strand("native tRNA", (role("Native mature tRNA and NCCA terminus"),),
                       mod3="OH", label="Selected deacylated tRNA")
    clean('deacylation_cleanup', 'Recover deacylated tRNA in the ≥17-nt RNA fraction',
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
    g.mark_terminal(Terminal(pad_rest.id, Disposition.UNRESOLVED, 'Annealed padding stock not used in this ligation; the paper does not say how much is prepared or what happens to the remainder.'))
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
    op('padding_ligate', 'INFERRED — ligate padding at both ends of native tRNA',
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
    g.mark_terminal(Terminal(rr.id, Disposition.UNRESOLVED, 'Annealed RTA stock not used in this ligation; the paper does not say how much is prepared or what happens to the remainder.'))
    op('rta_ligate', 'INFERRED nick seal — ligate the RTA to the padded tRNA',
       ((ru, R.STRUCTURAL), inp('rta_ligase', 'Actual fresh1.5ulT4DNA ligase M0202M', K.CATALYST, R.CATALYST),
        inp('rta_buffer', 'Actual1x QuickLigation buffer'),
        inp('rta_ligation_conditions', '15 µL reaction; 30 min at room temperature'),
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
    clean('rt_cleanup', 'Recover the RNA and protective cDNA in water after the referenced RNAClean XP cleanup',
          recovered_state=x.state)
    rmx_source = ('Published Nano-tRNAseq Fig. 1b, Table S25 and Methods; '
                  'author application EP4345167A1 Fig. 2C and [0078]')
    rmx = g.input('rmx', '6 µL historical RNA002 RMX motor-adapter stock',
                  K.ADAPTER, state=rmx_stock_scene(), inferred=True, source=rmx_source)
    op('rmx_ligate', 'INFERRED local junction — ligate the RMX motor adapter',
       ((rmx, R.STRUCTURAL), inp('rmx_ligase', 'Actual fresh3ulT4DNA ligase M0202M; distinct post-cleanup addition', K.CATALYST, R.CATALYST),
        inp('rmx_buffer', 'Actual QuickLigation buffer'),
        inp('rmx_ligation_conditions', '40 µL with 1× Quick buffer, 3 µL T4 DNA ligase and 6 µL RMX; 30 min at room temperature')),
       kind=S.LIGATION, product='Motor-adapted native RNA with an inferred local RMX contact; protective cDNA remains separate',
       geometry=rmx_ligation_geometry(x.state, rmx.state), source=rmx_source,
       state=native_rta_contact(copied=True, motor=True, paired=False, retained=x.state,
                                motor_stock=rmx.state))
    clean('rmx_bead_capture', 'Capture motor-adapted molecules with 2× RNAClean XP beads',
          recovered_state=x.state)
    clean('rmx_bead_wash', 'Wash the retained bead pellet twice with RNA Wash Buffer (WSB)',
          recovered_state=x.state)
    clean('rmx_cleanup', 'Recover the washed motor-adapted library',
          recovered_state=x.state,
          condition='Elute the washed motor-adapted library into 20 µL RNA Elution Buffer (ELB)')
    loading_source = 'Published Nano-tRNAseq Methods, PMC10791586 line 206'
    op('loading_mix', 'Prepare the recovered RNA library for loading',
       (inp('loading_water', '17.5 µL nuclease-free water'),
        inp('loading_supplies', '37.5 µL vortexed RRB')),
       kind=S.GENERIC, state=x.state, source=loading_source,
       product='Native RNA loading mixture (75 µL nominal recipe)')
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
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Nanopore strand',),
        limitation="The native yeast RNA enters an ONT MinION FLO-MIN106 flow cell with "
                   "SQK-RNA002 chemistry. The protective cDNA and the opposing RMX arm are "
                   "separate strands. The 5′ padding order is known and its terminal chemistry "
                   "remains open. The physical motor-bearing "
                   "3′ end, first translocated bases, exact kit revision and measured loading "
                   "volume remain open."))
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
    reference = p.parent / 'yeast.tRNA.ext.fa'
    if have(c, Source(reference, AUTHOR_SUBMISSION + 'ref/yeast.tRNA.ext.fa')):
        five_prime_padding = bases('rna5')
        three_prime_rna_length = sugar_count('rna3', 'RNA')
        flanks = []
        for entry in reference.read_text().split('>')[1:]:
            name, *lines = entry.splitlines()
            if name in {'RDN5', 'RDN58', 'oligo3', 'oligo5'}:
                continue
            sequence = ''.join(lines)
            flanks.append((sequence[:len(five_prime_padding)], sequence[-three_prime_rna_length:]))
        c('The 42 tRNA reference records retain the RNA padding at both ends',
          (len(flanks), set(flanks)), (42, {(five_prime_padding, bases('rna3')[:three_prime_rna_length])}))
    config = p.parent / 'sequencing_MIN106_RNA_short.toml'
    if have(c, Source(config, AUTHOR_SUBMISSION + 'conf/package/sequencing/sequencing_MIN106_RNA_short.toml')):
        thresholds = re.findall(r'"(?:adapter|strand)=\s*[^"]*?\(duration,(lt|gt),(\d+)\)"',
                                config.read_text())
        c('The submitted custom script applies a two-second adapter limit and one-second strand minimum',
          thresholds, [('lt', '2'), ('gt', '1')])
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
    c('The retained motor-adapted molecules go from beads through WSB wash and ELB elution to loading',
      (tuple(g.steps[key].inputs[0].material for key in ('rmx_bead_capture', 'rmx_bead_wash', 'rmx_cleanup', 'loading_mix')),
       native is g.materials['rmx_bead_capture_kept'].state),
      (('rmx_ligate_product', 'rmx_bead_capture_kept', 'rmx_bead_wash_kept', 'rmx_cleanup_kept'), True))
    rna = native.strands['padded RNA']
    opposing_arm = native.strands['RMX opposing arm']
    c('Inferred opposing RMX interval has the antiparallel register shown in Figure 2C',
      (opposing_arm.partner, opposing_arm.span('RMX contact'), opposing_arm.segs[-1].top),
      ('padded RNA', rna.span('RTA A tail'), 'GAACCTACTA'))
    c('Only native RNA is the sequenced template; its RMX continuation is a labelled unassigned 3′ extension',
      ([strand.name for strand in native.strands.values() if strand.sequencing_template],
       rna.mod3 == RMX_THREE_PRIME), (['padded RNA'], True))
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
  ('rta_a','rta_b','rta_ligation_rnasin','rta_conditions','rta_anneal','rta_allocation','rta_ligase','rta_buffer','rta_ligation_conditions','rta_ligate','rt_master','rt_components','protective_rt','rt_stop_program','rt_inactivation','rt_cleanup_conditions','rt_cleanup')),
 ('Samepublishedmain206: historicalRNA002 RMX/actual fresh3ulligase/cleanup20ulELB/water+RRB/loading. RMXwholebody/mods and readlanding unassembled; not a newer kitrecipe.',
  ('rmx','rmx_ligase','rmx_buffer','rmx_ligation_conditions','rmx_ligate','rmx_bead_capture_conditions','rmx_bead_capture',
   'rmx_bead_wash_conditions','rmx_bead_wash','rmx_cleanup_conditions','rmx_cleanup',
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


def rmx_stock_scene():
    rta_tail = rta_scene().strands["RTA A"].segs[-1].top
    scene = Scene()
    scene.strand("RNA002 RMX", [
        Segment("RMX stock", "[RMX donor strand; full order unresolved]", placeholder=True, inferred=True),
    ], mod5="P", label="INFERRED — ligation-active RMX donor")
    scene.mark("RNA002 RMX", "RMX stock", "INFERRED — 5′ phosphoryl donor")
    scene.note("RNA002 RMX", "Figure 1b locates this incoming strand at the RTA A junction. "
                             "T4 DNA ligase chemistry implies the donor phosphate; the native "
                             "donor order and paired motor body remain unassigned.")
    scene.strand("RMX opposing arm", [
        role("RMX body", inferred=True),
        Segment("RMX contact", revcomp(rta_tail), inferred=True,
                note="Complement to the exposed RTA A tail inferred from EP4345167A1 Figure 2C. "
                     "Exact opposing strand ends and end modifications remain unassigned."),
    ], label="Opposing arm with inferred RTA A contact")
    return scene


def rmx_ligation_geometry(prepared, stock):
    return AdapterLigationGeometry.unavailable(
        "The Methods add RMX to the recovered native tRNA and protective cDNA preparation. "
        "Figure 1b places the inferred junction between the retained distal RTA A end and "
        "the incoming RMX donor. The marked 3′ hydroxyl and 5′ phosphoryl termini give "
        "the local ligation direction. EP4345167A1 Figure 2C and [0078] support local "
        "pairing to RTA A in the product. The complete reactant geometry and motor assembly "
        "remain open. The protective cDNA remains a separate lineage.", prepared, stock)


def render_page():
    import seqprimers as sp
    from chemdraw import panel, protocol_graph_panels
    from page import head, caveat, table
    from protocol_views import PlanLimitationSection, assemble_page

    graph = protocol_graph()
    library = graph.materials["native_library"]
    plan = graph.sequencing[library.id]
    return assemble_page(graph, [
        head("Nano-tRNAseq — padded native tRNA sequencing"),
        '<main class="wrap" data-protocol-complete="true"><h1>Nano-tRNAseq</h1>',
        '<p>This preparation starts with commercial total yeast tRNA (AM7119). '
        'Padding extends both native RNA ends before motor-adapter attachment. '
        '<a href="#sequencing-readout">Sequencing readout</a> · '
        '<a href="https://doi.org/10.1038/s41587-023-01743-6">Defining article</a> · '
        '<a href="01_nano-trnaseq.html">Research notes</a></p>',
        '<h2>How native tRNA acquires its sequencing ends</h2>',
        '<p>Padding extends both native RNA ends to improve terminal coverage. The 3′ '
        'padding recruits the RTA adapter, which starts the protective cDNA copy. The '
        'motor adapter attaches at the distal RTA A end. Its opposing arm has an inferred '
        'local contact with RTA A. The extent of the protective copy remains unassigned.</p>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(("padding_ligate_product", "deacylation_qc_rest"),
                                          ("rta_ligate_product", "padded_input_used"),
                                          ("protective_rt_product", "rta_ligate_product"),
                                          ("native_library", "rt_cleanup_kept"))),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        sp.read_spec_table([
            sp.ReadContent(plan.acquired_roles[0], "not fixed",
                           "Native tRNA read from its padded 3′ end toward the padded 5′ end",
                           sp.READ_USES["include"]),
        ]),
        panel(library.state.rows(), caption="INFERRED — loaded yeast RNA with the local RTA A–RMX contact"),
        '<p>The inferred pore path follows the RNA-linked RMX strand through RTA A, '
        'the 3′ padding, native tRNA and the 5′ padding. Physical passage is 3′→5′. '
        'Basecalled RNA is displayed 5′→3′. '
        '<a href="https://crtp.ccr.cancer.gov/wp-content/uploads/fsgc-protocols/direct-rna-sequencing-sqk-rna002-DRS_9080_v2_revR_14Aug2019-minion.pdf.pdf#page=2">'
        'Historical ONT guide, p. 2</a></p>',
        '<p>The authors report Guppy 3.6.1 high-accuracy basecalling. '
        f'Their <a href="{AUTHOR_SUBMISSION}ref/yeast.tRNA.ext.fa">alignment reference</a> '
        'ends the 42 tRNA reference entries with the 30-base RNA portion of the 3′ padding '
        'and begins each with the 24-base 5′ padding. The three terminal DNA adenosines, RTA '
        'and RMX lie outside those reference intervals. The first and last basecalls for the '
        'commercial input remain unassigned.</p>',
        PlanLimitationSection("native_library"),
        caveat("<strong>Published computational settings differ.</strong> The Methods use "
               "a 1-second adapter maximum and a 2-second strand minimum. Extended Data Fig. 4 "
               "gives a 2-second adapter maximum and a 1-second strand minimum. "
               "Supplementary Table 7 and the "
               f'<a href="{AUTHOR_SUBMISSION}conf/package/sequencing/sequencing_MIN106_RNA_short.toml">'
               "authors’ submitted custom script</a> support the latter settings for the two "
               "cultured wild-type yeast runs. The acquisition settings for the "
               "commercial input shown here remain open."),
        '</section>',
        '<details><summary>Published oligo orders and reagent duplexes</summary>',
        table(("Component", "Modified source order, 5′ to 3′"), tuple(RAW.items())),
        '<p>The drawn RNA blocks use T as the display symbol for U. The orders preserve '
        'the source sugar notation. RNA5 terminal N represents the mature tRNA discriminator-binding class. '
        'RNA3 ends in three DNA adenosines after the last RNA adenosine.</p>',
        panel(padding_scene().rows(), caption="Published padding reagent duplex"),
        panel(rta_scene().rows(), caption="Published RTA reagent duplex with divergent arms"),
        '</details></main>',
    ])

if __name__ == '__main__':
    selftest()
