"""Enable checked protocols: python3 tools/enable_protocols.py <protocol-dir> ...

For each directory, build its page and require the completion marker, a visible
sequence step and a passing library-ends gate; then set status documented in
catalogue/ours.tsv and our_status in catalogue/scg_lib_structs.tsv. Set the
properties.tsv profile first (it must not stay pending_source_review), then run
python3 catalogue/tools/selftest.py."""
import sys,subprocess,csv
from pathlib import Path
R=Path(__file__).resolve().parents[1]; sys.path[:0]=[str(R),str(R/'lib'),str(R/'catalogue/tools'),str(R/'catalogue')]
import build_index
from presentation_audit import sequencing_end_problems
ok=[]
for d in sys.argv[1:]:
    out=build_index.diagram_out(d)
    bp=R/d/'tools'/'build_page.py'
    cmd=[sys.executable,str(bp)] if bp.exists() else [sys.executable,str(R/'tools/protocol.py'),'build',d]
    p=subprocess.run(cmd,capture_output=True,text=True,cwd=R)
    if p.returncode: print('BUILDFAIL',d,(p.stdout+p.stderr).strip().splitlines()[-1:]); continue
    h=out.read_text()
    probs=[]
    if 'data-protocol-complete="true"' not in h: probs.append('no marker')
    if e:=sequencing_end_problems(h): probs.append('ends '+'; '.join(e)[:150])
    if not build_index.has_sequence_step(h): probs.append('no seq step')
    if probs: print('NOTREADY',d,probs); continue
    ok.append(d)
def setcol(path,keycol,key_match,col,val):
    lines=open(path).read().split('\n'); hdr=lines[0].split('\t'); k=hdr.index(col); kc=hdr.index(keycol)
    n=0
    for i,l in enumerate(lines[1:],1):
        f=l.split('\t')
        if len(f)>max(k,kc) and key_match(f[kc]): f[k]=val; lines[i]='\t'.join(f); n+=1
    open(path,'w').write('\n'.join(lines)); return n
props={l.split('\t')[0]:l.split('\t')[1] for l in open(R/'catalogue/properties.tsv').read().split('\n')[1:] if l}
for d in ok:
    a=setcol(R/'catalogue/ours.tsv','dir',lambda x:x==d,'status','documented')
    hdr=open(R/'catalogue/scg_lib_structs.tsv').readline().rstrip('\n').split('\t')
    keycol='our_dir' if 'our_dir' in hdr else None
    b=0
    if keycol: b=setcol(R/'catalogue/scg_lib_structs.tsv',keycol,lambda x:x==d,'our_status','documented')
    print('FLIPPED',d,'ours',a,'scg',b,'profile',props.get(d))
