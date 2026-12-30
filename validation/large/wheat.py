"""Ensembl Plants 60, chromosome-level wheat transcripts, one protein per locus."""
import argparse, csv, gzip, hashlib, json, os, re, shutil, subprocess, sys
from pathlib import Path
from urllib.request import urlopen
from collections import Counter

HERE=Path(__file__).resolve().parent
def check(ok,why):
    if not ok: raise ValueError(why)
def sha(f):
    h=hashlib.sha256()
    with f.open('rb') as stream:
        for buf in iter(lambda:stream.read(4194304),b''): h.update(buf)
    return h.hexdigest()
def save(f,data):
    f.with_suffix('.tmp').write_text(json.dumps(data,indent=2,sort_keys=True)+'\n',encoding='utf-8')
    f.with_suffix('.tmp').replace(f)
def fetch(folder,items):
    folder.mkdir(exist_ok=True)
    for it in items:
        f=folder/it['url'].split('/')[-1]
        if not f.exists():
            import time
            for i in range(3):
                try:
                    with urlopen(it['url'],timeout=120) as a, f.with_suffix('.part').open('wb') as b:
                        shutil.copyfileobj(a,b)
                    check(sha(f.with_suffix('.part'))==it['sha256'],str(f))
                    f.with_suffix('.part').rename(f)
                    break
                except (ValueError,OSError) as exc:
                    if i==2: raise
                    print(exc,flush=True)
                    time.sleep(3)
        check(sha(f)==it['sha256'],f'{f} digest mismatch')
        print('Verified',f.name,flush=True)
def records(f):
    with gzip.open(f,'rt',encoding='utf8') as stream:
        header=None
        for line in stream:
            if line.startswith('>'):
                if header: yield header,''.join(seq).upper().rstrip('*')
                header=line[1:].strip(); seq=[]
            else:
                check(header,'Missing FASTA header')
                seq.append(line.strip())
        if header: yield header,''.join(seq).upper().rstrip('*')

def extract(f,out,tag):
    chosen={}
    counts=Counter()
    for header,seq in records(f):
        counts['proteins']+=1
        fields=header.split()
        loc=fields[2].split(':')
        check(len(loc)>=6,header[:120])
        chrom=re.sub('^chr','',loc[-4],flags=re.I)
        if loc[0]!='chromosome' or not re.fullmatch('[1-7][ABD]',chrom):
            counts['not_main']+=1
            continue
        if len(seq)<30 or not re.fullmatch('[A-Z]+',seq):
            counts['short_or_invalid']+=1
            continue
        start,end=map(int,loc[-3:-1])
        check(0<start<=end,header[:120])
        gene=next(x[5:] for x in fields if x.startswith('gene:'))
        cand=(-len(seq),fields[0],chrom,start,end,seq)
        if gene in chosen:
            check(chosen[gene][2]==chrom,'Locus on two chromosomes '+gene)
            counts['other_isoform']+=1
        if gene not in chosen or cand<chosen[gene]: chosen[gene]=cand
    chroms={value[2] for value in chosen.values()}
    check(len(chroms)==21 and len(chosen)>50000,(f.name,len(chosen),sorted(chroms),counts))
    counts['loci']=len(chosen)
    check(counts['proteins']==counts['not_main']+counts['short_or_invalid']+counts['other_isoform']+len(chosen),counts)
    with (out/(tag+'.gff')).open('w',newline='\n') as g, (out/(tag+'.fa')).open('w',newline='\n') as fa, (out/(tag+'.ids')).open('w',newline='\n') as ids:
        for k,gene in enumerate(sorted(chosen),1):
            _,protein,chrom,start,end,seq=chosen[gene]
            key=f'{tag}{k:06}'
            print(key,gene,protein,file=ids,sep='\t')
            print(tag+chrom,key,start,end,file=g,sep='\t')
            print('>'+key,seq,file=fa,sep='\n')
    print(tag,f.name,dict(counts),flush=True)
    return dict(name=f.name,counts=dict(counts),sha256={ext:sha(out/(tag+ext)) for ext in ('.gff','.fa','.ids')})

def search(out,tags,index,threads,diamond):
    tag=tags[index]
    ver=subprocess.check_output([diamond,'version'],text=True).strip()
    check(re.search(r'\b2\.1\.13\b',ver),ver)
    db=tag+'.dmnd'
    targets=out/(tag+'.fa')
    checks=json.loads((out/'prep.json').read_text())
    for key in tags: check(sha(out/(key+'.fa'))==checks[key]['sha256']['.fa'],'Changed FASTA '+key)
    def run(cmd):
        print(' '.join(cmd),flush=True)
        subprocess.run(cmd,cwd=out,check=True)
    make=[diamond,'makedb','--in',targets.name,'-d',db,'-p',str(threads)]
    run(make)
    query=out/(tag+'.query')
    with query.open('wb') as writer:
        for q in tags:
            if q!=tag:
                with (out/(q+'.fa')).open('rb') as stream: shutil.copyfileobj(stream,writer)
    cmd=[diamond,'blastp','-q',query.name,'-d',db,'--fast','--max-target-seqs','5','--evalue','1e-10','--outfmt','6','--block-size','1','--index-chunks','1','-p',str(threads),'-o',tag+'.hits']
    run(cmd)
    hits=out/(tag+'.hits')
    check(hits.stat().st_size>0,tag+' empty hits')
    save(out/(tag+'.search.json'),dict(version=ver,make=make,command=cmd,sha256=sha(hits),tags=tags))
    query.unlink()
    (out/db).unlink()

def join(out,tags):
    checks=json.loads((out/'prep.json').read_text())
    meta={'selected':tags,'prep':{k:checks[k] for k in tags},'search':{},'hits':{}}
    with (out/'wheat.gff').open('wb') as g, (out/'wheat.blast').open('wb') as b:
        for tag in tags:
            src=out/(tag+'.gff')
            check(sha(src)==checks[tag]['sha256']['.gff'],'Changed positions')
            with src.open('rb') as srcg: shutil.copyfileobj(srcg,g)
            info=json.loads((out/(tag+'.search.json')).read_text())
            meta['search'][tag]=info
            hits=out/(tag+'.hits')
            check(info['tags']==tags and sha(hits)==info['sha256'],'Changed search')
            pairs=Counter()
            with hits.open('rb') as handle:
                for line in handle:
                    fields=line.split(b'\t',2)
                    q=fields[0][:2].decode()
                    check(len(fields)==3 and fields[1][:2].decode()==tag and q!=tag and line.count(b'\t')==11 and line.endswith(b'\n'),'Invalid outfmt 6')
                    pairs[q]+=1
                    b.write(line.replace(b'\r\n',b'\n'))
            check(set(pairs)==set(tags)-{tag},'Missing directed comparison')
            meta['hits'][tag]=dict(pairs)
    meta['n_genes']=sum(checks[t]['counts']['loci'] for t in tags)
    meta['n_hits']=sum(sum(c.values()) for c in meta['hits'].values())
    meta['inputs']={e:sha(out/('wheat'+e)) for e in ('.gff','.blast')}
    save(out/'wheat.json',meta)
    print(meta['n_genes'],meta['n_hits'],meta['inputs'],flush=True)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('stage',choices=['fetch','prep','search','join'])
    a.add_argument('out',type=Path)
    a.add_argument('--n',type=int,choices=[2,11],default=11)
    a.add_argument('--index',type=int)
    a.add_argument('--threads',type=int,default=16)
    a.add_argument('--diamond',default='diamond')
    args=a.parse_args()
    out=args.out.resolve()
    items=json.loads((HERE/'wheat-sources.json').read_text())[:args.n]
    tags=['w'+chr(97+i) for i in range(args.n)]
    check(len(items)==args.n,'Incomplete manifest')
    if args.stage=='fetch':fetch(out/'raw',items)
    if args.stage=='prep':
        summaries={}
        for tag,it in zip(tags,items):
            f=out/'raw'/it['url'].split('/')[-1]
            check(sha(f)==it['sha256'],f.name)
            summaries[tag]=extract(f,out,tag)
        baseline=json.loads((HERE/'wheat-expected.json').read_text())
        check(all(summaries[k]==baseline[k] for k in tags),'Wheat selection differs from the verified manifest')
        save(out/'prep.json',summaries)
    if args.stage=='search':search(out,tags,args.index,args.threads,args.diamond)
    if args.stage=='join':join(out,tags)
