#!/usr/bin/env python3
"""NCBI genome-wide BLASTN screening using all unique annotated ortholog transcripts.
No hit is NOT evidence of gene deletion. Search incompleteness is tracked separately.
Requires: datasets, curl, makeblastdb, blastn; Python >=3.10. Optional matplotlib.
"""
import argparse, csv, gzip, hashlib, html, json, os, re, shutil, subprocess, sys, tempfile, time, zipfile, math
from urllib.parse import quote
from collections import Counter, defaultdict
from pathlib import Path

def run(cmd, stdout=None, cwd=None, timeout=None, check=True):
    p = subprocess.run([str(x) for x in cmd], cwd=cwd, stdout=stdout if stdout else subprocess.PIPE,
                       stderr=subprocess.PIPE, text=stdout is None, timeout=timeout)
    if check and p.returncode:
        raise RuntimeError(f"command failed ({p.returncode}): {' '.join(map(str,cmd))}\n{str(p.stderr)[-1600:]}")
    return p

def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, default=str))

def read_json(path):
    return json.loads(path.read_text())

def safe(s):
    return re.sub(r'[^A-Za-z0-9_.-]+','_',str(s))[:100]

def exe(name, mandatory=True):
    x=shutil.which(name)
    if not x and mandatory: raise SystemExit(f"Missing {name}; install with conda/mamba from bioconda")
    return x

def fastas(path):
    name=None; chunks=[]
    with open(path, errors='replace') as f:
        for line in f:
            if line.startswith('>'):
                if name is not None: yield name,''.join(chunks)
                name=line[1:].strip();chunks=[]
            else: chunks.append(line.strip())
        if name is not None: yield name,''.join(chunks)

def fasta_write(path, records):
    with open(path,'w') as f:
        for title,seq in records:
            f.write('>'+title+'\n')
            for i in range(0,len(seq),80):f.write(seq[i:i+80]+'\n')

def records_from_json(obj):
    # NCBI may use an envelope with reports, or one report per JSONL line.
    if isinstance(obj,dict) and 'reports' in obj: return obj['reports'] or []
    if isinstance(obj,list): return obj
    if isinstance(obj,dict) and ('accession' in obj or 'assembly' in obj or 'assemblyAccession' in obj): return [obj]
    return []

def data_records(raw):
    try: return records_from_json(json.loads(raw))
    except json.JSONDecodeError:
        records=[]
        for line in raw.splitlines():
            try: records+=records_from_json(json.loads(line))
            except json.JSONDecodeError: pass
        return records

def getnested(d,*keys):
    for k in keys:
        if not isinstance(d,dict):return None
        d=d.get(k)
    return d

def disk_free(p): return shutil.disk_usage(p).free

def get_orthologs(a, out):
    od=out/'orthologs';od.mkdir(exist_ok=True)
    prot=od/'proteins.faa';rna=od/'rna.fna'; meta=od/'data_report.jsonl'
    if a.resume and prot.exists() and prot.stat().st_size: return prot,rna,meta
    zip_path=od/'orthologs.zip'
    cmd=['datasets','download','gene','symbol',a.gene,'--taxon',a.seed_taxon,
         '--ortholog','all','--include','protein,rna','--filename',zip_path]
    run(cmd,timeout=a.download_timeout)
    with zipfile.ZipFile(zip_path) as z:
        for entry in z.infolist():
            if Path(entry.filename).name in ('protein.faa','rna.fna','data_report.jsonl'):
                dest={'protein.faa':prot,'rna.fna':rna,'data_report.jsonl':meta}[Path(entry.filename).name]
                with z.open(entry) as src,open(dest,'wb') as dst:shutil.copyfileobj(src,dst)
    zip_path.unlink(missing_ok=True)
    if not prot.exists():raise RuntimeError('NCBI ortholog package contains no protein sequences')
    return prot,rna,meta

def assembly_info(record):
    # Defensive handling for Datasets API field variants and JSONL report envelopes.
    rec=record.get('assembly',record)
    o=rec.get('organism') or {}
    info=rec.get('assemblyInfo') or rec.get('assembly_info') or {}
    acc=rec.get('accession') or rec.get('assemblyAccession')
    if not acc: return None
    name=o.get('organismName') or o.get('scientificName') or rec.get('organismName') or ''
    taxid=o.get('taxId') or o.get('taxid') or o.get('tax_id') or rec.get('taxId')
    return {'accession':acc,'species':name or f'taxon_{taxid}' if taxid else (name or 'unknown'),
            'taxid':taxid,'level':info.get('assemblyLevel') or info.get('assembly_level') or '',
            'name':info.get('assemblyName') or info.get('assembly_name') or '', 'raw':rec}

def get_assemblies(a,out):
    d=out/'metadata';d.mkdir(exist_ok=True)
    target=d/'assemblies.json'
    if a.resume and not a.refresh_assemblies and target.exists():
        cached=read_json(target)
        if len(cached)>1:
            print(f'Using {len(cached)} cached assemblies; pass --refresh-assemblies to rediscover',flush=True)
            return cached
        print('Only one assembly in cached discovery; refreshing automatically',flush=True)
    group={'amphibians':'8292','amphibia':'8292','amphibian':'8292'}.get(a.group.lower(),a.group)
    cmd=['datasets','summary','genome','taxon',group,'--limit','all','--as-json-lines']
    if a.assembly_level:cmd.extend(['--assembly-level',a.assembly_level])
    result=run(cmd,timeout=a.download_timeout)
    (d/'ncbi_summary.jsonl').write_text(result.stdout)
    records=data_records(result.stdout)
    rows=[x for rec in records if (x:=assembly_info(rec)) is not None]
    if not rows:
        raise RuntimeError(f'NCBI returned {len(records)} records but no assembly accessions. Inspect metadata/ncbi_summary.jsonl')
    # Fail loudly rather than misrepresent a truncated response as complete taxon sampling.
    if group=='8292' and len(rows)<2:
        raise RuntimeError('Only one Amphibia assembly was parsed. Check metadata/ncbi_summary.jsonl and datasets version; refusing incomplete taxon catalog.')
    level={'Complete Genome':4,'Chromosome':3,'Scaffold':2,'Contig':1,
           'complete':4,'chromosome':3,'scaffold':2,'contig':1}
    rows.sort(key=lambda r:(r['accession'].startswith('GCF_'),level.get(r['level'],0),r['accession']),reverse=True)
    if a.all_assemblies:selected=rows
    else:
        selected=[];seen=set()
        for r in rows:
            k=r['taxid'] or r['species']
            if k not in seen:selected.append(r);seen.add(k)
    if a.max_species:selected=selected[:a.max_species]
    write_json(target,selected)
    with open(d/'assemblies.tsv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=['accession','species','taxid','level','name'],delimiter='\t');w.writeheader()
        for r in selected:w.writerow({k:r.get(k) for k in w.fieldnames})
    return selected

def selected_queries(source,dest,max_queries,min_len):
    """Choose evenly across distinct input sequences, not first N records."""
    seen=set(); rec=[]
    for title,seq in fastas(source):
        if len(seq)<min_len or seq in seen: continue
        seen.add(seq);rec.append((title.split()[0],seq))
    if max_queries and len(rec)>max_queries:
        # Even sampling avoids first-N bias in accession/taxonomy ordering.
        idx=[int((i+0.5)*len(rec)/max_queries) for i in range(max_queries)]
        rec=[rec[i] for i in idx]
    fasta_write(dest,rec)
    return len(rec)

def stage_local_genome(source, stage, a, ev):
    """Validate and stage user-provided .fna or .fna.gz, without changing the cache.

    The source is never removed. A broken .gz is a technical failure.
    """
    src=Path(source).expanduser().resolve()
    if not src.is_file():
        raise RuntimeError(f'Local genome missing: {src}')
    dest=stage/'local_genomic.fna'
    cap=int(a.max_genome_gb*1024**3)
    size=0
    opener=gzip.open if src.suffix=='.gz' else open
    try:
        with opener(src,'rb') as inp, dest.open('wb') as out:
            while True:
                chunk=inp.read(8*1024**2)
                if not chunk: break
                size+=len(chunk)
                if size>cap:
                    raise RuntimeError(f'Local genome exceeds --max-genome-gb={a.max_genome_gb}')
                if disk_free(stage)<a.min_free_gb*1024**3:
                    raise RuntimeError('Insufficient disk space staging local genome')
                out.write(chunk)
    except Exception:
        dest.unlink(missing_ok=True)
        raise
    if not size: raise RuntimeError('Local genome is empty')
    with dest.open('rb') as inp:
        if inp.read(1)!=b'>': raise RuntimeError('Local genome is not FASTA')
    (ev/'local_genome_source.txt').write_text(str(src)+'\n')
    return dest

def _ftp_assembly_url(record, base):
    """Standard NCBI Genomes FTP assembly directory; metadata provides the assembly name."""
    accession=record['accession']
    m=re.fullmatch(r'(GC[AF])_(\d{9})\.(\d+)',accession)
    if not m: raise RuntimeError(f'Invalid assembly accession for FTP: {accession}')
    digits=m.group(2)
    assembly_name=record.get('name') or ''
    if not assembly_name:
        raise RuntimeError(f'Missing assembly name for {accession}; cannot build verified FTP path')
    dirname=accession+'_'+assembly_name.replace(' ','_')
    root=f'{base.rstrip("/")}/genomes/all/{m.group(1)}/{digits[0:3]}/{digits[3:6]}/{digits[6:9]}/{quote(dirname)}'
    return root,dirname

def _curl_fetch(url,dest,log,a,resume=True):
    """Download with curl retries and preserved .part files; stop on low disk or size cap."""
    dest.parent.mkdir(parents=True,exist_ok=True)
    cmd=['curl','--fail','--location','--retry',str(a.ftp_retries),
         '--retry-all-errors','--retry-delay','20','--connect-timeout','60',
         '--speed-limit','1024','--speed-time','180', '--output',str(dest)]
    if resume: cmd+=['--continue-at','-']
    cmd.append(url)
    with open(log,'a') as fh:
        fh.write('COMMAND: '+ ' '.join(cmd)+'\n');fh.flush()
        proc=subprocess.Popen(cmd,stdout=fh,stderr=fh,start_new_session=True)
        start=time.monotonic();reason=None
        while proc.poll() is None:
            if disk_free(dest.parent)<a.min_free_gb*1024**3:
                reason='Free space below reserve';break
            if dest.exists() and dest.stat().st_size>a.max_download_gb*1024**3:
                reason='Compressed FASTA exceeds --max-download-gb';break
            if a.ftp_timeout and time.monotonic()-start>a.ftp_timeout:
                reason='FTP transfer exceeds --ftp-timeout';break
            time.sleep(5)
        if reason:
            import signal
            try:os.killpg(proc.pid,signal.SIGKILL)
            except ProcessLookupError:pass
            proc.wait()
            raise RuntimeError(f'{reason}; partial file preserved: {dest}')
        if proc.returncode:
            raise RuntimeError(f'curl exited {proc.returncode}; partial download preserved in {dest}; see {log}')

def _md5_file(path):
    digest=hashlib.md5()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(16*1024*1024),b''):digest.update(block)
    return digest.hexdigest()

def download_ftp_cached_genome(record,a,out,ev):
    """Cache only fully MD5+gzip-verified files; leave partials for true resume."""
    acc=record['accession']
    cache=Path(a.genome_cache).expanduser().resolve() if a.genome_cache else out/'genome_cache'
    root,prefix=_ftp_assembly_url(record,a.ftp_base)
    cdir=cache/acc;cdir.mkdir(parents=True,exist_ok=True)
    gz=cdir/(prefix+'_genomic.fna.gz');part=cdir/(gz.name+'.part')
    checksum=cdir/'md5checksums.txt';marker=cdir/'verified.json'
    log=ev/'ftp_download.log'
    if marker.exists() and gz.is_file():
        saved=read_json(marker)
        if saved.get('md5') and saved.get('size')==gz.stat().st_size:
            # Rehash cached object as safeguard against on-disk changes.
            if _md5_file(gz)==saved['md5']:
                print(f'  Reusing verified cached genome: {gz}',flush=True)
                return gz
        marker.unlink(missing_ok=True)
    url=f'{root}/{quote(gz.name)}'
    checksum_url=f'{root}/md5checksums.txt'
    if not checksum.exists() or not checksum.stat().st_size:
        _curl_fetch(checksum_url,checksum,log,a,resume=False)
    expected=None
    for line in checksum.read_text(errors='replace').splitlines():
        match=re.match(r'^([a-fA-F0-9]{32})\s+\*?(.+?)\s*$',line)
        if match and Path(match.group(2)).name==gz.name:
            expected=match.group(1).lower();break
    if not expected:raise RuntimeError(f'MD5 entry for {gz.name} not found in {checksum}')
    if gz.exists():
        if _md5_file(gz)==expected:
            write_json(marker,{'accession':acc,'file':str(gz),'size':gz.stat().st_size,'md5':expected,'url':url})
            return gz
        gz.rename(part) if not part.exists() else gz.unlink()
    for attempt in range(a.ftp_verify_retries+1):
        if not part.exists():part.touch()
        try:
            _curl_fetch(url,part,log,a,resume=True)
        except RuntimeError as e:
            # 416 or no byte ranges cannot be resumed: do not concatenate mismatched data.
            raise RuntimeError(str(e))
        actual=_md5_file(part)
        if actual==expected:
            try:
                with gzip.open(part,'rb') as f:
                    if f.read(1)!=b'>': raise RuntimeError('Downloaded genome does not begin with FASTA header')
                    while f.read(16*1024*1024):pass
            except (EOFError,OSError) as e:
                raise RuntimeError(f'MD5 valid, but gzip invalid: {e}')
            part.replace(gz)
            write_json(marker,{'accession':acc,'file':str(gz),'size':gz.stat().st_size,'md5':expected,'url':url})
            (ev/'ftp_genome_source.txt').write_text(str(gz)+'\n'+url+'\n')
            return gz
        with log.open('a') as f:f.write(f'MD5 MISMATCH attempt {attempt+1}: expected={expected} got={actual}\n')
        # A complete but corrupt transfer should start fresh, not append.
        part.unlink(missing_ok=True)
    raise RuntimeError(f'FTP genome MD5 mismatch after retries; see {log}; not evidence of gene loss')

def prune_verified_genome_cache(a,out):
    """Bound retained verified genomes, never delete partial downloads."""
    if a.cache_max_gb<=0:return
    cache=Path(a.genome_cache).expanduser().resolve() if a.genome_cache else out/'genome_cache'
    if not cache.exists():return
    genomes=sorted(cache.glob('GC*/*.fna.gz'),key=lambda x:x.stat().st_mtime)
    total=sum(p.stat().st_size for p in genomes)
    limit=int(a.cache_max_gb*1024**3)
    for gz in genomes:
        if total<=limit:break
        size=gz.stat().st_size
        gz.unlink(missing_ok=True)
        (gz.parent/'verified.json').unlink(missing_ok=True)
        total-=size

def read_local_genomes(filename):
    """TSV mapping assembly accession to local FASTA(.gz); optional header."""
    if not filename: return {}
    mapping={}
    with open(filename,encoding='utf-8') as fh:
        for n,line in enumerate(fh,1):
            line=line.strip()
            if not line or line.startswith('#'): continue
            bits=line.split('\t')
            if len(bits)!=2:
                raise ValueError(f'Local-genome map line {n}: expected accession TAB path')
            if bits[0].lower() in ('accession','assembly_accession'):continue
            mapping[bits[0]]=bits[1]
    return mapping

def query_batches(query_file, batch_dir, batch_size):
    batch_dir.mkdir(parents=True,exist_ok=True)
    current=[]; index=0
    for title,seq in fastas(query_file):
        current.append((title,seq))
        if len(current)>=batch_size:
            index+=1; path=batch_dir/f'batch_{index:04d}.fna'; fasta_write(path,current)
            yield path,len(current); current=[]
    if current:
        index+=1;path=batch_dir/f'batch_{index:04d}.fna';fasta_write(path,current)
        yield path,len(current)


def blastn_batch(query, db, output, a, log):
    cmd=['blastn','-task',a.blast_task,'-query',str(query),'-db',str(db),
         '-outfmt','6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen',
         '-evalue',str(a.evalue),'-num_threads',str(a.threads),'-max_target_seqs',str(a.max_target_seqs),
         '-out',str(output)]
    for threads in [a.threads]+([1] if a.threads!=1 else []):
        cmd[cmd.index('-num_threads')+1]=str(threads)
        try:
            r=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,
                             timeout=a.search_timeout)
            if r.returncode==0:return None
            error=f'exit={r.returncode}: {r.stderr[-2000:]}'
        except subprocess.TimeoutExpired:
            error=f'timed out after {a.search_timeout}s at {threads} threads'
        with log.open('a') as f:f.write(f'{query.name} ({threads} threads): {error}\n')
    output.unlink(missing_ok=True)
    return error


def summarize_hits(ev,allfiles,a):
    """Incrementally aggregate HSPs; raw TSVs stay available for future reanalysis."""
    best={}; subjects=defaultdict(lambda: [0,0,0,0.0,0])
    hsps=0; hit_queries=set()
    for file in allfiles:
        with file.open() as handle:
            for line in handle:
                parts=line.rstrip('\n').split('\t')
                if len(parts)!=14:continue
                try:
                    q,s,pident,length,mis,gaps,qs,qe,ss,se,evalue,bits,qlen,slen=parts
                    length=int(length);qs=int(qs);qe=int(qe);ss=int(ss);se=int(se)
                    qlen=int(qlen);bits=float(bits);pident=float(pident);evalue=float(evalue)
                except ValueError:continue
                hsps+=1;hit_queries.add(q)
                key=(s,q)
                rec={'query':q,'contig':s,'start':min(ss,se),'end':max(ss,se),
                     'strand':'+' if ss<=se else '-', 'identity':pident,
                     'alignment_length':length,'query_length':qlen,'hsp_query_coverage':100*abs(qe-qs+1)/max(1,qlen),
                     'evalue':evalue,'bitscore':bits}
                if key not in best or bits>best[key]['bitscore']:best[key]=rec
                v=subjects[s];v[0]+=1;v[1]=min(v[1],ss,se) if v[0]>1 else min(ss,se)
                v[2]=max(v[2],ss,se);v[3]=max(v[3],bits);v[4]+=length
    ranked=sorted(best.values(),key=lambda x:x['bitscore'],reverse=True)
    columns=['query','contig','start','end','strand','identity','alignment_length','query_length',
             'hsp_query_coverage','evalue','bitscore']
    with (ev/'best_hsp_per_query_contig.tsv').open('w',newline='') as handle:
        w=csv.DictWriter(handle,fieldnames=columns,delimiter='\t');w.writeheader()
        for rec in ranked:w.writerow(rec)
    with (ev/'contig_summary.tsv').open('w',newline='') as handle:
        w=csv.writer(handle,delimiter='\t');w.writerow(['contig','hsps','minimum_position','maximum_position','max_bitscore','sum_aligned_bases'])
        for contig,v in sorted(subjects.items(),key=lambda kv:kv[1][3],reverse=True):w.writerow([contig]+v)
    return {'hsp_count':hsps,'queries_with_hits':len(hit_queries),'contigs_with_hits':len(subjects),
            'best_hit':ranked[0] if ranked else None,'top_hits':ranked[:15]}


def write_reports(out,records,total,a):
    fields=['species','accession','level','status','complete','queries_total','queries_completed','queries_with_hits',
            'hsp_count','contigs_with_hits','top_contig','top_start','top_end','top_identity','top_bitscore','error']
    with (out/'results.tsv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader()
        for r in records:
            h=r.get('best_hit') or {}; w.writerow(dict(species=r['species'],accession=r['accession'],level=r.get('level',''),
                status=r.get('status',''),complete=r.get('complete',False),queries_total=r.get('queries_total',total),
                queries_completed=r.get('queries_completed',0),queries_with_hits=r.get('queries_with_hits',0),
                hsp_count=r.get('hsp_count',0),contigs_with_hits=r.get('contigs_with_hits',0),
                top_contig=h.get('contig',''),top_start=h.get('start',''),top_end=h.get('end',''),
                top_identity=h.get('identity',''),top_bitscore=h.get('bitscore',''),error=r.get('error','')))
    write_json(out/'results.json',records)
    counts=Counter(r.get('status','not_started') for r in records)
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig,ax=plt.subplots(figsize=(8,4));names=list(counts);values=[counts[x] for x in names]
        ax.barh(names,values);ax.set_xlabel('Assemblies');ax.set_title(f'{a.gene}: BLASTN screening status')
        fig.tight_layout();fig.savefig(out/'status.png',dpi=160);plt.close(fig)
        finished=[r for r in records if r.get('complete')]
        fig,ax=plt.subplots(figsize=(8,4));ax.hist([r.get('queries_with_hits',0) for r in finished],bins=min(25,max(1,len(finished))))
        ax.set_xlabel('Ortholog transcript queries with a BLASTN hit');ax.set_ylabel('Assemblies')
        ax.set_title('Query-hit distribution among completed searches');fig.tight_layout();fig.savefig(out/'query_hits.png',dpi=160);plt.close(fig)
    except ImportError: pass
    rows=[]
    for r in records:
        acc=html.escape(r['accession']); e=html.escape(str(r.get('error',''))[:180])
        best=r.get('best_hit') or {}
        rows.append('<tr><td>'+html.escape(r['species'])+'</td><td><a href="evidence/'+acc+'/result.json">'+acc+'</a></td><td>'+html.escape(r.get('status',''))+'</td><td>'+str(r.get('queries_completed',0))+'/'+str(r.get('queries_total',total))+'</td><td>'+str(r.get('queries_with_hits',0))+'</td><td>'+str(r.get('hsp_count',0))+'</td><td>'+html.escape(str(best.get('contig','')))+'</td><td>'+e+'</td></tr>')
    css='''body{font-family:Inter,Arial,sans-serif;max-width:1350px;margin:30px auto;padding:0 22px;background:#f5f7fb;color:#243044}header,.panel{background:white;border-radius:15px;padding:24px;margin:16px 0;box-shadow:0 4px 22px #d7dfeb66}table{width:100%;border-collapse:collapse;font-size:13px}td,th{padding:10px;border-bottom:1px solid #e1e6ee;text-align:left}th{background:#e9eff9;position:sticky;top:0}tr:hover{background:#f2f6fc}img{max-width:48%;vertical-align:top}a{color:#1558ac}.warn{color:#8b4900}'''
    page=f'''<!doctype html><html><head><meta charset="utf-8"><title>{html.escape(a.gene)} BLASTN genome screen</title><style>{css}</style></head><body><header><h1>{html.escape(a.gene)} | Genome-wide BLASTN evidence</h1><p>{len(records)} of {total} planned assembly searches listed. {html.escape(str(dict(counts)))}</p><p class="warn"><b>Interpretation:</b> No BLASTN hit does not demonstrate gene loss. Divergent exons, pseudogenes, rearrangements, low sequence quality and assembly gaps may prevent detection. This stage uses transcript nucleotide queries only; follow up with translated search, synteny and gene models.</p></header><div class="panel"><img src="status.png"><img src="query_hits.png"></div><div class="panel"><h2>Assembly-level evidence</h2><p>Links open machine-readable per-assembly details. Raw hit tables are under <code>evidence/ACCESSION/</code>.</p><table><thead><tr><th>Species</th><th>Assembly</th><th>Status</th><th>Queries completed</th><th>Queries with hits</th><th>HSPs</th><th>Top contig</th><th>Error</th></tr></thead><tbody>{''.join(rows)}</tbody></table></div></body></html>'''
    (out/'index.html').write_text(page)


def process_assembly(r,a,out,queries,nqueries,locals_map):
    accession=r['accession'];ev=out/'evidence'/accession;ev.mkdir(parents=True,exist_ok=True)
    resultpath=ev/'result.json'
    if a.resume and resultpath.exists():
        prev=read_json(resultpath)
        if prev.get('complete') and prev.get('query_fingerprint')==a.query_fingerprint:
            print('  Reusing completed search',flush=True);return prev
    result={'accession':accession,'species':r['species'],'level':r.get('level',''),
            'status':'technical_failure','complete':False,'queries_total':nqueries,'queries_completed':0,
            'query_fingerprint':a.query_fingerprint}
    batch_dir=ev/'query_batches';db_dir=out/'blastdb_cache'/accession if a.keep_blastdb else None
    try:
        with tempfile.TemporaryDirectory(prefix='gl_bn_',dir=out/'scratch') as td:
            temp=Path(td)
            if accession in locals_map:genome=stage_local_genome(locals_map[accession],temp,a,ev)
            else:
                gz=download_ftp_cached_genome(r,a,out,ev)
                genome=stage_local_genome(gz,temp,a,ev)
            if a.keep_blastdb:
                db_dir.mkdir(parents=True,exist_ok=True);db=db_dir/'genome'
            else:db=temp/'genome_db'
            # Temporary BLAST index creation can require considerable disk space.
            if not (Path(str(db)+'.nhr').exists() or Path(str(db)+'.ndb').exists()):
                with (ev/'makeblastdb.log').open('w') as log:
                    make=subprocess.run(['makeblastdb','-in',str(genome),'-dbtype','nucl','-parse_seqids',
                                         '-out',str(db)],stdout=log,stderr=subprocess.STDOUT)
                if make.returncode:raise RuntimeError(f'makeblastdb failed ({make.returncode}); see makeblastdb.log')
            if not a.keep_blastdb:genome.unlink(missing_ok=True)
            batch_dir.mkdir(exist_ok=True)
            failed=[];successful=[];completed_queries=0
            for batch,count in query_batches(queries,batch_dir,a.query_batch_size):
                output=ev/(batch.stem+'.blastn.tsv'); stamp=ev/(batch.stem+'.ok')
                if a.resume and stamp.exists() and output.exists() and stamp.read_text().strip()==a.query_fingerprint:
                    error=None
                else:
                    output.unlink(missing_ok=True);stamp.unlink(missing_ok=True)
                    error=blastn_batch(batch,db,output,a,ev/'blast_errors.log')
                    if error is None:stamp.write_text(a.query_fingerprint)
                if error:
                    failed.append({'batch':batch.name,'queries':count,'error':error})
                    print(f'  FAILED {batch.name}: {error[:200]}',flush=True)
                else:
                    successful.append(output);completed_queries+=count
                batch.unlink(missing_ok=True)
            result.update(summarize_hits(ev,successful,a))
            result['queries_completed']=completed_queries;result['failed_batches']=failed
            result['complete']=not failed and completed_queries==nqueries
            result['status']=('hit_detected' if result['hsp_count'] else 'no_blastn_hit') if result['complete'] else 'incomplete_blastn'
            if failed:result['error']=f'{len(failed)} BLASTN batches failed; see blast_errors.log'
    except Exception as exc:
        result['error']=str(exc);print(f'  ERROR {accession}: {exc}',file=sys.stderr,flush=True)
    finally:
        # Avoid storing failed batch copies forever.
        if batch_dir.exists():shutil.rmtree(batch_dir,ignore_errors=True)
        write_json(resultpath,result)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--gene',default='PINK1');p.add_argument('--group',default='8292')
    p.add_argument('--seed-taxon',default='human');p.add_argument('--out',default=None)
    p.add_argument('--max-species',type=int,default=0);p.add_argument('--all-assemblies',action='store_true')
    p.add_argument('--assembly-level',default='');p.add_argument('--refresh-assemblies',action='store_true')
    p.add_argument('--threads',type=int,default=2);p.add_argument('--resume',action='store_true')
    p.add_argument('--query-batch-size',type=int,default=25);p.add_argument('--blast-task',choices=['blastn','dc-megablast','megablast'],default='blastn')
    p.add_argument('--evalue',type=float,default=0.001);p.add_argument('--max-target-seqs',type=int,default=100)
    p.add_argument('--search-timeout',type=int,default=3600);p.add_argument('--download-timeout',type=int,default=1800)
    p.add_argument('--max-genome-gb',type=float,default=20.0);p.add_argument('--min-free-gb',type=float,default=25.)
    p.add_argument('--max-download-gb',type=float,default=20.);p.add_argument('--cache-max-gb',type=float,default=20.)
    p.add_argument('--genome-cache',default=None);p.add_argument('--local-genomes-tsv',default=None)
    p.add_argument('--ftp-base',default='https://ftp.ncbi.nlm.nih.gov');p.add_argument('--ftp-retries',type=int,default=20)
    p.add_argument('--ftp-verify-retries',type=int,default=2);p.add_argument('--ftp-timeout',type=int,default=0)
    p.add_argument('--keep-blastdb',action='store_true',help='Preserve ALL genome BLAST indexes; requires huge disk space')
    a=p.parse_args()
    for cmd in ('datasets','curl','makeblastdb','blastn'):exe(cmd)
    if a.query_batch_size<1:raise SystemExit('Batch size must be >=1')
    if a.threads<1:raise SystemExit('Threads must be >=1')
    out=Path(a.out or f'{safe(a.gene)}_{safe(a.group)}_blastn').resolve()
    out.mkdir(parents=True,exist_ok=True);(out/'scratch').mkdir(exist_ok=True)
    a.genome_cache=str(Path(a.genome_cache).resolve()) if a.genome_cache else str((out/'genome_cache').resolve())
    write_json(out/'run_parameters.json',vars(a))
    proteins,rna,meta=get_orthologs(a,out)
    if not rna.exists() or not rna.stat().st_size:raise SystemExit('NCBI returned no ortholog transcript FASTA')
    queries=out/'orthologs'/'all_unique_transcript_queries.fna'
    nqueries=selected_queries(rna,queries,0,1)
    a.query_fingerprint=hashlib.sha256(queries.read_bytes()+f'{a.blast_task}/{a.evalue}/{a.max_target_seqs}/{a.query_batch_size}'.encode()).hexdigest()
    print(f'Loaded {nqueries} unique transcripts (all queries; no subsampling). Protein orthologs saved for follow-up.',flush=True)
    assemblies=get_assemblies(a,out)
    print(f'Found {len(assemblies)} assemblies. Output: {out}',flush=True)
    locals_map=read_local_genomes(a.local_genomes_tsv)
    results=[]
    for i,r in enumerate(assemblies,1):
        if disk_free(out)<a.min_free_gb*1024**3:
            print('Low disk space, stopping before next assembly',file=sys.stderr,flush=True);break
        print(f'[{i}/{len(assemblies)}] {r["species"]} {r["accession"]}',flush=True)
        res=process_assembly(r,a,out,queries,nqueries,locals_map)
        results.append(res);write_reports(out,results,len(assemblies),a)
        prune_verified_genome_cache(a,out)
        print(f' -> {res["status"]} ({res.get("queries_completed",0)}/{nqueries} queries)',flush=True)
    print(f'Done. Report: {out}/index.html',flush=True)

if __name__=='__main__':main()
