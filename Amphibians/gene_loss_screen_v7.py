#!/usr/bin/env python3
"""Low-disk vertebrate gene-loss screening via NCBI Datasets + BLAST + splice aligners.

Requires Python >=3.10, NCBI datasets CLI, blastn, tblastn, makeblastdb,
blastdbcmd, miniprot, exonerate, spaln (Spaln3), and matplotlib.

WARNING: no-hit is not proof of deletion. Supply independently determined syntenic intervals; this pipeline does not infer
synteny and does not distinguish paralogs rigorously. Review every candidate.
"""
import argparse
import hashlib
from urllib.parse import quote
import gzip, csv, gzip, html, json, os, re, shutil, subprocess, sys, tempfile, time, zipfile, math
from collections import defaultdict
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


def archive_extract(zpath, out, allow_gb):
    """Stream only needed files, rejecting oversized extracted files and unsafe paths."""
    with zipfile.ZipFile(zpath) as z:
        choices=[]
        for i in z.infolist():
            if i.is_dir():continue
            if '..' in Path(i.filename).parts:continue
            if i.filename.lower().endswith(('.fna','.faa','.gff','.gff3','.jsonl')):
                choices.append(i)
        needed=sum(i.file_size for i in choices)
        if needed>allow_gb*1024**3:
            raise RuntimeError(f'uncompressed required data {needed/1e9:.2f} GB exceeds --max-genome-gb {allow_gb}')
        for info in choices:
            dest=out/Path(info.filename).name
            with z.open(info) as src,open(dest,'wb') as dst:shutil.copyfileobj(src,dst,1024*1024)
    return [out/Path(x.filename).name for x in choices]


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


def headers_to_query_ids(fpath):
    return {h.split()[0]:h for h,s in fastas(fpath)}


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


def download_genome_bounded(acc,z,a):
    """Enforce a compressed ZIP cap while NCBI Datasets is downloading."""
    cmd=['datasets','download','genome','accession',acc,'--include','genome',
         '--filename',str(z)]
    max_bytes=int(a.max_download_gb*1024**3)
    for attempt in range(a.download_retries+1):
        z.unlink(missing_ok=True)
        log=z.parent/f'datasets_download_attempt_{attempt+1}.log'
        with log.open('w') as lf:
            proc=subprocess.Popen(cmd,stdout=lf,stderr=subprocess.STDOUT,
                                  start_new_session=True)
            start=time.monotonic();reason=None
            while proc.poll() is None:
                if z.exists() and z.stat().st_size>max_bytes:
                    reason=f'Compressed download exceeded {a.max_download_gb} GiB limit'
                    break
                if time.monotonic()-start>a.download_timeout:
                    reason=f'NCBI download exceeded {a.download_timeout}s timeout'
                    break
                if disk_free(z.parent)<a.min_free_gb*1024**3:
                    reason='Insufficient scratch disk during download'
                    break
                time.sleep(2)
            if reason:
                import signal
                try: os.killpg(proc.pid,signal.SIGKILL)
                except ProcessLookupError: pass
                proc.wait()
            elif proc.returncode:
                reason=f'NCBI Datasets exited {proc.returncode}'
        if reason is None:
            try:
                with zipfile.ZipFile(z) as f:
                    if not f.infolist():raise zipfile.BadZipFile('empty ZIP archive')
                return
            except (zipfile.BadZipFile,OSError) as e:
                reason=f'Invalid or incomplete NCBI ZIP: {e}'
        # Preserve the diagnostic but never retain a multi-GB broken archive.
        if attempt==a.download_retries or 'exceeded' in reason or 'Insufficient' in reason:
            z.unlink(missing_ok=True)
            raise RuntimeError(reason+f'; see {log.name}')
        z.unlink(missing_ok=True)
        time.sleep(2*(attempt+1))



def download_dehydrated_genome(acc,stage,a,ev):
    """Fallback: small metadata ZIP, rehydrate required genome FASTA only.

    No giant re-packed ZIP is created. The caller processes the FASTA directly.
    """
    package=stage/'dehydrated.zip'
    target=stage/'hydrated'
    cmd=['datasets','download','genome','accession',acc,'--include','genome',
         '--dehydrated','--filename',str(package)]
    log=ev/'datasets_dehydrated.log'
    with log.open('w') as f:
        cp=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,
                          timeout=a.download_timeout)
    if cp.returncode:
        raise RuntimeError(f'Dehydrated metadata download failed (exit {cp.returncode}); see {log.name}')
    try:
        with zipfile.ZipFile(package) as z:
            for info in z.infolist():
                dest=(target/info.filename).resolve()
                if not dest.is_relative_to(target.resolve()):
                    raise RuntimeError('Unsafe path in dehydrated ZIP')
            z.extractall(target)
    except (OSError,zipfile.BadZipFile) as e:
        raise RuntimeError(f'Dehydrated ZIP invalid: {e}')
    package.unlink(missing_ok=True)
    cmd=['datasets','rehydrate','--directory',str(target)]
    log=ev/'datasets_rehydrate.log'
    with log.open('w') as f:
        proc=subprocess.Popen(cmd,stdout=f,stderr=subprocess.STDOUT,start_new_session=True)
        start=time.monotonic();reason=None
        while proc.poll() is None:
            # Approximate bounded disk usage, checking every 3 seconds. Also
            # retain a minimum free-disk reserve for BLAST indexes.
            if time.monotonic()-start>a.download_timeout:
                reason='Rehydration timed out';break
            if disk_free(stage)<a.min_free_gb*1024**3:
                reason='Rehydration stopped to preserve free disk';break
            total=sum(p.stat().st_size for p in target.rglob('*') if p.is_file())
            if total>a.max_genome_gb*1024**3:
                reason='Rehydrated package exceeded --max-genome-gb';break
            time.sleep(3)
        if reason:
            import signal
            try:os.killpg(proc.pid,signal.SIGKILL)
            except ProcessLookupError:pass
            proc.wait()
            raise RuntimeError(reason+f'; see {log.name}')
        if proc.returncode:
            raise RuntimeError(f'Rehydration exited {proc.returncode}; see {log.name}')
    candidates=list(target.rglob('*.fna'))
    candidates=[x for x in candidates if x.stat().st_size>0]
    if not candidates:raise RuntimeError('Rehydration yielded no nonempty genome FASTA')
    candidates.sort(key=lambda p:('genomic' not in p.name.lower(),-p.stat().st_size))
    return candidates[0]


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


def blast_rows(path,method):
    if not path.exists():return []
    out=[]
    with path.open() as f:
        for line in f:
            p=line.rstrip().split('\t')
            if len(p)<12:continue
            try:
                q,s,ident,alen,qstart,qend,sstart,send,evalue,bits,qlen,slen=p[:12]
                qlen=float(qlen);alen=int(alen)
                # Approximate HSP coverage, not unioned full-gene coverage.
                out.append({'method':method,'query':q,'contig':s,'identity':float(ident),
                    'length':alen,'qstart':int(qstart),'qend':int(qend),'start':min(int(sstart),int(send)),
                    'end':max(int(sstart),int(send)),'strand':'+' if int(sstart)<=int(send) else '-',
                    'evalue':float(evalue),'bitscore':float(bits),'query_length':int(qlen),
                    'hsp_coverage':100*abs(int(qend)-int(qstart)+1)/max(1,qlen)})
            except (ValueError,IndexError):continue
    return out


def read_synteny_bed(path):
    """TSV: accession, contig, start, end; 1-based inclusive coordinates."""
    windows=defaultdict(list)
    if not path: return windows
    with open(path, newline='') as f:
        rd=csv.DictReader(f, delimiter='\t')
        required={'accession','contig','start','end'}
        if not required.issubset(rd.fieldnames or []):
            raise ValueError('Synteny TSV needs accession, contig, start, end columns')
        for row in rd:
            a,b=int(row['start']),int(row['end'])
            if a<1 or b<a: raise ValueError(f'Invalid synteny coordinates: {row}')
            windows[row['accession']].append(dict(row, start=a, end=b))
    return windows


def extract_syntenic_windows(db, windows, destination):
    """Extract verified candidate intervals from the genomic BLAST database."""
    count=0
    with destination.open('w') as out:
        for i,w in enumerate(windows,1):
            cmd=['blastdbcmd','-db',str(db),'-entry',w['contig'],
                 '-range',f"{w['start']}-{w['end']}"]
            proc=run(cmd,check=False,timeout=600)
            if proc.returncode or not proc.stdout.startswith('>'):
                raise RuntimeError(f"Cannot extract syntenic interval {w}: {proc.stderr[-500:]}")
            # Preserve original contig and coordinate mapping in FASTA identifier.
            seq=''.join(x.strip() for x in proc.stdout.splitlines()[1:])
            out.write(f">syn{i}\n")
            for off in range(0,len(seq),80):out.write(seq[off:off+80]+'\n')
            count+=1
    return count


def batched_fasta(source, work, batch_size):
    """Yield query FASTA chunks without retaining the complete query set in RAM."""
    current=[];idx=0
    for title,seq in fastas(source):
        if not seq:continue
        current.append((title.split()[0],seq))
        if len(current)>=batch_size:
            idx+=1;f=work/f'query_{idx:04d}.fa';fasta_write(f,current)
            yield f;f.unlink(missing_ok=True);current=[]
    if current:
        idx+=1;f=work/f'query_{idx:04d}.fa';fasta_write(f,current)
        yield f;f.unlink(missing_ok=True)


def execute_search(db, proteins, rna, ev, a, stage_name):
    """All unique protein and RNA queries against the specified NUCL genome DB."""
    fmt='6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen'
    status={}; allrows=[]
    with tempfile.TemporaryDirectory(prefix='query_batches_',dir=ev.parent.parent/'scratch') as tmp:
        work=Path(tmp)
        for method,source in [('tblastn',proteins),('blastn',rna)]:
            if not source.exists() or source.stat().st_size==0:
                status[method]='no_queries';continue
            combined=ev/f'{stage_name}_{method}.tsv'
            batches=0;failed=0;errors=[]
            with combined.open('w') as output:
                for batch in batched_fasta(source,work,a.query_batch_size):
                    batches+=1
                    cmd=[method,'-query',str(batch),'-db',str(db),'-outfmt',fmt,
                         '-evalue',str(a.evalue),'-num_threads',str(a.threads),
                         '-max_target_seqs',str(a.max_target_seqs)]
                    if method=='blastn':cmd+=['-task','dc-megablast']
                    # Output is streamed, not accumulated in process memory.
                    try:
                        with tempfile.TemporaryFile(mode='w+t') as buf:
                            run(cmd,stdout=buf,timeout=a.search_timeout)
                            buf.seek(0);shutil.copyfileobj(buf,output)
                    except Exception as exc:
                        failed+=1;errors.append({'batch':batches,'error':str(exc)})
                        print(f'  {stage_name} {method} batch {batches} failed: {exc}',file=sys.stderr,flush=True)
            status[method]={'total_batches':batches,'failed_batches':failed,'complete':failed==0 and batches>0}
            if errors:write_json(ev/f'{stage_name}_{method}_errors.json',errors)
            allrows+=blast_rows(combined,method)
    write_json(ev/f'{stage_name}_search_status.json',status)
    return allrows,status


def run_staged_blast(genome, proteins, rna, ev, a, windows):
    prefix=ev/'blastdb'
    with open(ev/'makeblastdb.log','w') as log:
        run(['makeblastdb','-in',str(genome),'-dbtype','nucl','-parse_seqids','-out',str(prefix)],stdout=log,timeout=a.search_timeout)
    evidence={'synteny_intervals':windows,'stages':{}}
    syntenic_rows=[]
    if windows:
        local=ev/'syntenic_regions.fna'
        try:
            extract_syntenic_windows(prefix,windows,local)
            localdb=ev/'syntenydb'
            with open(ev/'make_syntenydb.log','w') as log:
                run(['makeblastdb','-in',str(local),'-dbtype','nucl','-out',str(localdb)],stdout=log,timeout=a.search_timeout)
            syntenic_rows,st=execute_search(localdb,proteins,rna,ev,a,'synteny')
            evidence['stages']['synteny']=st
        except Exception as exc:
            evidence['stages']['synteny']={'error':str(exc)}
            print(f'  Synteny search failed, escalating to whole-genome search: {exc}',file=sys.stderr,flush=True)
        finally:
            local.unlink(missing_ok=True)
            for x in ev.glob('syntenydb.*'):x.unlink(missing_ok=True)
    else:
        evidence['stages']['synteny']={'status':'not available; no verified intervals provided'}
    # A local hit should not stop a genome-wide search unless it is convincingly homologous
    # and BOTH local search programs completed all batches.
    local_status=evidence['stages']['synteny']
    full_local=isinstance(local_status,dict) and all(isinstance(local_status.get(t),dict) and local_status[t].get('complete') for t in ('tblastn','blastn'))
    convincing=any((r['method']=='tblastn' and r['identity']>=45 and r['hsp_coverage']>=65)
                   or (r['method']=='blastn' and r['identity']>=70 and r['hsp_coverage']>=65)
                   for r in syntenic_rows)
    if full_local and convincing and not a.always_genome_wide:
        # Translate local synthetic FASTA offsets back to real contig coordinates.
        rows=[]
        for hit in syntenic_rows:
            match=re.fullmatch(r'syn(\d+)',hit['contig'])
            if not match:continue
            idx=int(match.group(1))-1
            if idx<0 or idx>=len(windows):continue
            interval=windows[idx]
            mapped=dict(hit)
            mapped['contig']=interval['contig']
            mapped['start']=interval['start']+hit['start']-1
            mapped['end']=interval['start']+hit['end']-1
            rows.append(mapped)
        evidence['stages']['genome']={'status':'skipped: credible syntenic hit and both local methods complete'}
        search_complete=True
    else:
        print('  Whole-genome fallback: all ortholog queries against complete genome NUCL BLAST DB',flush=True)
        rows,st=execute_search(prefix,proteins,rna,ev,a,'genome')
        evidence['stages']['genome']=st
        search_complete=all(st.get(m,{}).get('complete',False) for m in ('tblastn','blastn'))
    write_json(ev/'search_strategy.json',evidence)
    rows.sort(key=lambda r:r['bitscore'],reverse=True)
    return rows,prefix,evidence,search_complete

def choose_loci(rows,flank,limit):
    grouped=defaultdict(list)
    for x in rows:grouped[x['contig']].append(x)
    loci=[]
    for contig,rr in grouped.items():
        rr.sort(key=lambda x:x['start']);clusters=[]
        for r in rr:
            if clusters and r['start'] <= clusters[-1]['end']+flank:
                c=clusters[-1];c['end']=max(c['end'],r['end']);c['hits'].append(r)
            else:clusters.append({'contig':contig,'start':r['start'],'end':r['end'],'hits':[r]})
        loci+=clusters
    loci.sort(key=lambda x:max(y['bitscore'] for y in x['hits']),reverse=True)
    return loci[:limit]


def extract_region(prefix,locus,ev,index,flank):
    st=max(1,locus['start']-flank);en=locus['end']+flank
    region=ev/f'locus_{index:02d}.fna'
    # Region is addressed by full contig name, but IDs typically lack whitespace.
    entry=locus['contig']
    with open(region,'w') as o:
        run(['blastdbcmd','-db',prefix,'-entry',entry,'-range',f'{st}-{en}'],stdout=o)
    locus['region_start']=st;locus['region_end']=en
    return region


def subset_fasta(source,dest,ids,limit):
    # Query IDs are drawn from evidence at this locus, best HSP first.
    ids=list(dict.fromkeys(ids))[:limit]
    wanted=set(ids)
    seqs=[(h.split()[0],s) for h,s in fastas(source) if h.split()[0] in wanted]
    fasta_write(dest,seqs)
    return len(seqs)


def run_splice(region,proteins,rna,ev,i,a):
    tests=[('miniprot',['miniprot','-I','-u','-t',str(a.threads),'--gff',region,proteins],'.gff3'),
           ('exonerate',['exonerate','--model','protein2genome','--showalignment','no',
                         '--showvulgar','no','--showtargetgff','yes','--showquerygff','no',
                         '--bestn','5',proteins,region],'.txt'),
           ('spaln',['spaln','-Q7','-O0','-TG','-pq',region,proteins],'.gff3')]
    if rna.exists() and rna.stat().st_size:
        tests.append(('spaln_rna',['spaln','-Q7','-O0','-TG','-pq',region,rna],'.gff3'))
    summaries=[]
    for name,cmd,ext in tests:
        path=ev/f'locus_{i:02d}_{name}{ext}'
        status='ok'
        try:
            with open(path,'w') as o:run(cmd,stdout=o,timeout=a.align_timeout)
        except Exception as e:
            status=f'error: {str(e)[:160]}'
            (ev/f'locus_{i:02d}_{name}.error.txt').write_text(str(e))
        summaries.append({'tool':name,'status':status,'file':path.name,'bytes':path.stat().st_size if path.exists() else 0})
    return summaries


def parse_splice(path):
    # Summarize exon/CDS residues and evidence of locus alignment, not coding integrity.
    cds=[];genes=0;frameshifts=0
    if not path.exists():return {}
    for line in path.open(errors='replace'):
        if line.startswith('#') or not line.strip():continue
        cols=line.rstrip().split('\t')
        if len(cols)<9:continue
        ft=cols[2].lower()
        if ft in ('cds','exon'):
            try:cds.append((cols[0],int(cols[3]),int(cols[4]),cols[6]))
            except ValueError:pass
        if ft in ('mrna','gene'):genes+=1
        if 'frameshift' in line.lower():frameshifts+=1
    # Sum of CDS feature lengths may double-count multiple isoforms.
    return {'features':len(cds),'aligned_nt_unmerged':sum(y-x+1 for _,x,y,_ in cds),
            'models':genes,'frameshift_mentions':frameshifts}


def classify(rows,loci,annotated=False):
    if annotated:return 'Annotated gene and sequence evidence'
    if not rows:return 'Not detected (NOT confirmed loss)'
    best=max(rows,key=lambda r:r['bitscore'])
    if best['method']=='tblastn' and best['hsp_coverage']>=65 and best['identity']>=45:
        return 'Substantial protein homology; inspect gene model'
    if best['method']=='blastn' and best['hsp_coverage']>=65 and best['identity']>=70:
        return 'Substantial transcript homology; inspect locus'
    return 'Partial / ambiguous sequence evidence'


def plot_results(out,results):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from collections import Counter
    counts=Counter(r.get('classification','Unprocessed') for r in results)
    fig,ax=plt.subplots(figsize=(10,4.3));labels=list(counts)
    ax.barh(range(len(labels)),[counts[k] for k in labels],color=plt.cm.viridis([i/max(1,len(labels)-1) for i in range(len(labels))]))
    ax.set_yticks(range(len(labels)),labels=labels);ax.invert_yaxis()
    ax.set_xlabel('Assemblies');ax.set_title('Screening status, not validated evolutionary loss');fig.tight_layout()
    fig.savefig(out/'status.png',dpi=170);plt.close(fig)
    sample=[r for r in results if r.get('best_hit')][:60]
    if sample:
        fig,ax=plt.subplots(figsize=(10,max(4,0.27*len(sample))))
        y=list(range(len(sample)))
        ax.barh(y,[r['best_hit']['hsp_coverage'] for r in sample],color='#327aa8')
        ax.set_yticks(y,[r['species'][:32] for r in sample],fontsize=8);ax.invert_yaxis()
        ax.set_xlim(0,105);ax.set_xlabel('Best single HSP query coverage (%)')
        ax.set_title('Single-HSP coverage: lower bound; not locus-wide protein coverage')
        fig.tight_layout();fig.savefig(out/'coverage.png',dpi=160);plt.close(fig)


def report(out,results,args):
    counts=defaultdict(int)
    for r in results:counts[r.get('classification','Unprocessed')]+=1
    stats=''.join(f'<div class="stat"><strong>{n}</strong><small>{html.escape(k)}</small></div>' for k,n in counts.items())
    trs=[]
    for r in results:
        ev=r.get('evidence_folder')
        links=(f'<a href="{html.escape(ev)}/">evidence</a>' if ev else '')
        hit=r.get('best_hit') or {}
        locus=f"{hit.get('contig','')}:{hit.get('start','')}-{hit.get('end','')}" if hit else 'none'
        ncbi=f'<a target="_blank" href="https://www.ncbi.nlm.nih.gov/datasets/genome/{html.escape(r["accession"])}">{html.escape(r["accession"])}</a>'
        trs.append('<tr>'+''.join(f'<td>{v}</td>' for v in [html.escape(r['species']),ncbi,
          html.escape(r.get('level','')),html.escape(r.get('classification','')),
          html.escape(locus),html.escape(str(hit.get('identity',''))),
          html.escape(str(round(hit.get('hsp_coverage',0),1))) if hit else '',links])+'</tr>')
    desc=('A candidate locus or a missing BLAST hit does not confirm orthology, intact coding capacity, '
          'or evolutionary loss. Confirm via reciprocal similarity, flanking-gene synteny, assembly gap checks, '
          'coverage/long reads and preferably independent assemblies.')
    src=f'''<!doctype html><html><head><meta charset="utf-8"><title>{html.escape(args.gene)} gene screen</title>
<style>body{{background:#f3f6fb;color:#1d2b40;font:15px system-ui;margin:0}}main{{max-width:1350px;margin:auto;padding:34px}}h1{{font-size:36px}}.sub{{color:#536579}}.stats{{display:flex;flex-wrap:wrap;gap:12px}}.stat{{background:white;border:1px solid #dce4ef;border-radius:12px;padding:16px;min-width:160px;flex:1}}.stat strong{{display:block;font-size:24px}}.stat small{{color:#536579}}.panel{{background:white;border:1px solid #dce4ef;border-radius:14px;padding:20px;margin-top:19px}}table{{border-collapse:collapse;width:100%;font-size:12px}}th,td{{padding:10px;border-bottom:1px solid #e4e9f1;text-align:left}}th{{background:#edf3f9;position:sticky;top:0}}tr:hover{{background:#f8fbff}}.scroll{{overflow:auto;max-height:650px}}img{{max-width:100%}}.warning{{border-left:5px solid #cf9035;padding:13px;background:#fff8eb}}a{{color:#1866a2}}</style></head><body><main><h1>🧬 {html.escape(args.gene)} · comparative genome screen</h1>
<p class="sub">Taxon: {html.escape(args.group)} · {len(results)} assemblies processed · generated {time.strftime('%Y-%m-%d %H:%M:%S')}</p>
<div class="stats">{stats}</div><div class="panel warning"><b>Interpretation boundary.</b> {html.escape(desc)}</div>
<div class="panel"><h2>Detection outcomes</h2><img src="status.png"></div>
<div class="panel"><h2>Sequence evidence</h2>{'<img src="coverage.png">' if (out/'coverage.png').exists() else '<p>No hits recovered.</p>'}</div>
<div class="panel"><h2>Assembly-by-assembly evidence</h2><div class="scroll"><table><thead><tr>{''.join('<th>'+x+'</th>' for x in ['Species','Assembly','Level','Assessment','Best HSP locus','Identity %','HSP coverage %','Evidence'])}</tr></thead><tbody>{''.join(trs)}</tbody></table></div></div>
<div class="panel"><h2>Methods and caveats</h2><p>NCBI Datasets ortholog proteins and transcripts are used as queries. BLAST provides candidate HSPs. The highest-ranking loci are extracted with flanks and aligned using miniprot, Exonerate and Spaln. Data are not interpreted as independent evidence when multiple tools align the same homologous segment.</p><p>Results are deliberately conservative: assembly fragmentation, divergence, alternative gene symbols, paralogy, pseudogene remnants, and annotation incompleteness can produce misleading signals. Reported BLAST coverage is the coverage of a single HSP, not aggregated exon coverage.</p></div>
</main></body></html>'''
    (out/'index.html').write_text(src)


def process_one(r,a,out,proteins,rna,synteny,local_genomes):
    acc=r['accession'];ev=out/'evidence'/safe(acc);ev.mkdir(parents=True,exist_ok=True)
    done=ev/'result.json'
    if a.resume and done.exists():
        previous=read_json(done)
        if previous.get('classification')!='Unprocessed / technical failure':return previous
        print(f'  Retrying previously failed assembly {acc}',flush=True)
    result={k:r[k] for k in ('accession','species','taxid','level','name')}
    result['evidence_folder']='evidence/'+safe(acc)
    result['tool_status']={}
    # One genome staged at a time, deleted after every assembly.
    with tempfile.TemporaryDirectory(prefix='gls_',dir=out/'scratch') as tmp:
        stage=Path(tmp);z=stage/'assembly.zip'
        try:
            # Only genome FASTA is fetched, never genome-wide protein/annotation bundles.
            genome=None
            try:
                if acc in local_genomes:
                    print(f'  Using cached local genome for {acc}',flush=True)
                    genome=stage_local_genome(local_genomes[acc],stage,a,ev)
                if genome is None and a.download_mode in ('ftp','auto'):
                    try:
                        source=download_ftp_cached_genome(r,a,out,ev)
                        genome=stage_local_genome(source,stage,a,ev)
                    except Exception as e:
                        if a.download_mode == 'ftp':raise
                        print(f'  FTP cache unavailable ({e}); trying package methods',flush=True)
                if genome is None and a.download_mode not in ('dehydrated','ftp'):
                    try:
                        download_genome_bounded(acc,z,a)
                        if z.stat().st_size>a.max_genome_gb*1024**3:
                            raise RuntimeError('compressed genome exceeds --max-genome-gb')
                        files=archive_extract(z,stage,a.max_genome_gb)
                        genomes=[p for p in files if p.suffix=='.fna' and 'genomic' in p.name.lower()]
                        if not genomes:genomes=[p for p in files if p.suffix=='.fna']
                        if not genomes:raise RuntimeError('No genome FASTA in NCBI ZIP')
                        genome=genomes[0]
                    except Exception as e:
                        if a.download_mode == 'direct':raise
                        print(f'  Direct ZIP download unavailable ({e}); using NCBI dehydrated/rehydrate fallback',flush=True)
                if genome is None:
                    z.unlink(missing_ok=True)
                    genome=download_dehydrated_genome(acc,stage,a,ev)
            finally:
                for log in stage.glob('datasets_download_attempt_*.log'):
                    shutil.copy2(log,ev/log.name)
            z.unlink(missing_ok=True)
            rows,prefix,search_status,search_complete=run_staged_blast(genome,proteins,rna,ev,a,synteny.get(acc,[]))
            result['tool_status'].update(search_status)
            result['blast_hsp_count']=len(rows)
            loci=choose_loci(rows,a.flank,a.max_loci)
            result['loci']=[]
            for i,locus in enumerate(loci,1):
                locus={k:v for k,v in locus.items() if k!='hits'}|{'blast_hsps':len(locus['hits'])}
                try:
                    region=extract_region(prefix,locus,ev,i,a.flank)
                    # Persistent evidence is only a bounded locus region.
                    if region.stat().st_size > a.max_locus_mb*1024**2:
                        region.unlink();locus['error']='locus too large';continue
                    # Splice aligners receive only locally-supported ortholog query sequences,
                    # avoiding full-set Exonerate pairwise explosion.
                    locus_hits=choose_loci(rows,a.flank,a.max_loci)[i-1]['hits']
                    ranked=sorted(locus_hits,key=lambda x:x['bitscore'],reverse=True)
                    local_pr=ev/f'locus_{i:02d}_queries.faa'
                    local_rna=ev/f'locus_{i:02d}_queries.fna'
                    subset_fasta(proteins,local_pr,[h['query'] for h in ranked if h['method']=='tblastn'],a.max_splice_queries)
                    subset_fasta(rna,local_rna,[h['query'] for h in ranked if h['method']=='blastn'],a.max_splice_queries)
                    if not local_pr.stat().st_size:
                        # Protein splice alignment is still useful at RNA-only loci.
                        subset_fasta(proteins,local_pr,[h.split()[0] for h,s in fastas(proteins)],1)
                    summaries=run_splice(region,local_pr,local_rna,ev,i,a)
                    locus['aligners']=summaries
                    locus['spliced_features']={x['tool']:parse_splice(ev/x['file']) for x in summaries if x['file'].endswith('.gff3')}
                    if not a.keep_loci:region.unlink(missing_ok=True)
                except Exception as e:locus['error']=str(e)
                result['loci'].append(locus)
            # Remove several large transient BLAST database index files, preserving hits/alignments.
            for p in ev.glob('blastdb.*'):p.unlink(missing_ok=True)
            best=rows[0] if rows else None
            result['best_hit']=best
            result['classification']=classify(rows,loci)
            if not search_complete:
                result['classification']+=' (incomplete search)'  
            result['notes']='Negative genome searches are not proof of loss. Synteny intervals must be independently validated; local synteny reconstruction is not automated in this release.'
        except Exception as e:
            result['classification']='Unprocessed / technical failure';result['error']=str(e)
            (ev/'error.txt').write_text(str(e))
            print(f'  ERROR on {acc}: {e}',file=sys.stderr,flush=True)
            for lg in sorted(ev.glob('datasets_*.log'))[-3:]:
                try:
                    last=lg.read_text(errors='replace').splitlines()[-8:]
                    if last: print(f'  Last lines of {lg.name}:\n    '+'\n    '.join(last),file=sys.stderr,flush=True)
                except OSError:pass
    # Also clean BLAST indices after exceptions and timeouts.
    for p in ev.glob('blastdb.*'):
        p.unlink(missing_ok=True)
    write_json(done,result)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--gene',default='PINK1');p.add_argument('--group',default='amphibians')
    p.add_argument('--seed-taxon',default='human',help='Taxon that anchors the NCBI ortholog set')
    p.add_argument('--out',default=None);p.add_argument('--max-species',type=int,default=0,help='0 = all represented species')
    p.add_argument('--refresh-assemblies',action='store_true',help='Discard cached assembly discovery and query NCBI again')
    p.add_argument('--all-assemblies',action='store_true',help='Process every assembly, not one best per taxon')
    p.add_argument('--assembly-level',default='',help='e.g. chromosome,scaffold')
    p.add_argument('--threads',type=int,default=2);p.add_argument('--resume',action='store_true')
    p.add_argument('--max-genome-gb',type=float,default=6.,help='Per-genome unpacked FASTA cap; does not hard-cap network transfer')
    p.add_argument('--min-free-gb',type=float,default=8.,help='Stop before next genome when disk is low')
    p.add_argument('--max-loci',type=int,default=3);p.add_argument('--flank',type=int,default=25000)
    p.add_argument('--max-locus-mb',type=float,default=12.)
    p.add_argument('--max-protein-queries',type=int,default=0,help='Diverse protein queries, 0 = all (very slow)')
    p.add_argument('--max-rna-queries',type=int,default=0,help='Diverse transcript queries, 0 = all (very slow)')
    p.add_argument('--max-splice-queries',type=int,default=8)
    p.add_argument('--max-target-seqs',type=int,default=30)
    p.add_argument('--query-batch-size',type=int,default=20,help='All queries used, split into manageable BLAST batches')
    p.add_argument('--synteny-tsv',default=None,help='Optional verified assembly-specific intervals (accession,contig,start,end); 1-based')
    p.add_argument('--always-genome-wide',action='store_true',help='Run whole-genome stage even when syntenic search succeeds');p.add_argument('--evalue',type=float,default=1e-3)
    p.add_argument('--keep-loci',action='store_true',help='Preserve locus FASTAs for manual work')
    p.add_argument('--max-download-gb',type=float,default=4.,help='Hard limit for compressed ZIP download')
    p.add_argument('--download-mode',choices=['auto','direct','dehydrated','ftp'],default='ftp',help='FTP: resumable checksum-verified genome cache; auto: FTP then NCBI package fallback')
    p.add_argument('--local-genomes-tsv',help='Two-column TSV: assembly accession TAB path to cached .fna or .fna.gz; bypass download for those assemblies')
    p.add_argument('--cache-max-gb',type=float,default=20.,help='Max GiB of retained verified compressed FASTAs; 0 disables cache eviction. Partial .part downloads are always preserved')
    p.add_argument('--genome-cache',default=None,help='Persistent verified compressed genome cache (default: OUT/genome_cache)')
    p.add_argument('--ftp-base',default='https://ftp.ncbi.nlm.nih.gov',help='NCBI HTTPS mirror root')
    p.add_argument('--ftp-retries',type=int,default=20,help='curl automatic transfer retries')
    p.add_argument('--ftp-verify-retries',type=int,default=2,help='Restart downloads with failed MD5 validation')
    p.add_argument('--ftp-timeout',type=int,default=0,help='Total FTP download time limit in seconds; 0 means no time limit')
    p.add_argument('--download-retries',type=int,default=1,help='Retries failed NCBI package downloads')
    p.add_argument('--download-timeout',type=int,default=1800);p.add_argument('--search-timeout',type=int,default=3600)
    p.add_argument('--align-timeout',type=int,default=1200)
    a=p.parse_args()
    for x in ('datasets','makeblastdb','blastdbcmd','blastn','tblastn','miniprot','exonerate','spaln'):exe(x)
    if a.download_mode in ('ftp','auto'):exe('curl')
    try:import matplotlib
    except ImportError:raise SystemExit('Install matplotlib: pip install matplotlib')
    out=Path(a.out or f'{safe(a.gene)}_{safe(a.group)}_screen').resolve()
    out.mkdir(parents=True,exist_ok=True);(out/'scratch').mkdir(exist_ok=True)
    write_json(out/'run_parameters.json',vars(a))
    prot,rna,meta=get_orthologs(a,out)
    if a.query_batch_size<1:raise SystemExit('--query-batch-size must be >= 1')
    synteny=read_synteny_bed(a.synteny_tsv)
    local_genomes=read_local_genomes(a.local_genomes_tsv)
    qp=out/'orthologs'/'selected_proteins.faa';qr=out/'orthologs'/'selected_rna.fna'
    nprot=selected_queries(prot,qp,a.max_protein_queries,1)
    nrna=selected_queries(rna,qr,a.max_rna_queries,1) if rna.exists() else 0
    print(f'Queries: {nprot} selected proteins, {nrna} selected transcripts (full ortholog set retained)',flush=True)
    if not nprot:raise SystemExit('No usable protein queries')
    species=get_assemblies(a,out)
    print(f'Found {len(species)} assemblies. Output: {out}',flush=True)
    results=[]
    for i,r in enumerate(species,1):
        if disk_free(out)/1024**3 < a.min_free_gb:
            print('Disk free threshold reached; stopping safely',file=sys.stderr);break
        print(f'[{i}/{len(species)}] {r["species"]} {r["accession"]}',flush=True)
        result=process_one(r,a,out,qp,qr,synteny,local_genomes)
        prune_verified_genome_cache(a,out)
        results.append(result)
        print(' ->',result['classification'],flush=True)
        if result.get('error'):print('    Reason:',result['error'],file=sys.stderr,flush=True)
        write_json(out/'results.json',results)
        with open(out/'results.tsv','w',newline='') as f:
            fields=['species','accession','level','classification','blast_hsp_count','top_contig','top_start','top_end','top_identity','top_hsp_coverage','error']
            w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader()
            for x in results:
                h=x.get('best_hit') or {}
                w.writerow({'species':x['species'],'accession':x['accession'],'level':x.get('level',''),
                   'classification':x['classification'],'blast_hsp_count':x.get('blast_hsp_count',''),
                   'top_contig':h.get('contig',''),'top_start':h.get('start',''),'top_end':h.get('end',''),
                   'top_identity':h.get('identity',''),'top_hsp_coverage':h.get('hsp_coverage',''),
                   'error':x.get('error','')})
        plot_results(out,results);report(out,results,a)
    print(f'Done. Open {out}/index.html',flush=True)

if __name__=='__main__':main()
