#!/usr/bin/env python3
"""Low-disk vertebrate gene-loss screening via NCBI Datasets + BLAST + splice aligners.

Requires Python >=3.10, NCBI datasets CLI, blastn, tblastn, makeblastdb,
blastdbcmd, miniprot, exonerate, spaln (Spaln3), and matplotlib.

WARNING: no-hit is not proof of deletion. This pipeline does not establish
synteny and does not distinguish paralogs rigorously. Review every candidate.
"""
import argparse, csv, gzip, html, json, os, re, shutil, subprocess, sys, tempfile, time, zipfile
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


def selected_queries(source,dest,max_queries, min_len):
    # One query per distinct sequence, unless explicit cap requested.
    seen=set(); rec=[]
    for title,seq in fastas(source):
        if len(seq)<min_len or seq in seen:continue
        seen.add(seq);rec.append((title.split()[0],seq))
        if max_queries and len(rec)>=max_queries:break
    fasta_write(dest,rec)
    return len(rec)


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


def run_blast(genome,pr,rna,ev,a):
    prefix=ev/'blastdb'
    run(['makeblastdb','-in',genome,'-dbtype','nucl','-parse_seqids','-out',prefix],stdout=open(ev/'makeblastdb.log','w'))
    fmt='6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen'
    for name,query in [('tblastn',pr),('blastn',rna)]:
        f=ev/f'{name}.tsv'
        if query.exists() and query.stat().st_size:
            with open(f,'w') as o:
                cmd=[name,'-query',query,'-db',prefix,'-outfmt',fmt,'-evalue',str(a.evalue),
                     '-num_threads',str(a.threads),'-max_target_seqs',str(a.max_target_seqs)]
                if name=='blastn':cmd+=['-task','dc-megablast']
                run(cmd,stdout=o,timeout=a.search_timeout)
    rows=blast_rows(ev/'tblastn.tsv','tblastn')+blast_rows(ev/'blastn.tsv','blastn')
    rows.sort(key=lambda r:r['bitscore'],reverse=True)
    return rows,prefix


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


def process_one(r,a,out,proteins,rna):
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
            run(['datasets','download','genome','accession',acc,'--include','genome',
                 '--filename',z],timeout=a.download_timeout)
            if z.stat().st_size>a.max_genome_gb*1024**3:
                raise RuntimeError('compressed genome download larger than --max-genome-gb')
            files=archive_extract(z,stage,a.max_genome_gb)
            z.unlink(missing_ok=True)
            genomes=[p for p in files if p.suffix=='.fna' and 'genomic' in p.name.lower()]
            if not genomes:genomes=[p for p in files if p.suffix=='.fna']
            if not genomes:raise RuntimeError('no genome FASTA in downloaded package')
            genome=genomes[0]
            rows,prefix=run_blast(genome,proteins,rna,ev,a)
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
            result['notes']='Lack of hits is not sufficient evidence of gene loss; synteny not evaluated.'
        except Exception as e:
            result['classification']='Unprocessed / technical failure';result['error']=str(e)
            (ev/'error.txt').write_text(str(e))
            print(f'  ERROR on {acc}: {e}',file=sys.stderr,flush=True)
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
    p.add_argument('--max-protein-queries',type=int,default=0,help='0 = all distinct ortholog proteins')
    p.add_argument('--max-rna-queries',type=int,default=0,help='0 = all distinct ortholog RNAs')
    p.add_argument('--max-splice-queries',type=int,default=8)
    p.add_argument('--max-target-seqs',type=int,default=30);p.add_argument('--evalue',type=float,default=1e-3)
    p.add_argument('--keep-loci',action='store_true',help='Preserve locus FASTAs for manual work')
    p.add_argument('--download-timeout',type=int,default=1800);p.add_argument('--search-timeout',type=int,default=3600)
    p.add_argument('--align-timeout',type=int,default=1200)
    a=p.parse_args()
    for x in ('datasets','makeblastdb','blastdbcmd','blastn','tblastn','miniprot','exonerate','spaln'):exe(x)
    try:import matplotlib
    except ImportError:raise SystemExit('Install matplotlib: pip install matplotlib')
    out=Path(a.out or f'{safe(a.gene)}_{safe(a.group)}_screen').resolve()
    out.mkdir(parents=True,exist_ok=True);(out/'scratch').mkdir(exist_ok=True)
    write_json(out/'run_parameters.json',vars(a))
    prot,rna,meta=get_orthologs(a,out)
    qp=out/'orthologs'/'selected_proteins.faa';qr=out/'orthologs'/'selected_rna.fna'
    nprot=selected_queries(prot,qp,a.max_protein_queries,40)
    nrna=selected_queries(rna,qr,a.max_rna_queries,100) if rna.exists() else 0
    print(f'Queries: {nprot} unique proteins, {nrna} unique transcripts',flush=True)
    if not nprot:raise SystemExit('No usable protein queries')
    species=get_assemblies(a,out)
    print(f'Found {len(species)} assemblies. Output: {out}',flush=True)
    results=[]
    for i,r in enumerate(species,1):
        if disk_free(out)/1024**3 < a.min_free_gb:
            print('Disk free threshold reached; stopping safely',file=sys.stderr);break
        print(f'[{i}/{len(species)}] {r["species"]} {r["accession"]}',flush=True)
        result=process_one(r,a,out,qp,qr)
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
