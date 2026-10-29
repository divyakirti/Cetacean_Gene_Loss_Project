#!/usr/bin/env python3
"""Calculate CNE-interval-specific divergence from minimap2 PAF cs tags.

The PAF query is expected to be a human flanked CNE sequence. By default the
CNE occupies [query_flank_bp, query_flank_bp + cne_length_bp) in that query.
Coordinates used internally are 0-based, half-open. PAF cs tags are required
for base-level identity/divergence estimates.
"""
import argparse, csv, re, sys
from pathlib import Path

CS_RE = re.compile(r':(\d+)|=([ACGTNacgtn]+)|\*([ACGTNacgtn])([ACGTNacgtn])|\+([ACGTNacgtn]+)|-([ACGTNacgtn]+)|~([acgtn]{2})(\d+)([acgtn]{2})')


def norm(s):
    return re.sub(r'[^a-z0-9]+', '', str(s or '').strip().lower())


def read_tsv(path):
    with open(path, newline='', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def pick(row, names):
    lut = {norm(k): v for k, v in row.items() if k is not None}
    for name in names:
        if norm(name) in lut and str(lut[norm(name)]).strip() != '':
            return str(lut[norm(name)]).strip()
    return ''


def species_key(name):
    # Match species labels such as "Hippopotamus amphibius kiboko" to
    # the existing file "Hippopotamus_amphibius.paf".
    bits = re.findall(r'[A-Za-z0-9]+', str(name))
    return '_'.join(bits[:2]).lower() if len(bits) >= 2 else '_'.join(bits).lower()


def parse_cs(cs):
    """Return operations (kind, query-consuming length, target-consuming length, exact/sub bases)."""
    ops, pos, qsum, tsum = [], 0, 0, 0
    while pos < len(cs):
        m = CS_RE.match(cs, pos)
        if not m:
            raise ValueError(f"Cannot parse cs tag near: {cs[pos:pos+35]!r}")
        g = m.groups()
        if g[0] is not None:       # :length short-form exact match
            n = int(g[0]); ops.append(('M', n, n, n)); qsum += n; tsum += n
        elif g[1] is not None:     # =sequence long-form exact match
            n = len(g[1]); ops.append(('M', n, n, n)); qsum += n; tsum += n
        elif g[2] is not None:     # *queryBase targetBase substitution
            ops.append(('S', 1, 1, 0)); qsum += 1; tsum += 1
        elif g[4] is not None:     # +sequence: insertion in query relative to target
            n = len(g[4]); ops.append(('I', n, 0, 0)); qsum += n
        elif g[5] is not None:     # -sequence: deletion from query / target-only bases
            n = len(g[5]); ops.append(('D', 0, n, 0)); tsum += n
        else:                      # ~donorLengthacceptor: intron skip in target
            n = int(g[7]); ops.append(('N', 0, n, 0)); tsum += n
        pos = m.end()
    return ops, qsum, tsum


def metric_for_hit(hit, cne_start, cne_end):
    qlen, qstart, qend = hit['qlen'], hit['qstart'], hit['qend']
    strand = hit['strand']
    # cs operations traverse the query in alignment orientation. Convert PAF
    # original-query coordinates to that orientation on reverse-strand hits.
    if strand == '-':
        qpos = qlen - qend
        a, b = qlen - cne_end, qlen - cne_start
    else:
        qpos = qstart
        a, b = cne_start, cne_end

    matches = subs = ins = dels = introns = 0
    covered_query = 0
    cne_has_intron = False
    for kind, qc, tc, exact in hit['ops']:
        if kind in ('M', 'S', 'I'):
            overlap = max(0, min(qpos + qc, b) - max(qpos, a))
            if overlap:
                covered_query += overlap
                if kind == 'M': matches += overlap
                elif kind == 'S': subs += overlap
                elif kind == 'I': ins += overlap
            qpos += qc
        elif kind == 'D':
            # Attribute target-only bases to the CNE if the deletion boundary
            # falls inside the CNE interval; boundary at b is excluded.
            if a <= qpos < b:
                dels += tc
            # Query coordinate does not advance.
        elif kind == 'N':
            if a <= qpos < b:
                cne_has_intron = True
                introns += tc
            # Introns are reported separately, never counted as deletions.
    aligned_columns = matches + subs + ins + dels
    identity = (100.0 * matches / aligned_columns) if aligned_columns else None
    divergence = (100.0 * (subs + ins + dels) / aligned_columns) if aligned_columns else None
    coverage = 100.0 * min(covered_query, cne_end-cne_start) / (cne_end-cne_start) if cne_end > cne_start else 0.0
    return {
        'cne_query_start_0based': cne_start, 'cne_query_end_0based': cne_end,
        'strand': strand, 'cne_length_bp': cne_end-cne_start,
        'cne_query_bases_covered': min(covered_query, cne_end-cne_start),
        'cne_coverage_pct': round(coverage, 4),
        'matches_bp': matches, 'substitutions_bp': subs, 'insertions_bp': ins,
        'deletions_bp': dels, 'intron_skip_bp_within_cne': introns,
        'cne_overlaps_intron_skip': 'YES' if cne_has_intron else 'NO',
        'aligned_columns_for_divergence': aligned_columns,
        'identity_pct': round(identity, 4) if identity is not None else '',
        'divergence_pct': round(divergence, 4) if divergence is not None else '',
        'cs_tag_parsed': 'YES'
    }


def load_manifest(path):
    rows = read_tsv(path)
    if not rows:
        raise ValueError('Manifest has no data rows.')
    out=[]
    for i, r in enumerate(rows, 2):
        cid = pick(r, ['cne_id','region_id','cne','region','query_name','query_id','id'])
        if not cid:
            raise ValueError(f'Manifest row {i}: cannot identify CNE ID column. Headers: {list(r)}')
        qname = pick(r, ['query_name','query_id','fasta_id','sequence_id']) or cid
        flank_s = pick(r, ['query_flank_bp','flank_bp','flank','flank_length_bp'])
        length_s = pick(r, ['cne_length_bp','length_bp','region_length_bp','cne_length','length'])
        qs_s = pick(r, ['cne_query_start_0based','query_cne_start_0based','query_start_0based'])
        qe_s = pick(r, ['cne_query_end_0based','query_cne_end_0based','query_end_0based'])
        if qs_s and qe_s:
            qs, qe = int(float(qs_s)), int(float(qe_s))
        else:
            if not length_s:
                # derive from inclusive human coordinates if no length column
                hs = pick(r, ['human_start','start_human','cne_start','start','start_1based'])
                he = pick(r, ['human_end','end_human','cne_end','end','end_1based'])
                if hs and he:
                    length_s = str(int(float(he))-int(float(hs))+1)
            if not length_s:
                raise ValueError(f'Manifest row {i} ({cid}): cannot determine CNE length; headers: {list(r)}')
            flank = int(float(flank_s)) if flank_s else 2000
            qs, qe = flank, flank + int(float(length_s))
        if qe <= qs:
            raise ValueError(f'Manifest row {i} ({cid}): invalid query interval {qs}-{qe}')
        out.append({'cne_id':cid,'query_name':qname,'cne_start':qs,'cne_end':qe,'cne_length':qe-qs,'raw':r})
    return out


def read_pafs(paf_dir):
    paf_files = sorted(Path(paf_dir).glob('*.paf'))
    if not paf_files:
        raise FileNotFoundError(f'No *.paf files found in {paf_dir}')
    by_species={}
    all_hits=[]
    for pf in paf_files:
        skey = species_key(pf.stem)
        with open(pf, encoding='utf-8') as f:
            for ln, line in enumerate(f, 1):
                if not line.strip(): continue
                cols=line.rstrip('\n').split('\t')
                if len(cols) < 12:
                    continue
                tags={}
                for t in cols[12:]:
                    parts=t.split(':',2)
                    if len(parts)==3: tags[parts[0]]=parts[2]
                cs=tags.get('cs','')
                hit={'species_key':skey,'paf_file':pf.name,'line_no':ln,'qname':cols[0],
                     'qlen':int(cols[1]),'qstart':int(cols[2]),'qend':int(cols[3]),
                     'strand':cols[4],'tname':cols[5],'tlen':int(cols[6]),
                     'tstart':int(cols[7]),'tend':int(cols[8]),'nmatch_paf':int(cols[9]),
                     'blocklen_paf':int(cols[10]),'mapq':int(cols[11]),'cs':cs}
                if cs:
                    try:
                        ops, qcons, tcons=parse_cs(cs)
                        hit['ops']=ops; hit['cs_error']=''
                        # Basic consistency audit; reverse strand does not change consumed lengths.
                        hit['cs_consumed_query']=qcons; hit['cs_consumed_target']=tcons
                        hit['cs_consistency']='PASS' if (qcons==hit['qend']-hit['qstart'] and tcons==hit['tend']-hit['tstart']) else 'CHECK'
                    except Exception as e:
                        hit['ops']=[]; hit['cs_error']=str(e); hit['cs_consistency']='PARSE_FAIL'
                else:
                    hit['ops']=[]; hit['cs_error']='PAF record has no cs tag'; hit['cs_consistency']='NO_CS'
                all_hits.append(hit)
                by_species.setdefault(skey,[]).append(hit)
    return by_species, all_hits


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--paf-dir', required=True)
    ap.add_argument('--assemblies', required=True, help='TSV with a species column; used to report species with no hits')
    ap.add_argument('--out', required=True)
    args=ap.parse_args()
    manifest=load_manifest(args.manifest)
    by_species, raw_hits=read_pafs(args.paf_dir)
    assemblies=read_tsv(args.assemblies)
    species=[]
    for r in assemblies:
        s=pick(r,['species','species_name','taxon','organism'])
        if s and s not in species: species.append(s)
    if not species:
        species=sorted({h['paf_file'][:-4].replace('_',' ') for h in raw_hits})
    outdir=Path(args.out); outdir.mkdir(parents=True, exist_ok=True)
    all_hit_rows=[]; best_rows=[]; qc_rows=[]
    for c in manifest:
        for sp in species:
            skey=species_key(sp)
            possible=[h for h in by_species.get(skey,[]) if h['qname']==c['query_name'] or h['qname']==c['cne_id']]
            evaluated=[]
            for h in possible:
                base={'cne_id':c['cne_id'],'species':sp,'paf_file':h['paf_file'],'paf_line':h['line_no'],
                      'query_name':h['qname'],'target_contig':h['tname'],'target_start_0based':h['tstart'],
                      'target_end_0based':h['tend'],'target_strand':h['strand'],'mapq':h['mapq'],
                      'paf_matches_whole_alignment':h['nmatch_paf'],'paf_block_length_whole_alignment':h['blocklen_paf'],
                      'cs_consistency':h.get('cs_consistency',''),'cs_error':h.get('cs_error','')}
                if h.get('cs') and h.get('ops'):
                    met=metric_for_hit(h,c['cne_start'],c['cne_end'])
                    row={**base,**met}
                    if h.get('cs_consistency')!='PASS':
                        row['qc_flag']='CS_CONSUMPTION_MISMATCH'
                    elif met['cne_coverage_pct'] < 99.9:
                        row['qc_flag']='PARTIAL_CNE_COVERAGE'
                    elif met['cne_overlaps_intron_skip']=='YES':
                        row['qc_flag']='CNE_OVERLAPS_INTRON_SKIP_REVIEW'
                    else: row['qc_flag']='PASS'
                else:
                    row={**base,'cne_length_bp':c['cne_length'],'cne_coverage_pct':'','identity_pct':'','divergence_pct':'',
                         'matches_bp':'','substitutions_bp':'','insertions_bp':'','deletions_bp':'','cs_tag_parsed':'NO','qc_flag':'NO_VALID_CS_TAG'}
                all_hit_rows.append(row); evaluated.append(row)
            if not evaluated:
                row={'cne_id':c['cne_id'],'species':sp,'status':'NO_PAF_HIT','cne_length_bp':c['cne_length'],
                     'identity_pct':'','divergence_pct':'','cne_coverage_pct':'','qc_flag':'NO_PAF_HIT'}
                best_rows.append(row); qc_rows.append(row)
            else:
                # Prefer valid parsed cs, then highest CNE coverage, MAPQ, and aligned columns.
                def rank(r):
                    def num(k):
                        try:return float(r.get(k) or 0)
                        except:return 0
                    return (1 if r.get('cs_tag_parsed')=='YES' else 0, num('cne_coverage_pct'), num('mapq'), num('aligned_columns_for_divergence'))
                best=max(evaluated,key=rank)
                best={**best,'status':'ALIGNMENT_FOUND'}
                best_rows.append(best); qc_rows.append({k:best.get(k,'') for k in ['cne_id','species','status','paf_file','paf_line','cne_coverage_pct','identity_pct','divergence_pct','cs_consistency','cne_overlaps_intron_skip','qc_flag','cs_error']})
    def write(name, rows):
        if not rows: return
        # Stable union of fields in appearance order
        fields=[]
        for r in rows:
            for k in r:
                if k not in fields: fields.append(k)
        with open(outdir/name,'w',newline='',encoding='utf-8') as f:
            w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',extrasaction='ignore'); w.writeheader(); w.writerows(rows)
    write('CNE_DIVERGENCE_BEST.tsv',best_rows)
    write('CNE_DIVERGENCE_ALL_HITS.tsv',all_hit_rows)
    write('CNE_DIVERGENCE_QC.tsv',qc_rows)
    n_hit=sum(1 for r in best_rows if r.get('status')=='ALIGNMENT_FOUND')
    n_ok=sum(1 for r in best_rows if r.get('cs_tag_parsed')=='YES' and r.get('qc_flag')=='PASS')
    print(f'CNEs in manifest: {len(manifest)}')
    print(f'Target species: {len(species)}')
    print(f'CNE x species best-result rows: {len(best_rows)}')
    print(f'Pairs with a PAF hit: {n_hit}; parsed and QC PASS: {n_ok}')
    print(f'All outputs: {outdir.resolve()}')
    print('IMPORTANT: NO_PAF_HIT means no alignment in the supplied PAF file; it does not establish biological gene/CNE loss.')

if __name__=='__main__':
    try: main()
    except Exception as e:
        print(f'ERROR: {e}',file=sys.stderr); sys.exit(1)
