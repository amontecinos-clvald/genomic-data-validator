#!/usr/bin/env python3
"""Read-only genomic intake audit; structural checks, not biological QC."""
import argparse
import csv
import gzip
import hashlib
import html
import itertools
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import zlib
from collections import Counter

VERSION = '0.1.0'
FASTA = {'.fa', '.fasta', '.fna', '.fas', '.ffn', '.frn', '.faa'}
FASTQ = {'.fq', '.fastq'}
NUC = re.compile(r'[ACGTURYSWKMBDHVNacgturyswkmbdhvn.\-]+\Z')
PROTEIN = re.compile(r'[A-Za-z*.-]+\Z')
HEX = re.compile(r'[0-9a-fA-F]{64}\Z')
FIELDS = ['path', 'format', 'bytes', 'sha256', 'validation', 'records', 'detail']

class Invalid(ValueError):
    pass

def kind(p):
    n = p.name.lower()
    if n.endswith(('.bai', '.crai', '.csi', '.tbi', '.fai', '.gzi')):
        return 'INDEX'
    if n.endswith(('.gz', '.bgz', '.bgzf')):
        n = n.rsplit('.', 1)[0]
    e = Path(n).suffix
    if e in FASTA: return 'FASTA'
    if e in FASTQ: return 'FASTQ'
    if e == '.vcf': return 'VCF'
    if e in {'.bam', '.bcf', '.cram', '.sam', '.bed', '.gff', '.gff3', '.gtf'}: return e[1:].upper()
    if e in {'.tsv', '.csv'}: return 'TABLE'
    return 'OTHER'

def compressed(p):
    return p.name.lower().endswith(('.gz', '.bgz', '.bgzf'))

def open_text(p):
    opener = gzip.open if compressed(p) else open
    return opener(p, 'rt', encoding='ascii', newline=None)

def signature(p):
    s = p.stat()
    return (s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns)

def digest(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()

def check_fasta(p, alphabet):
    regex = PROTEIN if alphabet == 'protein' or (alphabet == 'auto' and re.search(r'\.faa(?:\.(?:gz|bgz|bgzf))?$', p.name, re.I)) else NUC
    ids = set()
    length = 0
    with open_text(p) as f:
        for i, raw in enumerate(f, 1):
            line = raw.rstrip('\r\n')
            if not line: continue
            if line.startswith('>'):
                if ids and not length: raise Invalid(f'line {i}: previous sequence is empty')
                words = line[1:].split()
                if not words: raise Invalid(f'line {i}: missing identifier')
                if words[0] in ids: raise Invalid(f'line {i}: duplicate sequence identifier')
                ids.add(words[0]); length = 0
            else:
                if not ids: raise Invalid(f'line {i}: sequence before first header')
                if not regex.fullmatch(line): raise Invalid(f'line {i}: invalid sequence characters')
                length += len(line)
    if not ids or not length: raise Invalid('empty FASTA or empty last sequence')
    return len(ids)

def fastq_records(p):
    """Supports wrapped sequence/quality lines; yields only header and read length."""
    with open_text(p) as f:
        n = 0
        while True:
            raw = f.readline()
            if not raw: break
            n += 1
            head = raw.rstrip('\r\n')
            if not head.startswith('@') or not head[1:].split():
                raise Invalid(f'record {n}: invalid FASTQ header')
            length = 0
            while True:
                raw = f.readline()
                if not raw: raise Invalid(f'record {n}: missing + separator')
                seq = raw.rstrip('\r\n')
                if seq.startswith('+'):
                    label = seq[1:]
                    if label and label != head[1:]: raise Invalid(f'record {n}: + identifier differs from header')
                    break
                if not NUC.fullmatch(seq) or '-' in seq or '.' in seq:
                    raise Invalid(f'record {n}: invalid nucleotide sequence')
                length += len(seq)
            if not length: raise Invalid(f'record {n}: empty sequence')
            q = 0
            while q < length:
                raw = f.readline()
                if not raw: raise Invalid(f'record {n}: truncated quality')
                qual = raw.rstrip('\r\n')
                if not qual or any(not 33 <= ord(c) <= 126 for c in qual):
                    raise Invalid(f'record {n}: invalid quality characters')
                q += len(qual)
            if q != length: raise Invalid(f'record {n}: sequence and quality lengths differ')
            yield head[1:], length
        if not n: raise Invalid('empty FASTQ')

def read_id(head):
    parts = head.split()
    token = parts[0]
    mate = None
    if token.endswith(('/1', '/2')):
        mate, token = token[-1], token[:-2]
    if len(parts) > 1 and re.match(r'^[12]:', parts[1]):
        if mate and mate != parts[1][0]: raise Invalid('conflicting mate identifiers')
        mate = parts[1][0]
    return token, mate

def check_pair(a, b):
    with_a, with_b = fastq_records(a), fastq_records(b)
    try:
        for i, (x, y) in enumerate(itertools.zip_longest(with_a, with_b), 1):
            if x is None or y is None: raise Invalid(f'pair {i}: unequal read counts')
            xid, xm = read_id(x[0]); yid, ym = read_id(y[0])
            if xid != yid or xm not in (None, '1') or ym not in (None, '2'):
                raise Invalid(f'pair {i}: read identifier/order or mate label mismatch')
        return i
    finally:
        with_a.close(); with_b.close()

def check_vcf(p):
    columns = None; count = 0
    base = ['#CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO']
    with open_text(p) as f:
        first = f.readline().rstrip('\r\n')
        if not re.fullmatch(r'##fileformat=VCFv4\.[0-9]+', first):
            raise Invalid('missing or unsupported VCFv4 fileformat header')
        for i, raw in enumerate(f, 2):
            line = raw.rstrip('\r\n')
            if line.startswith('##') and columns is None: continue
            if line.startswith('#CHROM\t') and columns is None:
                columns = line.split('\t')
                if columns[:8] != base or (len(columns) != 8 and (len(columns) < 10 or columns[8] != 'FORMAT')):
                    raise Invalid(f'line {i}: invalid column header')
                samples = columns[9:]
                if any(not s or re.search(r'\s', s) for s in samples) or len(samples) != len(set(samples)):
                    raise Invalid(f'line {i}: invalid or duplicate sample names')
                continue
            if columns is None: raise Invalid(f'line {i}: missing #CHROM header')
            row = line.split('\t')
            if len(row) != len(columns) or any(not x for x in row): raise Invalid(f'line {i}: invalid number of columns or empty field')
            if not re.fullmatch(r'[0-9]+', row[1]): raise Invalid(f'line {i}: invalid POS')
            if re.search(r'\s', row[0]) or not re.fullmatch(r'[ACGTNacgtn]+', row[3]):
                raise Invalid(f'line {i}: invalid CHROM or REF')
            count += 1
    if columns is None: raise Invalid('missing #CHROM header')
    return count

def binary_check(p, fmt, tools):
    tool = 'samtools' if fmt == 'BAM' else 'bcftools'
    if not tools[tool]: return 'NOT_VALIDATED', '', f'{tool} unavailable'
    cmds = [[tools[tool], 'quickcheck', str(p)], [tools[tool], 'view', '-c', str(p)]] if fmt == 'BAM' else [[tools[tool], 'view', '-Ov', '-o', os.devnull, str(p)]]
    count = ''
    for cmd in cmds:
        # Keep stderr on disk to avoid unbounded memory with malformed large files.
        import tempfile
        with tempfile.TemporaryFile() as err:
            result = subprocess.run(cmd, stdout=subprocess.PIPE if fmt == 'BAM' else subprocess.DEVNULL, stderr=err, text=True, errors='replace')
            err.seek(0); diagnostic = err.read(1024).decode('utf-8', errors='replace').strip()
        if result.returncode: raise Invalid(f'{tool} {cmd[1]} failed (exit {result.returncode}): {diagnostic}')
        if diagnostic:
            return 'NOT_VALIDATED', '', f'{tool} emitted diagnostic: {diagnostic}'
        if fmt == 'BAM' and cmd[1] == 'view': count = int(result.stdout.strip())
    return 'PASS', count, f'{tool} sequential decode; not index/reference/biological validation'

def write_tsv(path, fields, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(rows)

def read_table(path, required):
    with path.open(encoding='utf-8-sig', newline='') as f:
        r = csv.DictReader(f, delimiter='\t')
        if not r.fieldnames or len(set(r.fieldnames)) != len(r.fieldnames) or not set(required) <= set(r.fieldnames):
            raise Invalid('expected unique TSV columns: ' + ', '.join(required))
        for i, row in enumerate(r, 2):
            if None in row or any(v is None for v in row.values()): raise Invalid(f'line {i}: malformed TSV row')
            yield i, row

def relpath(value):
    p = Path(value)
    if not value or p.is_absolute() or '..' in p.parts or p.as_posix() in ('.', '') or value != p.as_posix():
        raise Invalid('expected normalized relative path without ..')
    return value

def scan(args):
    root = args.root.resolve(strict=True)
    if not root.is_dir(): raise Invalid('root is not a directory')
    out = args.out.resolve()
    if out == root or root in out.parents: raise Invalid('output must be outside input root')
    if out.exists(): raise Invalid('output directory already exists; choose a new path')
    tools = {t: shutil.which(t) for t in ('samtools','bcftools')}
    versions = {}
    for t, exe in tools.items():
        if exe:
            r = subprocess.run([exe, '--version'], capture_output=True, text=True, errors='replace')
            versions[t] = r.stdout.splitlines()[0] if r.returncode == 0 and r.stdout else 'version unavailable'
        else: versions[t] = 'not installed'
    issues = []; rows = []; snapshots = {}
    def issue(level, subject, code, detail): issues.append(dict(severity=level, subject=subject, code=code, detail=str(detail)))
    def walk_error(e): issue('ERROR', '.', 'SCAN_ERROR', e)
    for directory, dirs, files in os.walk(root, onerror=walk_error, followlinks=False):
        dirs.sort(); files.sort()
        for d in list(dirs):
            p = Path(directory, d)
            if p.is_symlink():
                dirs.remove(d); issue('WARNING', p.relative_to(root).as_posix(), 'SYMLINK_SKIPPED', 'directory symlink not followed')
        for name in files:
            p = Path(directory, name); rel = p.relative_to(root).as_posix()
            fmt = kind(p); row = dict(path=rel, format=fmt, bytes='', sha256='', validation='NOT_VALIDATED', records='', detail='')
            rows.append(row)
            if p.is_symlink() or not p.is_file():
                row['detail'] = 'symlink or non-regular file skipped'; issue('WARNING', rel, 'SKIPPED', row['detail']); continue
            try:
                before = signature(p); row['bytes'] = before[2]
                row['sha256'] = digest(p)
                if signature(p) != before:
                    row['sha256'] = ''; raise Invalid('file changed during hashing')
                if fmt == 'FASTA': row.update(validation='PASS', records=check_fasta(p, args.fasta_alphabet), detail='sequence structure and alphabet')
                elif fmt == 'FASTQ': row.update(validation='PASS', records=sum(1 for _ in fastq_records(p)), detail='read structure and quality length')
                elif fmt == 'VCF': row.update(validation='PASS', records=check_vcf(p), detail='basic header and record structure; not full VCF semantics')
                elif fmt in ('BAM','BCF'):
                    status, count, detail = binary_check(p, fmt, tools); row.update(validation=status, records=count, detail=detail)
                else: row['detail'] = 'inventory and SHA-256 only; format not validated'
                if signature(p) != before:
                    row['sha256'] = ''; raise Invalid('file changed during validation')
                snapshots[rel] = before
                if row['validation'] == 'NOT_VALIDATED' and fmt not in ('OTHER','TABLE'):
                    issue('WARNING', rel, 'FORMAT_NOT_VALIDATED', row['detail'])
            except (OSError, EOFError, UnicodeError, ValueError, gzip.BadGzipFile, zlib.error) as e:
                row.update(validation='FAIL', records='', detail=str(e)); issue('ERROR', rel, 'FILE_CHECK_FAILED', e)
    rows.sort(key=lambda r:r['path']); by_path = {r['path']:r for r in rows}
    if not rows: issue('ERROR', '.', 'EMPTY_DATASET', 'no files found')
    elif not any(r['format'] not in ('OTHER','TABLE','INDEX') for r in rows): issue('WARNING', '.', 'NO_GENOMIC_DATA', 'no recognized primary genomic files')
    comparisons = []
    if args.expected:
        try:
            seen = set()
            for i, r in read_table(args.expected, ('path','sha256')):
                try:
                    path = relpath(r['path']); expected = r['sha256'].lower()
                    if path in seen: raise Invalid('duplicate manifest path')
                    seen.add(path)
                    if not HEX.fullmatch(expected): raise Invalid('invalid SHA-256')
                    observed = by_path.get(path, {}).get('sha256','')
                    status = 'MATCH' if observed == expected else ('MISSING_OR_UNREADABLE' if not observed else 'MISMATCH')
                    comparisons.append(dict(path=path, expected=expected, observed=observed, status=status))
                    if status != 'MATCH': issue('ERROR', path, 'CHECKSUM_' + status, 'does not match expected manifest')
                except Invalid as e: issue('ERROR', f'manifest line {i}', 'MANIFEST_ROW', e)
            if not seen: issue('ERROR', 'manifest', 'EMPTY_MANIFEST', 'no checksum entries')
            for path, row in by_path.items():
                if path not in seen and row['sha256']: issue('WARNING', path, 'UNLISTED_FILE', 'not covered by expected manifest')
        except (OSError, UnicodeError, csv.Error, Invalid) as e: issue('ERROR', 'manifest', 'MANIFEST_READ', e)
    sample_rows = []
    if args.samples:
        try:
            ids = set(); used = set(); n = 0
            for i, r in read_table(args.samples, ('sample_id','read1','read2')):
                n += 1; sid = r['sample_id']; status = 'PASS'; count = ''; detail = 'single-end; FASTQ structure checked'
                try:
                    if not sid or not re.fullmatch(r'[A-Za-z0-9_.-]+', sid) or sid in ids: raise Invalid('invalid or duplicate sample_id')
                    ids.add(sid)
                    paths = [relpath(r['read1'])] + ([relpath(r['read2'])] if r['read2'] else [])
                    if len(set(paths)) != len(paths) or any(p in used for p in paths): raise Invalid('FASTQ reused in sample sheet')
                    used.update(paths)
                    for path in paths:
                        if path not in by_path or by_path[path]['format'] != 'FASTQ' or by_path[path]['validation'] != 'PASS': raise Invalid(f'FASTQ missing or not structurally valid: {path}')
                        if signature(root/path) != snapshots[path]: raise Invalid('FASTQ changed since initial validation')
                    count = by_path[paths[0]]['records']
                    if len(paths) == 2:
                        count = check_pair(root/paths[0], root/paths[1]); detail = 'paired read identifiers, order and counts checked'
                    for path in paths:
                        if signature(root/path) != snapshots[path]: raise Invalid('FASTQ changed during sample check')
                except (OSError, EOFError, UnicodeError, ValueError, zlib.error) as e:
                    status = 'FAIL'; detail = str(e); count = ''; issue('ERROR', f'sample row {i}', 'SAMPLE_CHECK_FAILED', e)
                sample_rows.append(dict(sample_id=sid, read1=r['read1'], read2=r['read2'], status=status, reads_or_pairs=count, detail=detail))
            if not n: issue('ERROR', 'samples', 'EMPTY_SAMPLE_SHEET', 'no sample rows')
            for path, row in by_path.items():
                if row['format'] == 'FASTQ' and path not in used: issue('WARNING', path, 'UNASSIGNED_FASTQ', 'not assigned to a sample')
        except (OSError, UnicodeError, csv.Error, Invalid) as e: issue('ERROR', 'samples', 'SAMPLE_SHEET_READ', e)
    for rel, before in snapshots.items():
        try:
            if signature(root/rel) != before: raise Invalid('file changed before audit completion')
        except (OSError, Invalid) as e:
            by_path[rel].update(validation='FAIL', sha256='', records='', detail=str(e)); issue('ERROR', rel, 'FILE_CHANGED', e)
    counts = Counter(r['validation'] for r in rows); levels = Counter(x['severity'] for x in issues)
    status = 'FAIL' if levels['ERROR'] else ('WARN' if levels['WARNING'] else 'PASS')
    summary = dict(version=VERSION, status=status, files=len(rows), total_bytes=sum(r['bytes'] for r in rows if isinstance(r['bytes'], int)), formats=dict(Counter(r['format'] for r in rows)), validation={s:counts[s] for s in ('PASS','FAIL','NOT_VALIDATED')}, errors=levels['ERROR'], warnings=levels['WARNING'], expected_manifest=bool(args.expected), samples_checked=bool(args.samples), tool_versions=versions, python=sys.version.split()[0], fasta_alphabet=args.fasta_alphabet)
    out.mkdir(parents=True, exist_ok=False)
    write_tsv(out/'inventory.tsv', FIELDS, rows)
    write_tsv(out/'checksums.tsv', ['path','sha256'], [dict(path=r['path'],sha256=r['sha256']) for r in rows if r['sha256']])
    write_tsv(out/'issues.tsv', ['severity','subject','code','detail'], issues)
    write_tsv(out/'checksum_comparison.tsv', ['path','expected','observed','status'], comparisons)
    write_tsv(out/'sample_validation.tsv', ['sample_id','read1','read2','status','reads_or_pairs','detail'], sample_rows)
    (out/'summary.json').write_text(json.dumps(summary, indent=2)+'\n', encoding='utf-8')
    render_report(out/'report.html', summary, issues, rows, sample_rows)
    print(f'{status}: {len(rows)} files | {levels["ERROR"]} errors | {levels["WARNING"]} warnings | {out}')
    return 2 if status == 'FAIL' else (1 if status == 'WARN' else 0)

def render_report(path, summary, issues, rows, samples):
    def table(data, cols):
        esc = lambda s: html.escape(str(s))
        return '<table><thead><tr>'+''.join(f'<th>{esc(c)}</th>' for c in cols)+'</tr></thead><tbody>'+''.join('<tr>'+''.join(f'<td>{esc(r.get(c,""))}</td>' for c in cols)+'</tr>' for r in data)+'</tbody></table>'
    s = summary
    text = f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Genomic data intake audit</title><style>
    body{{font:15px system-ui,sans-serif;max-width:1080px;margin:40px auto;padding:0 20px;color:#182e3b}}h1{{font-size:32px;margin-bottom:5px}}h2{{margin-top:35px}}p{{line-height:1.6}}.kpis{{display:flex;flex-wrap:wrap;gap:12px}}.kpi{{background:#edf3f5;padding:18px;min-width:130px;border-radius:6px}}.kpi strong{{font-size:25px;display:block}}table{{border-collapse:collapse;width:100%;font-size:13px}}th,td{{border-bottom:1px solid #d9e1e5;padding:10px;text-align:left;overflow-wrap:anywhere}}th{{background:#edf3f5}}.scroll{{overflow-x:auto}}small{{color:#4d626d}}</style>
    <header><small>GENOMIC DATA VALIDATOR / v{VERSION}</small><h1>Sequencing data intake audit</h1><p>Structural checks and byte-level integrity manifest. Not a biological or clinical quality assessment.</p></header>
    <div class="kpis">'''+''.join(f'<div class="kpi"><strong>{html.escape(str(v))}</strong>{k}</div>' for k,v in [('Status',s['status']),('Files',s['files']),('Structural pass',s['validation']['PASS']),('Not validated',s['validation']['NOT_VALIDATED']),('Errors',s['errors']),('Warnings',s['warnings'])])+ '</div>'
    text += '<p>Expected checksums supplied: '+str(s['expected_manifest'])+' · Sample sheet supplied: '+str(s['samples_checked'])+'</p>'
    for name,data,cols in [('Issues',issues,['severity','subject','code','detail']),('Sample checks',samples,['sample_id','status','reads_or_pairs','detail']),('File inventory',rows,['path','format','bytes','validation','records','detail'])]:
        text += f'<h2>{name}</h2><div class="scroll">'+(table(data[:200],cols) if data else '<p>No entries.</p>')+'</div>'
        if len(data)>200: text += '<p>First 200 rows shown; full data in TSV.</p>'
    text += '<h2>Scope</h2><p>PASS refers only to implemented checks. Unsupported formats and indexes are inventoried, not validated. Without an independently supplied checksum manifest, hashes provide a baseline rather than proof of transfer integrity. No reference concordance, variant semantics, coverage, or read quality thresholds are assessed.</p></html>'
    path.write_text(text, encoding='utf-8')

def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version', action='version', version=VERSION)
    p.add_argument('--root', type=Path, required=True, help='input directory (read-only)')
    p.add_argument('--out', type=Path, required=True, help='new output directory outside input')
    p.add_argument('--samples', type=Path, help='optional TSV: sample_id, read1, read2')
    p.add_argument('--expected', type=Path, help='optional baseline TSV: path, sha256')
    p.add_argument('--fasta-alphabet', choices=['auto','dna','protein'], default='auto')
    try: return scan(p.parse_args(argv))
    except (OSError, ValueError) as e:
        print(f'ERROR: {e}', file=sys.stderr); return 2

if __name__ == '__main__': sys.exit(main())
